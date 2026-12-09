"""Agent-based engine for cell populations (spec §7: agent-based solver category).

Between cell events, the continuous dynamics of every living cell and of the shared
environment are integrated together as one ODE system (SciPy ``solve_ivp``). Cell
events are located exactly by root finding on a single event function, the minimum
over cells of

* ``threshold - volume`` for division (the cell reaches its division volume), and
* ``E - H`` for death, where ``H`` is the cell's integrated hazard and ``E ~ Exp(1)``
  is drawn at the cell's birth. ``P(no death by t) = exp(-H(t))``, so this samples
  death times exactly even when the hazard depends on the cell's changing state.

When an event fires, the cell(s) concerned divide or die, and integration restarts.
As in the molecular engine, the integrator also restarts at fixed integration segments
and at intervention times only, so checkpointed runs resume bit for bit.

Variables are integrated in their display units (fL, mM, ...) rather than SI, so that
absolute tolerances are meaningful for tiny SI quantities such as cell volumes
(~1e-16 m^3).
"""

from __future__ import annotations

import logging
import time
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

import numpy as np
from scipy.integrate import solve_ivp

from vitalis.domain.identifiers import new_id
from vitalis.domain.mechanisms.library.cellular import CELL, CellContext, ParamValues
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.agents.compiler import REPRESENTATION_ASSUMPTIONS, CompiledPopulation
from vitalis.simulation.checkpoints import Checkpoint, decode_array, encode_array
from vitalis.simulation.compiler import StateVariable
from vitalis.simulation.engine import (
    SEGMENT_OBSERVATIONS,
    CheckpointCallback,
    ProgressCallback,
    RunControl,
    draw_seed,
)
from vitalis.simulation.events import EventQueue, Intervention, ScheduledEvent
from vitalis.simulation.lifecycle import Lifecycle, SimulationStatus
from vitalis.simulation.results import AgentData, SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverError, SolverInterrupted
from vitalis.simulation.state import SimulationState

log = logging.getLogger(__name__)
S = SimulationStatus

#: Living-cell limit when the configuration sets none.
DEFAULT_MAX_AGENTS = 100_000
_SUPPORTED_METHODS = frozenset({"LSODA", "BDF", "Radau", "RK45", "DOP853"})
#: Implicit methods keep a dense Jacobian (state size squared); above this many state
#: variables the run stops with an explanation instead of exhausting memory.
_IMPLICIT_METHODS = frozenset({"LSODA", "BDF", "Radau"})
IMPLICIT_STATE_LIMIT = 3000


@dataclass
class Population:
    """The dynamic state of all individuals (SI units)."""

    X: np.ndarray  # (n, m)
    ids: np.ndarray  # (n,) int64
    H: np.ndarray  # integrated hazard
    E: np.ndarray  # death thresholds, Exp(1)
    env: np.ndarray
    next_id: int
    divisions: int = 0
    deaths: int = 0
    lineage: dict[int, list[Any]] = field(default_factory=dict)
    # lineage[id] = [parent, generation, birth_time, end_time, fate, cause]
    #: Cumulative deaths per cause (the death binding's label).
    deaths_by_cause: dict[str, int] = field(default_factory=dict)

    def copy(self) -> Population:
        return Population(
            self.X.copy(),
            self.ids.copy(),
            self.H.copy(),
            self.E.copy(),
            self.env.copy(),
            self.next_id,
            self.divisions,
            self.deaths,
            {k: list(v) for k, v in self.lineage.items()},
            dict(self.deaths_by_cause),
        )

    @property
    def n(self) -> int:
        return int(self.ids.size)

    def to_dict(self) -> dict[str, Any]:
        ids = sorted(self.lineage)
        return {
            "X": encode_array(self.X),
            "ids": [int(i) for i in self.ids],
            "H": encode_array(self.H),
            "E": encode_array(self.E),
            "env": encode_array(self.env),
            "next_id": self.next_id,
            "divisions": self.divisions,
            "deaths": self.deaths,
            "lineage_ids": ids,
            "lineage_parent": [self.lineage[i][0] for i in ids],
            "lineage_generation": [self.lineage[i][1] for i in ids],
            "lineage_times": encode_array(
                np.array([[self.lineage[i][2], self.lineage[i][3]] for i in ids]).reshape(-1, 2)
            ),
            "lineage_fate": [self.lineage[i][4] for i in ids],
            "lineage_cause": [self.lineage[i][5] for i in ids],
            "deaths_by_cause": dict(self.deaths_by_cause),
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> Population:
        times = decode_array(d["lineage_times"])
        lineage = {
            int(i): [int(p), int(gen), float(t[0]), float(t[1]), fate, cause]
            for i, p, gen, t, fate, cause in zip(
                d["lineage_ids"],
                d["lineage_parent"],
                d["lineage_generation"],
                times,
                d["lineage_fate"],
                d["lineage_cause"],
                strict=True,
            )
        }
        return cls(
            decode_array(d["X"]),
            np.array(d["ids"], dtype=np.int64),
            decode_array(d["H"]),
            decode_array(d["E"]),
            decode_array(d["env"]),
            int(d["next_id"]),
            int(d["divisions"]),
            int(d["deaths"]),
            lineage,
            {str(k): int(v) for k, v in d.get("deaths_by_cause", {}).items()},
        )


class _Observations:
    def __init__(self) -> None:
        self.times: list[float] = []  # configuration time unit
        self.rows: list[np.ndarray] = []  # aggregated, SI
        self.snapshots: list[tuple[float, np.ndarray, np.ndarray]] = []  # (t, ids, X SI)

    def copy(self) -> _Observations:
        o = _Observations()
        o.times, o.rows, o.snapshots = list(self.times), list(self.rows), list(self.snapshots)
        return o


class PopulationSimulation:
    """Runs a :class:`CompiledPopulation`; same interface as :class:`Simulation`."""

    def __init__(
        self,
        model: CompiledPopulation,
        configuration: SolverConfiguration,
        *,
        seed: int | None = None,
        simulation_id: UUID | None = None,
        interventions: Sequence[Intervention] = (),
    ) -> None:
        self.model = model
        self.configuration = configuration
        self.seed = draw_seed() if seed is None else int(seed)
        self.id = simulation_id or new_id()
        self.interventions = tuple(interventions)
        self.lifecycle = Lifecycle()
        self.last_checkpoint: Checkpoint | None = None
        self.final_state: SimulationState | None = None
        self.stats = {"rhs_evaluations": 0, "integrator_restarts": 0, "max_cells": 0}
        self._final_lineage: dict[int, list[Any]] | None = None
        m = model
        self._cell_scale = np.array([v.si_factor for v in m.cell_variables], dtype=float)
        self._env_scale = np.array([v.si_factor for v in m.env_variables], dtype=float)
        self._species_cols = np.array(
            [i for i in range(len(m.cell_variables)) if i != m.volume_index], dtype=int
        )
        self._bridges: dict[str, list[Any]] = {}
        for b in m.bridges:
            self._bridges.setdefault(str(b.target_binding_id), []).append(b)
        causes = [d.setup.binding_ref for d in m.deaths]
        self._death_causes: list[str] = causes if len(causes) > 1 else []
        self.output_variables = self._output_variables()

    @property
    def status(self) -> SimulationStatus:
        return self.lifecycle.status

    # -- outputs ----------------------------------------------------------------------------
    def _output_variables(self) -> tuple[StateVariable, ...]:
        m = self.model
        vol = m.cell_variables[m.volume_index]
        pop = m.population_id
        out = [
            StateVariable(f"{pop}:count", pop, "count", f"{m.population_name}.count", "cells", 1.0),
            StateVariable(
                f"{pop}:biomass",
                pop,
                "biomass",
                f"{m.population_name}.biomass",
                vol.unit,
                vol.si_factor,
            ),
            StateVariable(
                f"{pop}:divisions", pop, "divisions", f"{m.population_name}.divisions", "cells", 1.0
            ),
            StateVariable(
                f"{pop}:deaths", pop, "deaths", f"{m.population_name}.deaths", "cells", 1.0
            ),
        ]
        # With competing death mechanisms, deaths are also counted per cause.
        out += [
            StateVariable(
                f"{pop}:deaths:{cause}",
                pop,
                f"deaths:{cause}",
                f"{m.population_name}.deaths ({cause})",
                "cells",
                1.0,
            )
            for cause in self._death_causes
        ]
        out += [
            StateVariable(
                f"{v.key}:mean",
                v.entity_id,
                f"{v.variable}:mean",
                f"{v.name} (mean)",
                v.unit,
                v.si_factor,
            )
            for v in m.cell_variables
        ]
        out += list(m.env_variables)
        return tuple(out)

    def _aggregate(self, p: Population) -> np.ndarray:
        vi = self.model.volume_index
        n = p.n
        means = p.X.mean(axis=0) if n else np.full(len(self.model.cell_variables), np.nan)
        return np.concatenate(
            [
                [
                    float(n),
                    float(p.X[:, vi].sum()) if n else 0.0,
                    float(p.divisions),
                    float(p.deaths),
                ],
                [float(p.deaths_by_cause.get(c, 0)) for c in self._death_causes],
                means,
                p.env,
            ]
        )

    # -- parameters and dynamics ---------------------------------------------------------------
    def _params(self, mech: Any, X: np.ndarray, env: np.ndarray) -> ParamValues:
        bridges = self._bridges.get(str(mech.setup.binding_id))
        if not bridges:
            return mech.params  # type: ignore[no-any-return]
        values: dict[str, np.ndarray | float] = dict(mech.params)
        for b in bridges:
            x = X[:, b.index] if b.location == CELL else np.full(X.shape[0], env[b.index])
            mapped = np.asarray(b.mapping(x), dtype=float)
            label = f"bridge '{b.bridge.label}' -> {b.target_parameter}"
            if not np.all(np.isfinite(mapped)):
                raise ValueError(f"{label} produced a non-finite parameter value")
            if b.target_definition.non_negative and np.any(mapped < 0):
                raise ValueError(f"{label} produced a negative value for a non-negative parameter")
            if b.lower_bound_si is not None and np.any(mapped < b.lower_bound_si):
                raise ValueError(f"{label} fell below its declared lower bound")
            if b.upper_bound_si is not None and np.any(mapped > b.upper_bound_si):
                raise ValueError(f"{label} exceeded its declared upper bound")
            values[b.target_parameter] = mapped
        return values

    def _batched_fluxes(self, kernel: Any, mechanisms: Sequence[Any], X: np.ndarray) -> np.ndarray:
        n = X.shape[0]
        out = np.empty((n, kernel.n))
        if len(kernel.ma_rows):
            ext = np.concatenate([X, np.ones((n, 1))], axis=1)
            conc = np.maximum(ext[:, kernel.idx], 0.0)  # (n, R, width)
            prod = np.ones((n, len(kernel.ma_rows)))
            for col in range(kernel.width):
                prod *= conc[:, :, col] ** kernel.stoich[:, col]
            out[:, kernel.ma_rows] = kernel.k * prod
        for i in kernel.other_rows:
            out[:, i] = mechanisms[i].flux_batch(X)
        if not np.all(np.isfinite(out)):
            raise SolverError("reaction fluxes contain non-finite values")
        return out

    def _derivatives(
        self, X: np.ndarray, env: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        m = self.model
        if not np.all(np.isfinite(X)) or not np.all(np.isfinite(env)):
            raise SolverError(
                "population state contains non-finite values before derivative evaluation"
            )
        if X.shape[0] and np.any(X[:, m.volume_index] <= 0):
            raise SolverError("cell volume must remain strictly positive")
        if m.env_variables and (not np.isfinite(m.env_volume) or m.env_volume <= 0):
            raise SolverError("environment volume must remain finite and strictly positive")
        dX = np.zeros_like(X)
        denv = np.zeros_like(env)
        if m.cell_reactions and X.shape[0]:
            dX += self._batched_fluxes(m.cell_kernel, m.cell_reactions, X) @ m.cell_stoichiometry.T
        if m.env_reactions:
            assert m.env_kernel is not None
            denv += m.env_kernel.rhs(env)
        ctx = CellContext(X=X, env=env, env_volume=m.env_volume, volume_index=m.volume_index)
        for rule in m.rules:
            rule.rates(ctx, self._params(rule, X, env), dX, denv)
        if X.shape[0] and self._species_cols.size:
            mu = dX[:, m.volume_index] / X[:, m.volume_index]
            dX[:, self._species_cols] -= mu[:, None] * X[:, self._species_cols]
        dH = np.zeros(X.shape[0])
        for death in m.deaths:
            dH += death.hazard(ctx, self._params(death, X, env))
        if not np.all(np.isfinite(dX)):
            raise SolverError("cell derivatives contain non-finite values")
        if not np.all(np.isfinite(dH)):
            raise SolverError("integrated death-hazard derivatives contain non-finite values")
        if not np.all(np.isfinite(denv)):
            raise SolverError("environment derivatives contain non-finite values")
        if np.any(dH < 0):
            raise SolverError("death-hazard derivatives must be non-negative")
        return dX, dH, denv

    def _pack(self, p: Population) -> np.ndarray:
        return np.concatenate([(p.X / self._cell_scale).ravel(), p.H, p.env / self._env_scale])

    def _unpack(self, z: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        k = len(self.model.cell_variables)
        X = z[: n * k].reshape(n, k) * self._cell_scale
        H = z[n * k : n * k + n]
        env = z[n * k + n :] * self._env_scale
        return X, H, env

    def _event_margins(
        self, X: np.ndarray, H: np.ndarray, E: np.ndarray, env: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """(division margin, death margin) per cell; an event is due when a margin <= 0.

        Margins are relative (dimensionless) so that root finding is well scaled.
        """
        m = self.model
        if m.division is not None and X.shape[0]:
            ctx = CellContext(X=X, env=env, env_volume=m.env_volume, volume_index=m.volume_index)
            threshold = np.broadcast_to(
                np.asarray(self._params(m.division, X, env)["volume_threshold"], dtype=float),
                (X.shape[0],),
            )
            if not np.all(np.isfinite(threshold)) or np.any(threshold <= 0):
                raise SolverError(
                    "division volume_threshold must remain finite and strictly positive "
                    "for every cell, including dynamically bridged values"
                )
            div = -m.division.trigger(ctx, self._params(m.division, X, env)) / threshold
        else:
            div = np.full(X.shape[0], np.inf)
        death = (E - H) / np.maximum(E, 1.0) if m.deaths else np.full(X.shape[0], np.inf)
        return div, death

    # -- events -------------------------------------------------------------------------------
    def _new_cells(
        self,
        p: Population,
        rows: np.ndarray,
        parent: int,
        generation: int,
        t: float,
        rng: np.random.Generator,
    ) -> None:
        n_new = rows.shape[0]
        new_ids = np.arange(p.next_id, p.next_id + n_new, dtype=np.int64)
        p.next_id += n_new
        thresholds = (
            rng.exponential(1.0, size=n_new) if self.model.deaths else np.full(n_new, np.inf)
        )
        p.X = np.vstack([p.X, rows]) if p.X.size else rows.copy()
        p.ids = np.concatenate([p.ids, new_ids])
        p.H = np.concatenate([p.H, np.zeros(n_new)])
        p.E = np.concatenate([p.E, thresholds])
        for cid in new_ids:
            p.lineage[int(cid)] = [parent, generation, t, float("nan"), "alive", ""]

    def _process_events(
        self, p: Population, t_si: float, rng: np.random.Generator, forced: int | None
    ) -> int:
        """Divide or kill every cell whose event is due at ``t_si``; returns the count."""
        m = self.model
        div, death = self._event_margins(p.X, p.H, p.E, p.env)
        tol = 1e-9
        due = np.flatnonzero((div <= tol) | (death <= tol))
        if forced is not None and forced not in due:
            due = np.append(due, forced)
        if due.size == 0:
            return 0
        order = due[np.argsort(p.ids[due])]  # deterministic: by cell id
        remove: list[int] = []
        add_rows: list[tuple[np.ndarray, int, int]] = []
        for row in order:
            cid = int(p.ids[row])
            entry = p.lineage[cid]
            if death[row] <= div[row]:
                cause = ""
                if len(m.deaths) > 1:
                    ctx = CellContext(
                        X=p.X[row : row + 1],
                        env=p.env,
                        env_volume=m.env_volume,
                        volume_index=m.volume_index,
                    )
                    h = np.array(
                        [
                            float(d.hazard(ctx, self._params(d, p.X[row : row + 1], p.env))[0])
                            for d in m.deaths
                        ]
                    )
                    k = int(np.searchsorted(np.cumsum(h), rng.random() * h.sum(), side="right"))
                    cause = m.deaths[min(k, len(m.deaths) - 1)].setup.binding_ref
                elif m.deaths:
                    cause = m.deaths[0].setup.binding_ref
                entry[3], entry[4], entry[5] = t_si, "died", cause
                p.deaths += 1
                p.deaths_by_cause[cause] = p.deaths_by_cause.get(cause, 0) + 1
            else:
                assert m.division is not None
                f = m.division.daughter_fraction(rng)
                mother = p.X[row]
                a, b = mother.copy(), mother.copy()
                a[m.volume_index] = f * mother[m.volume_index]
                b[m.volume_index] = (1.0 - f) * mother[m.volume_index]
                entry[3], entry[4] = t_si, "divided"
                p.divisions += 1
                add_rows.append((np.vstack([a, b]), cid, int(entry[1]) + 1))
            remove.append(row)
        keep = np.setdiff1d(np.arange(p.n), remove)
        p.X, p.ids, p.H, p.E = p.X[keep], p.ids[keep], p.H[keep], p.E[keep]
        for rows, parent, generation in add_rows:
            self._new_cells(p, rows, parent, generation, t_si, rng)
        if p.n > self._max_agents:
            raise SolverError(
                f"the population reached {p.n} cells, above max_agents={self._max_agents}"
            )
        if p.divisions + p.deaths > self.configuration.max_events:
            raise SolverError(f"exceeded max_events={self.configuration.max_events}")
        self.stats["max_cells"] = max(self.stats["max_cells"], p.n)
        return int(due.size)

    def _settle(self, p: Population, t_si: float, rng: np.random.Generator) -> None:
        """Process events already due at ``t_si`` (e.g. after an intervention)."""
        for _ in range(10 * max(p.n, 1) + 1000):
            if self._process_events(p, t_si, rng, None) == 0:
                return
        raise SolverError("cell events keep firing at the same instant")

    def _apply_interventions(
        self, queue: EventQueue, p: Population, t_si: float, log_entries: list[dict[str, Any]]
    ) -> None:
        for event in queue.pop_due(t_si, 1e-12 * max(1.0, abs(t_si))):
            pl = event.payload
            location, idx, v = pl["location"], int(pl["index"]), float(pl["value_si"])
            target = p.X[:, idx] if location == CELL else p.env[idx : idx + 1]
            before = float(target.mean()) if target.size else float("nan")
            op = pl["operation"]
            new = v if op == "set" else target + v if op == "add" else target * v
            new = np.broadcast_to(np.asarray(new, dtype=float), target.shape).copy()
            clipped = bool(np.any(new < 0))
            new = np.maximum(new, 0.0)
            if location == CELL:
                p.X[:, idx] = new
            else:
                p.env[idx] = new[0]
            log_entries.append(
                {
                    "time_s": event.time,
                    "kind": "intervention",
                    "description": pl["description"],
                    "variable": pl["variable"],
                    "before_si": before,
                    "after_si": float(new.mean()) if new.size else float("nan"),
                    "clipped_to_zero": clipped,
                    "cells": p.n if location == CELL else None,
                }
            )

    def _compile_interventions(self, report: ValidationReport) -> list[ScheduledEvent]:
        events: list[ScheduledEvent] = []
        for seq, iv in enumerate(self.interventions):
            ref = iv.describe()
            try:
                location, index, var = self.model.resolve(iv.target)
            except KeyError:
                report.error("intervention.unknown_target", f"no variable '{iv.target}'", ref)
                continue
            if location == CELL and index == self.model.volume_index:
                report.error(
                    "intervention.unsupported", "cell volume cannot be set by an intervention", ref
                )
                continue
            if iv.operation.value == "multiply":
                value_si = iv.value.value
            else:
                try:
                    value_si = iv.value.to(var.unit).value * var.si_factor
                except Exception as exc:
                    report.error("units.incompatible", f"intervention on '{var.name}': {exc}", ref)
                    continue
            events.append(
                ScheduledEvent(
                    time=iv.time.to_si(),
                    priority=0,
                    sequence=seq,
                    kind="intervention",
                    payload={
                        "location": location,
                        "index": index,
                        "variable": var.name,
                        "operation": iv.operation.value,
                        "value_si": value_si,
                        "description": ref,
                    },
                )
            )
        return events

    # -- run ------------------------------------------------------------------------------------
    def run(
        self,
        *,
        control: RunControl | None = None,
        progress: ProgressCallback | None = None,
        checkpoint_every: int | None = None,
        on_checkpoint: CheckpointCallback | None = None,
        resume: Checkpoint | None = None,
    ) -> SimulationResult:
        cfg, m = self.configuration, self.model
        tf = cfg.time_factor
        wall_start = time.perf_counter()
        report = ValidationReport()
        self._max_agents = cfg.max_agents or DEFAULT_MAX_AGENTS
        self.lifecycle.transition(S.VALIDATING)
        if cfg.method not in _SUPPORTED_METHODS:
            report.error("solver.method", f"unsupported integration method '{cfg.method}'")
        events = self._compile_interventions(report)
        if not report.is_valid:
            self.lifecycle.transition(S.FAILED, "validation failed")
            return self._result(_Observations(), report, wall_start, [], None)

        self.lifecycle.transition(S.INITIALIZING)
        rng = np.random.Generator(np.random.PCG64(self.seed))
        event_log: list[dict[str, Any]] = []
        obs = _Observations()
        if resume is not None:
            st = resume.state
            t = st.simulation_time
            rng.bit_generator.state = st.random_state
            queue = EventQueue([ScheduledEvent.from_dict(e) for e in st.pending_events])
            pop = Population.from_dict(resume.extra["population"])
            obs = _restore_observations(resume)
            event_log = list(resume.event_log)
            self.stats.update(resume.extra.get("stats", {}))
        else:
            t = 0.0
            pop = Population(
                X=np.zeros((0, len(m.cell_variables))),
                ids=np.zeros(0, dtype=np.int64),
                H=np.zeros(0),
                E=np.zeros(0),
                env=m.env0.copy(),
                next_id=0,
            )
            self._new_cells(pop, np.tile(m.x0, (m.initial_cells, 1)), -1, 0, 0.0, rng)
            self.stats["max_cells"] = pop.n
            queue = EventQueue([e for e in events if e.time >= 0.0])
            try:
                self._apply_interventions(queue, pop, t, event_log)
                self._settle(pop, t, rng)
            except SolverError as exc:
                report.error("solver.failed", str(exc))
                self.lifecycle.transition(S.FAILED, str(exc))
                return self._result(obs, report, wall_start, event_log, None)
            self._observe(obs, pop, t / tf)

        origin = float(resume.times[0]) if resume is not None else 0.0
        grid = cfg.observation_times(origin) * tf
        n_total = len(grid) - 1
        eps = 1e-12 * max(1.0, abs(grid[-1]))
        k = int(np.searchsorted(grid, t + eps))
        last_ckpt_k = k - 1
        reported = [-1.0]
        t_final = float(grid[-1])

        def interrupt(t_now: float) -> None:
            if progress is not None and t_final > 0:
                frac = min(0.999, max(0.0, t_now / t_final))
                if frac >= reported[0] + 0.005:
                    reported[0] = frac
                    progress(frac)
            if control is None:
                return
            if control.paused and not control.cancelled:
                self.lifecycle.transition(S.PAUSED)
                control.wait_until_running()
                if not control.cancelled:
                    self.lifecycle.transition(S.RUNNING)
            if control.cancelled:
                raise SolverInterrupted

        self.lifecycle.transition(S.RUNNING)
        try:
            while k <= n_total:
                seg_end_k = min(n_total, (k // SEGMENT_OBSERVATIONS + 1) * SEGMENT_OBSERVATIONS)
                seg_end = float(grid[seg_end_k])
                due = [e for e in queue.times_in(t, seg_end) if e > t + eps]
                stop = min(due) if due else seg_end
                saved = (
                    pop.copy(),
                    obs.copy(),
                    dict(rng.bit_generator.state),
                    t,
                    len(event_log),
                    dict(self.stats),
                )
                try:
                    t, pop = self._integrate_segment(pop, obs, t, stop, grid, k, rng, interrupt)
                except SolverInterrupted:
                    pop, obs, rng_state, t, n_log, stats = saved
                    rng.bit_generator.state = rng_state
                    del event_log[n_log:]
                    self.stats = stats
                    if self.status is S.PAUSED:
                        self.lifecycle.transition(S.RUNNING)
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
                self._apply_interventions(queue, pop, t, event_log)
                self._settle(pop, t, rng)
                k = int(np.searchsorted(grid, t + eps))
                if abs(t - float(grid[k - 1])) <= eps * 10 and len(obs.times) < k:
                    self._observe(obs, pop, float(grid[k - 1]) / tf)
                if progress is not None and n_total:
                    frac = min(1.0, (k - 1) / n_total)
                    if frac > reported[0]:
                        reported[0] = frac
                        progress(frac)
                if (
                    checkpoint_every
                    and on_checkpoint is not None
                    and k <= n_total
                    and (k - 1) - last_ckpt_k >= checkpoint_every
                    and abs(t - float(grid[k - 1])) <= eps * 10
                ):
                    last_ckpt_k = k - 1
                    self.last_checkpoint = self._checkpoint(t, rng, queue, pop, obs, event_log)
                    on_checkpoint(self.last_checkpoint)
                if control is not None and control.cancelled and k <= n_total:
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
        except SolverError as exc:
            report.error("solver.failed", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))

        self.last_checkpoint = self._checkpoint(t, rng, queue, pop, obs, event_log)
        self.final_state = self.last_checkpoint.state
        self._final_lineage = pop.lineage
        if self.status is S.CANCELLED and on_checkpoint is not None:
            on_checkpoint(self.last_checkpoint)
        if self.status is S.RUNNING:
            report.extend(self._validate_final(pop))
            if report.is_valid:
                self.lifecycle.transition(S.COMPLETED)
            else:
                self.lifecycle.transition(S.FAILED, "final state validation failed")
        resumed_from = None if resume is None else resume.state.simulation_time
        return self._result(obs, report, wall_start, event_log, resumed_from)

    def _integrate_segment(
        self,
        pop: Population,
        obs: _Observations,
        t: float,
        stop: float,
        grid: np.ndarray,
        k: int,
        rng: np.random.Generator,
        interrupt: Any,
    ) -> tuple[float, Population]:
        """Integrate to ``stop``, recording observations and processing cell events."""
        cfg = self.configuration
        tf = cfg.time_factor
        eps = 1e-12 * max(1.0, abs(stop))
        while True:
            targets = [float(g) for g in grid[k:] if t + eps < g < stop - eps]
            if stop - t <= eps:
                return stop, pop
            n = pop.n
            if n == 0 and pop.env.size == 0:  # nothing left to integrate
                for tj in targets:
                    self._observe(obs, pop, tj / tf)
                return stop, pop
            t_eval = np.array([*targets, stop])
            E = pop.E
            size = n * (len(self.model.cell_variables) + 1) + pop.env.size
            if cfg.method in _IMPLICIT_METHODS and size > IMPLICIT_STATE_LIMIT:
                raise SolverError(
                    f"{pop.n} cells give {size} coupled state variables, too many for "
                    f"{cfg.method}, which keeps a dense Jacobian; use RK45 or DOP853 "
                    f"(explicit methods suit populations of non-stiff cells)"
                )

            def rhs(t_: float, z: np.ndarray, n: int = n) -> np.ndarray:
                interrupt(t_)
                self.stats["rhs_evaluations"] += 1
                if not np.all(np.isfinite(z)):
                    raise SolverError(f"integrator state contains non-finite values at t={t_:g} s")
                X, H, env = self._unpack(z, n)
                if (
                    not np.all(np.isfinite(X))
                    or not np.all(np.isfinite(env))
                    or not np.all(np.isfinite(H))
                ):
                    raise SolverError(f"unpacked state contains non-finite values at t={t_:g} s")
                if n and np.any(X[:, self.model.volume_index] <= 0):
                    raise SolverError(f"cell volume became non-positive at t={t_:g} s")
                try:
                    dX, dH, denv = self._derivatives(X, env)
                except ValueError as exc:
                    raise SolverError(
                        f"invalid runtime parameter or bridge at t={t_:g} s: {exc}"
                    ) from exc
                packed = np.concatenate(
                    [(dX / self._cell_scale).ravel(), dH, denv / self._env_scale]
                )
                if not np.all(np.isfinite(packed)):
                    raise SolverError(f"packed derivatives contain non-finite values at t={t_:g} s")
                return packed

            def event(t_: float, z: np.ndarray, n: int = n, E: np.ndarray = E) -> float:
                if n == 0:
                    return 1.0
                X, H, env = self._unpack(z, n)
                div, death = self._event_margins(X, H, E, env)
                return float(min(div.min(), death.min()))

            event.terminal = True  # type: ignore[attr-defined]
            event.direction = -1  # type: ignore[attr-defined]
            self.stats["integrator_restarts"] += 1
            sol = solve_ivp(
                rhs,
                (t, stop),
                self._pack(pop),
                method=cfg.method,
                t_eval=t_eval,
                events=event,
                rtol=cfg.rtol,
                atol=cfg.atol,
            )
            if not sol.success:
                raise SolverError(f"integration failed after t={t:g} s: {sol.message}")
            if not np.all(np.isfinite(sol.y)):
                raise SolverError(f"integrator returned non-finite state values after t={t:g} s")
            if sol.status == 1:  # a cell event
                t_event = float(sol.t_events[0][0])
                z_event = sol.y_events[0][0]
            else:
                t_event = None
            for j, tj in enumerate(sol.t):
                if t_event is not None and tj >= t_event:
                    break
                if tj < stop - eps:
                    X, H, env = self._unpack(sol.y[:, j], n)
                    self._observe(
                        obs,
                        Population(
                            X,
                            pop.ids,
                            H,
                            pop.E,
                            env,
                            pop.next_id,
                            pop.divisions,
                            pop.deaths,
                            deaths_by_cause=pop.deaths_by_cause,
                        ),
                        tj / tf,
                    )
                    k += 1
            if t_event is None:
                pop.X, pop.H, pop.env = self._unpack(sol.y[:, -1], n)
                return stop, pop
            pop.X, pop.H, pop.env = self._unpack(z_event, n)
            t = t_event
            X, H, env = pop.X, pop.H, pop.env
            div, death = self._event_margins(X, H, pop.E, env)
            forced = int(np.argmin(np.minimum(div, death)))
            self._process_events(pop, t, rng, forced)
            self._settle(pop, t, rng)
            k = int(np.searchsorted(grid, t + eps))
            if abs(t - float(grid[k - 1])) <= eps * 10 and len(obs.times) < k:
                self._observe(obs, pop, float(grid[k - 1]) / tf)  # post-event state

    def _observe(self, obs: _Observations, p: Population, t_cfg: float) -> None:
        obs.times.append(t_cfg)
        obs.rows.append(self._aggregate(p))
        stride = self.configuration.snapshot_every
        end = self.configuration.t_end
        if (
            stride is None
            or (len(obs.times) - 1) % stride == 0
            or abs(t_cfg - end) <= 1e-9 * max(1.0, abs(end))
        ):
            order = np.argsort(p.ids)
            obs.snapshots.append((t_cfg, p.ids[order].copy(), p.X[order].copy()))

    def _validate_final(self, p: Population) -> ValidationReport:
        report = ValidationReport()
        if (
            not np.all(np.isfinite(p.X))
            or not np.all(np.isfinite(p.env))
            or not np.all(np.isfinite(p.H))
            or (self.model.deaths and not np.all(np.isfinite(p.E)))
        ):
            report.error("state.non_finite", "non-finite values in the final population state")
            return report
        tol = -1e-9
        scaled_x = p.X / self._cell_scale
        if p.n and scaled_x.min() < tol * max(1.0, float(np.abs(scaled_x).max())):
            report.error("state.negative", "a cell variable became negative beyond tolerance")
        scaled_e = p.env / self._env_scale if p.env.size else p.env
        if p.env.size and scaled_e.min() < tol * max(1.0, float(np.abs(scaled_e).max())):
            report.error("state.negative", "an environment variable became negative")
        if p.n and p.X[:, self.model.volume_index].min() <= 0:
            report.error("state.cell_volume", "a cell has non-positive volume")
        return report

    def _checkpoint(
        self,
        t: float,
        rng: np.random.Generator,
        queue: EventQueue,
        p: Population,
        obs: _Observations,
        event_log: list[dict[str, Any]],
    ) -> Checkpoint:
        state = SimulationState(
            simulation_id=self.id,
            simulation_time=float(t),
            entity_states={"cells": float(p.n)},
            pending_events=[e.to_dict() for e in queue.pending()],
            random_state=dict(rng.bit_generator.state),
            metadata={"seed": self.seed, "model_hash": self.model.model_hash},
        )
        n_out = len(self.output_variables)
        snap_t = np.array([s[0] for s in obs.snapshots])
        return Checkpoint(
            state=state,
            times=np.asarray(obs.times, dtype=float),
            values_si=np.asarray(obs.rows, dtype=float).reshape(len(obs.times), n_out),
            expected_conserved=np.zeros((len(obs.times), 0)),
            event_log=list(event_log),
            extra={
                "population": p.to_dict(),
                "stats": dict(self.stats),
                "snapshot_times": encode_array(snap_t),
                "snapshot_ids": [s[1].tolist() for s in obs.snapshots],
                "snapshot_values": [encode_array(s[2]) for s in obs.snapshots],
            },
        )

    def _result(
        self,
        obs: _Observations,
        report: ValidationReport,
        wall_start: float,
        event_log: list[dict[str, Any]],
        resumed_from: float | None,
    ) -> SimulationResult:
        m = self.model
        factors = np.array([v.si_factor for v in self.output_variables])
        n_out = len(factors)
        values_si = np.asarray(obs.rows, dtype=float).reshape(len(obs.times), n_out)
        agents = self._agent_data(obs)
        metadata: dict[str, Any] = {
            "model_id": str(m.model_id),
            "model_version": m.model_version,
            "model_hash": m.model_hash,
            "representation": m.representation.value,
            "solver": self.configuration.model_dump(mode="json"),
            "solver_statistics": dict(self.stats),
            "wall_time_s": time.perf_counter() - wall_start,
            "lifecycle": [(s.value, ts.isoformat(), r) for s, ts, r in self.lifecycle.history],
            "events": event_log,
            "integration_segment_observations": SEGMENT_OBSERVATIONS,
            "assumptions": list(REPRESENTATION_ASSUMPTIONS),
            "aggregations": {
                f"{m.population_name}.count": "number of living cells",
                f"{m.population_name}.biomass": "sum of cell volumes",
                f"{m.population_name}.divisions": "cumulative number of divisions",
                f"{m.population_name}.deaths": "cumulative number of deaths",
                "(mean)": "arithmetic mean over living cells; the distribution is kept in the "
                "per-cell snapshots",
            },
            "bridges": [
                {
                    "label": b.bridge.label,
                    "source": m.cell_variables[b.index].name
                    if b.location == CELL
                    else m.env_variables[b.index].name,
                    "target": f"{b.target_parameter} of binding {b.target_binding_id}",
                    "mapping": b.bridge.mapping.describe(),
                    "aggregation": b.bridge.aggregation.value,
                    "assumptions": list(b.bridge.standard_assumptions),
                    "approximations": list(b.bridge.approximations),
                    "validation_status": b.bridge.validation_status.value,
                }
                for b in m.bridges
            ],
        }
        if resumed_from is not None:
            metadata["resumed_from_s"] = resumed_from
        return SimulationResult(
            simulation_id=self.id,
            status=self.status,
            times=np.asarray(obs.times, dtype=float),
            time_unit=self.configuration.time_unit,
            variables=self.output_variables,
            values=values_si / factors if values_si.size else values_si,
            seed=self.seed,
            validation=report,
            metadata=metadata,
            agents=agents,
        )

    def _agent_data(self, obs: _Observations) -> AgentData:
        m = self.model
        lineage = self._lineage_table()
        if obs.snapshots:
            times = np.concatenate([np.full(len(ids), t) for t, ids, _ in obs.snapshots])
            ids = np.concatenate([ids for _, ids, _ in obs.snapshots]).astype(np.int64)
            values = (
                np.vstack([x for *_, x in obs.snapshots])
                if ids.size
                else np.zeros((0, len(m.cell_variables)))
            )
        else:
            times, ids = np.zeros(0), np.zeros(0, dtype=np.int64)
            values = np.zeros((0, len(m.cell_variables)))
        snapshots: dict[str, np.ndarray] = {"time": times, "cell_id": ids}
        for i, v in enumerate(m.cell_variables):
            snapshots[v.name] = values[:, i] / v.si_factor
        snapshot_times = np.array([t for t, _, _ in obs.snapshots], dtype=float)
        return AgentData(snapshots=snapshots, lineage=lineage, snapshot_times=snapshot_times)

    def _lineage_table(self) -> dict[str, np.ndarray]:
        tf = self.configuration.time_factor
        lineage = self._final_lineage if self._final_lineage is not None else {}
        ids = sorted(lineage)
        rows = [lineage[i] for i in ids]
        return {
            "cell_id": np.array(ids, dtype=np.int64),
            "parent_id": np.array([r[0] for r in rows], dtype=np.int64),
            "generation": np.array([r[1] for r in rows], dtype=np.int64),
            "birth_time": np.array([r[2] / tf for r in rows], dtype=float),
            "end_time": np.array([r[3] / tf for r in rows], dtype=float),
            "fate": np.array([r[4] for r in rows], dtype=object),
            "cause": np.array([r[5] for r in rows], dtype=object),
        }


def _restore_observations(ck: Checkpoint) -> _Observations:
    obs = _Observations()
    obs.times = [float(x) for x in ck.times]
    obs.rows = [row.copy() for row in ck.values_si]
    snap_t = decode_array(ck.extra["snapshot_times"])
    obs.snapshots = [
        (float(t), np.array(ids, dtype=np.int64), decode_array(vals).reshape(len(ids), -1))
        for t, ids, vals in zip(
            snap_t, ck.extra["snapshot_ids"], ck.extra["snapshot_values"], strict=True
        )
    ]
    return obs
