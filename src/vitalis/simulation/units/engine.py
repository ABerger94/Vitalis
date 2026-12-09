"""Exact event engine for unit populations (e.g. hair follicles cycling through phases).

Every unit is in one named state. On entering a state it draws ``E ~ Exp(1)``; it
leaves when the cumulative hazard of the transitions out of that state, integrated over
its phase age, reaches ``E``. ``P(still in the state at age a) = exp(-H(a))``, so this
samples sojourn times exactly, including log-normal durations whose hazard depends on
age. With several exits, the cumulative hazards add and the exit taken is chosen in
proportion to the exits' hazards at the moment of leaving (competing risks).

Parameters are piecewise constant in time: they change only at intervention times. When
they change, the hazard each unit has accumulated so far is kept, and only the rest of
the sojourn follows the new values, so a temporary hazard multiplier shortens the
remaining time without resetting age.

Units are independent (decision D4), so all units are advanced together, vectorized:
the next transition time of every unit is computed in closed form (by inverting the
cumulative hazard; root finding for competing exits), and every unit whose time falls
before the next observation or intervention fires, round after round.

As in the other engines, segments end at fixed observation counts and at intervention
times only, and next-event times are recomputed at every segment start, so a run
resumed from a checkpoint repeats the uninterrupted run bit for bit.

Sustained interventions (``until``) follow decision D3: intervals are half-open
``[time, until)``; sustained interventions on the same parameter may not overlap; the
value in force is the base value with the one active sustained intervention applied, so
the order of a start and an end at the same instant cannot change it; instantaneous
interventions change the base value. A resumed run rebuilds the active set from the
pending events.
"""

from __future__ import annotations

import itertools
import logging
import math
import time
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

import numpy as np
from scipy.optimize import brentq

from vitalis.domain.identifiers import new_id
from vitalis.domain.units import parse_unit
from vitalis.domain.validation import ValidationReport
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
from vitalis.simulation.solvers.base import SolverConfiguration, SolverError
from vitalis.simulation.state import SimulationState
from vitalis.simulation.units.compiler import (
    REPRESENTATION_ASSUMPTIONS,
    STATIONARY,
    CompiledUnitPopulation,
    stationary_weights,
)

log = logging.getLogger(__name__)
S = SimulationStatus

#: Units fired per round never exceed this many rounds per observation interval
#: without at least one unit firing; a guard against a stuck loop.
_MAX_ROUNDS = 1_000_000


@dataclass
class Units:
    """State of every unit (arrays indexed by unit id)."""

    state: np.ndarray  # int64, index into the model's states
    entry: np.ndarray  # SI time the unit entered its state (negative: before t = 0)
    acc: np.ndarray  # cumulative hazard accumulated up to age ``acc_age``
    acc_age: np.ndarray  # phase age at the last parameter change (0 on entry)
    E: np.ndarray  # Exp(1) threshold drawn on entry
    counts: np.ndarray  # int64 (n_units, n_events): events each unit has had
    sojourns: list[list[Any]] = field(default_factory=list)

    @property
    def n(self) -> int:
        return int(self.state.size)

    def copy(self) -> Units:
        return Units(
            self.state.copy(),
            self.entry.copy(),
            self.acc.copy(),
            self.acc_age.copy(),
            self.E.copy(),
            self.counts.copy(),
            [list(s) for s in self.sojourns],
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "state": self.state.tolist(),
            "entry": encode_array(self.entry),
            "acc": encode_array(self.acc),
            "acc_age": encode_array(self.acc_age),
            "E": encode_array(self.E),
            "counts": self.counts.tolist(),
            "sojourns": [list(s) for s in self.sojourns],
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any], n_events: int) -> Units:
        state = np.array(d["state"], dtype=np.int64)
        counts = np.array(d["counts"], dtype=np.int64).reshape(state.size, n_events)
        return cls(
            state,
            decode_array(d["entry"]),
            decode_array(d["acc"]),
            decode_array(d["acc_age"]),
            decode_array(d["E"]),
            counts,
            [list(s) for s in d["sojourns"]],
        )


class _Observations:
    def __init__(self) -> None:
        self.times: list[float] = []  # configuration time unit
        self.rows: list[np.ndarray] = []
        #: (t_cfg, state, age_s, counts) per snapshot
        self.snapshots: list[tuple[float, np.ndarray, np.ndarray, np.ndarray]] = []

    def copy(self) -> _Observations:
        o = _Observations()
        o.times, o.rows, o.snapshots = list(self.times), list(self.rows), list(self.snapshots)
        return o


class UnitSimulation:
    """Runs a :class:`CompiledUnitPopulation`; same interface as :class:`Simulation`."""

    def __init__(
        self,
        model: CompiledUnitPopulation,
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
        self.stats: dict[str, int | float] = {"transitions": 0, "rounds": 0, "root_solves": 0}
        self._events = model.events
        self._event_index = {e: i for i, e in enumerate(self._events)}
        self._exits = [model.exits(s) for s in range(len(model.states))]
        self._competing = any(len(x) > 1 for x in self._exits)
        #: Base parameter values (SI) per transition; interventions change these.
        self._base: list[dict[str, float]] = []
        for tr in model.transitions:
            values = dict(tr.mechanism.params)
            if tr.mechanism.multiplier is not None:  # optional, default 1
                values.setdefault(tr.mechanism.multiplier, 1.0)
            self._base.append(values)
        self._params: list[dict[str, float]] = [dict(p) for p in self._base]
        self._sustained: dict[int, dict[str, Any]] = {}  # sequence -> payload, while active
        self.output_variables = self._output_variables()

    @property
    def status(self) -> SimulationStatus:
        return self.lifecycle.status

    # -- outputs ----------------------------------------------------------------------------
    def _output_variables(self) -> tuple[StateVariable, ...]:
        m = self.model
        pop = m.population_id
        out = [
            StateVariable(
                f"{pop}:count:{s}", pop, f"count:{s}", f"{m.population_name}.{s}", "count", 1.0
            )
            for s in m.states
        ]
        out += [
            StateVariable(
                f"{pop}:events:{e}",
                pop,
                f"events:{e}",
                f"{m.population_name}.{e} (cumulative)",
                "count",
                1.0,
            )
            for e in self._events
        ]
        return tuple(out)

    def _row(self, u: Units) -> np.ndarray:
        n_states = len(self.model.states)
        per_state = np.bincount(u.state, minlength=n_states).astype(float)
        events = u.counts.sum(axis=0).astype(float) if u.n else np.zeros(len(self._events))
        return np.concatenate([per_state, events])

    # -- hazards ----------------------------------------------------------------------------
    def _total_H(self, state: int, age: np.ndarray) -> np.ndarray:
        total = np.zeros_like(age, dtype=float)
        for k in self._exits[state]:
            tr = self.model.transitions[k]
            total = total + tr.mechanism.cumulative_hazard(age, self._params[k])
        return total

    def _next_times(self, u: Units, rows: np.ndarray | None = None) -> np.ndarray:
        """Absolute SI time of each unit's next transition (inf: never)."""
        idx = np.arange(u.n) if rows is None else rows
        out = np.full(idx.size, np.inf)
        states = u.state[idx]
        for s in np.unique(states):
            exits = self._exits[int(s)]
            if not exits:
                continue
            sel = np.flatnonzero(states == s)
            rows_s = idx[sel]
            acc_age = u.acc_age[rows_s]
            target = u.E[rows_s] - u.acc[rows_s] + self._total_H(int(s), acc_age)
            if len(exits) == 1:
                k = exits[0]
                tr = self.model.transitions[k]
                age = tr.mechanism.age_at(target, self._params[k])
            else:
                age = self._solve_competing(int(s), acc_age, target)
            out[sel] = u.entry[rows_s] + np.maximum(age, acc_age)
        return out

    def _solve_competing(self, state: int, lo: np.ndarray, target: np.ndarray) -> np.ndarray:
        exits = self._exits[state]
        his = np.min(
            np.vstack(
                [self.model.transitions[k].mechanism.age_at(target, self._params[k]) for k in exits]
            ),
            axis=0,
        )
        ages = np.empty(target.size)
        for i in range(target.size):
            a0, a1, tgt = float(lo[i]), float(his[i]), float(target[i])
            if not math.isfinite(a1):
                ages[i] = math.inf
                continue
            if a1 <= a0:
                ages[i] = a0
                continue

            def f(a: float, tgt: float = tgt) -> float:
                return float(self._total_H(state, np.array([a]))[0]) - tgt

            if f(a0) >= 0:
                ages[i] = a0
            elif f(a1) <= 0:  # rounding in the inverse: a1 is the root to within an ulp
                ages[i] = a1
            else:
                ages[i] = brentq(f, a0, a1, xtol=1e-14 * a1, rtol=1e-15)
            self.stats["root_solves"] = int(self.stats["root_solves"]) + 1
        return ages

    def _fold(self, u: Units, t: float, transitions: set[int]) -> None:
        """Bank the hazard accumulated so far before the parameters of ``transitions``
        change at time ``t``."""
        affected = {self.model.transitions[k].source for k in transitions}
        for s in affected:
            rows = np.flatnonzero(u.state == s)
            if rows.size == 0:
                continue
            age = np.maximum(t - u.entry[rows], u.acc_age[rows])
            u.acc[rows] += self._total_H(s, age) - self._total_H(s, u.acc_age[rows])
            u.acc_age[rows] = age

    # -- initial state -------------------------------------------------------------------
    def _initial_units(self, rng: np.random.Generator) -> Units:
        m = self.model
        n = m.initial_units
        u = Units(
            state=np.zeros(n, dtype=np.int64),
            entry=np.zeros(n),
            acc=np.zeros(n),
            acc_age=np.zeros(n),
            E=np.zeros(n),
            counts=np.zeros((n, len(self._events)), dtype=np.int64),
        )
        if m.initial_state != STATIONARY:
            u.state[:] = m.states.index(m.initial_state)
            u.E[:] = rng.standard_exponential(n)
            return u
        weights = np.array(stationary_weights(m))
        u.state[:] = rng.choice(len(m.states), size=n, p=weights)
        for s in range(len(m.states)):
            rows = np.flatnonzero(u.state == s)
            if rows.size == 0:
                continue
            k = self._exits[s][0]
            tr = m.transitions[k]
            biased = tr.mechanism.length_biased(rng, rows.size, self._params[k])
            age = rng.random(rows.size) * biased
            u.entry[rows] = -age
            # Conditioned on having survived to ``age``: threshold = H(age) + Exp(1).
            u.E[rows] = self._total_H(s, age) + rng.standard_exponential(rows.size)
        return u

    # -- transitions -----------------------------------------------------------------------
    def _fire(
        self, u: Units, rows: np.ndarray, times: np.ndarray, rng: np.random.Generator
    ) -> None:
        m = self.model
        record = bool(self.configuration.record_sojourns)
        tf = self.configuration.time_factor
        chosen = np.empty(rows.size, dtype=np.int64)
        draws = rng.random(rows.size) if self._competing else None
        states = u.state[rows]
        for s in np.unique(states):
            sel = np.flatnonzero(states == s)
            exits = self._exits[int(s)]
            if len(exits) == 1:
                chosen[sel] = exits[0]
                continue
            r = rows[sel]
            age = times[sel] - u.entry[r]
            h = np.vstack([m.transitions[k].mechanism.hazard(age, self._params[k]) for k in exits])
            total = h.sum(axis=0)
            cum = np.cumsum(h, axis=0) / np.where(total > 0, total, 1.0)
            assert draws is not None
            pick = (draws[sel][None, :] >= cum).sum(axis=0)
            chosen[sel] = np.asarray(exits)[np.minimum(pick, len(exits) - 1)]
        targets = np.array([m.transitions[k].target for k in chosen], dtype=np.int64)
        for k in np.unique(chosen):
            ev = m.transitions[int(k)].event
            if ev is not None:
                u.counts[rows[chosen == k], self._event_index[ev]] += 1
        if record:
            for i, r in enumerate(rows):
                u.sojourns.append(
                    [
                        int(r),
                        m.states[int(u.state[r])],
                        float(u.entry[r]) / tf,
                        float(times[i]) / tf,
                        m.states[int(targets[i])],
                        0,
                        int(u.entry[r] < 0),
                    ]
                )
        u.state[rows] = targets
        u.entry[rows] = times
        u.acc[rows] = 0.0
        u.acc_age[rows] = 0.0
        u.E[rows] = rng.standard_exponential(rows.size)
        self.stats["transitions"] = int(self.stats["transitions"]) + int(rows.size)
        if int(self.stats["transitions"]) > self.configuration.max_events:
            raise SolverError(f"exceeded max_events={self.configuration.max_events}")

    def _advance(self, u: Units, T: np.ndarray, until: float, rng: np.random.Generator) -> None:
        """Fire every transition due at or before ``until`` (updates ``T`` in place)."""
        for _ in range(_MAX_ROUNDS):
            rows = np.flatnonzero(until >= T)
            if rows.size == 0:
                return
            self.stats["rounds"] = int(self.stats["rounds"]) + 1
            times = T[rows].copy()
            self._fire(u, rows, times, rng)
            T[rows] = self._next_times(u, rows)
        raise SolverError("unit transitions keep firing without time advancing")

    # -- interventions ---------------------------------------------------------------------
    def _compile_interventions(self, report: ValidationReport) -> list[ScheduledEvent]:
        events: list[ScheduledEvent] = []
        windows: dict[tuple[int, str], list[tuple[float, float, str]]] = {}
        for seq, iv in enumerate(self.interventions):
            ref = iv.describe()
            try:
                k, name = self.model.resolve_parameter(iv.target)
            except KeyError as exc:
                report.error(
                    "intervention.unknown_target",
                    f"unit-population interventions target a transition parameter "
                    f"('<binding>.<parameter>'): {exc}",
                    ref,
                )
                continue
            tr = self.model.transitions[k]
            pdef = tr.mechanism.contract.parameter(name)
            assert pdef is not None
            if iv.operation.value == "multiply":
                value_si = iv.value.value
            else:
                try:
                    unit = pdef.unit or "1"
                    value_si = iv.value.to(unit).value * parse_unit(unit).factor
                except Exception as exc:
                    report.error("units.incompatible", f"intervention on '{iv.target}': {exc}", ref)
                    continue
            start = iv.time.to_si()
            end = iv.until.to_si() if iv.until is not None else None
            if end is not None:
                windows.setdefault((k, name), []).append((start, end, ref))
            payload = {
                "transition": k,
                "parameter": name,
                "target": f"{tr.binding_ref}.{name}",
                "operation": iv.operation.value,
                "value_si": value_si,
                "description": ref,
                "sustained": end is not None,
                "sequence": seq,
            }
            events.append(
                ScheduledEvent(
                    time=start, priority=0, sequence=2 * seq, kind="intervention", payload=payload
                )
            )
            if end is not None:
                events.append(
                    ScheduledEvent(
                        time=end,
                        priority=1,  # D3: at equal times, starts before ends
                        sequence=2 * seq + 1,
                        kind="intervention_end",
                        payload=payload,
                    )
                )
        for (k, name), spans in windows.items():
            spans.sort()
            for (_s0, e0, r0), (s1, _e1, r1) in itertools.pairwise(spans):
                if s1 < e0:
                    report.error(
                        "intervention.overlap",
                        f"sustained interventions '{r0}' and '{r1}' on "
                        f"'{self.model.transitions[k].binding_ref}.{name}' overlap; no "
                        "composition rule is declared for this parameter",
                        r1,
                    )
        return events

    def _effective(self, k: int, name: str) -> float:
        base = self._base[k][name]
        for pl in self._sustained.values():
            if pl["transition"] == k and pl["parameter"] == name:
                v = float(pl["value_si"])
                op = pl["operation"]
                return v if op == "set" else base + v if op == "add" else base * v
        return base

    def _apply_interventions(
        self, queue: EventQueue, u: Units, t: float, log_entries: list[dict[str, Any]]
    ) -> bool:
        due = queue.pop_due(t, 1e-12 * max(1.0, abs(t)))
        if not due:
            return False
        changed = {int(e.payload["transition"]) for e in due}
        self._fold(u, t, changed)
        entries: list[tuple[int, str, dict[str, Any]]] = []
        for event in due:
            pl = event.payload
            k, name = int(pl["transition"]), str(pl["parameter"])
            before = self._params[k][name]
            if event.kind == "intervention_end":
                self._sustained.pop(int(pl["sequence"]), None)
            elif pl["sustained"]:
                self._sustained[int(pl["sequence"])] = pl
            else:
                v, op = float(pl["value_si"]), pl["operation"]
                b = self._base[k][name]
                self._base[k][name] = v if op == "set" else b + v if op == "add" else b * v
            entries.append(
                (
                    k,
                    name,
                    {
                        "time_s": event.time,
                        "kind": event.kind,
                        "description": pl["description"],
                        "variable": pl["target"],
                        "before_si": before,
                    },
                )
            )
        # Values in force once every event due at this instant has been applied (D3).
        for k, name in {(k, name) for k, name, _ in entries}:
            self._params[k][name] = max(self._effective(k, name), 0.0)
        for k, name, entry in entries:
            raw = self._effective(k, name)
            entry["after_si"] = self._params[k][name]
            entry["clipped_to_zero"] = raw < 0
            log_entries.append(entry)
        for tr_params, tr in zip(self._params, self.model.transitions, strict=True):
            for name, v in tr_params.items():
                if not math.isfinite(v):
                    raise SolverError(f"parameter '{tr.binding_ref}.{name}' became non-finite")
        return True

    def _restore_interventions(self, queue: EventQueue, events: list[ScheduledEvent]) -> None:
        """D3: rebuild the active sustained set and the parameters from the pending queue."""
        pending = {(e.kind, e.sequence) for e in queue.pending()}
        self._sustained = {}
        for e in events:
            if e.kind != "intervention" or not e.payload["sustained"]:
                continue
            started = ("intervention", e.sequence) not in pending
            ended = ("intervention_end", e.sequence + 1) not in pending
            if started and not ended:
                self._sustained[int(e.payload["sequence"])] = e.payload
        for k, tr_params in enumerate(self._params):
            for name in tr_params:
                tr_params[name] = max(self._effective(k, name), 0.0)

    # -- run ----------------------------------------------------------------------------------
    def run(
        self,
        *,
        control: RunControl | None = None,
        progress: ProgressCallback | None = None,
        checkpoint_every: int | None = None,
        on_checkpoint: CheckpointCallback | None = None,
        resume: Checkpoint | None = None,
    ) -> SimulationResult:
        cfg = self.configuration
        tf = cfg.time_factor
        wall_start = time.perf_counter()
        report = ValidationReport()
        self.lifecycle.transition(S.VALIDATING)
        events = self._compile_interventions(report)
        if not report.is_valid:
            self.lifecycle.transition(S.FAILED, "validation failed")
            return self._result(_Observations(), report, wall_start, [], None, None)

        self.lifecycle.transition(S.INITIALIZING)
        rng = np.random.Generator(np.random.PCG64(self.seed))
        event_log: list[dict[str, Any]] = []
        obs = _Observations()
        if resume is not None:
            st = resume.state
            t = st.simulation_time
            rng.bit_generator.state = st.random_state
            queue = EventQueue([ScheduledEvent.from_dict(e) for e in st.pending_events])
            u = Units.from_dict(resume.extra["units"], len(self._events))
            self._base = [dict(p) for p in resume.extra["base_parameters"]]
            self._params = [dict(p) for p in self._base]
            self._restore_interventions(queue, events)
            obs = _restore_observations(resume)
            event_log = list(resume.event_log)
            self.stats.update(resume.extra.get("stats", {}))
        else:
            t = 0.0
            queue = EventQueue([e for e in events if e.time >= 0.0])
            try:
                u = self._initial_units(rng)
                self._apply_interventions(queue, u, t, event_log)
            except SolverError as exc:
                report.error("solver.failed", str(exc))
                self.lifecycle.transition(S.FAILED, str(exc))
                return self._result(obs, report, wall_start, event_log, None, None)
            self._observe(obs, u, t, 0.0)

        origin = float(resume.times[0]) if resume is not None else 0.0
        grid = cfg.observation_times(origin) * tf
        n_total = len(grid) - 1
        eps = 1e-12 * max(1.0, abs(grid[-1]))
        k = int(np.searchsorted(grid, t + eps))
        last_ckpt_k = k - 1
        reported = -1.0

        self.lifecycle.transition(S.RUNNING)
        try:
            while k <= n_total:
                seg_end_k = min(n_total, (k // SEGMENT_OBSERVATIONS + 1) * SEGMENT_OBSERVATIONS)
                seg_end = float(grid[seg_end_k])
                due = [e for e in queue.times_in(t, seg_end) if e > t + eps]
                stop = min(due) if due else seg_end
                T = self._next_times(u)
                while k <= n_total and float(grid[k]) < stop - eps:
                    self._advance(u, T, float(grid[k]), rng)
                    t = float(grid[k])
                    self._observe(obs, u, t, t / tf)
                    k += 1
                    reported = self._report(progress, reported, k - 1, n_total)
                    if self._check_control(control):
                        break
                if control is not None and control.cancelled and k <= n_total:
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
                self._advance(u, T, stop, rng)
                t = stop
                self._apply_interventions(queue, u, t, event_log)
                if k <= n_total and abs(float(grid[k]) - t) <= eps * 10:
                    self._observe(obs, u, t, float(grid[k]) / tf)
                    k += 1
                    reported = self._report(progress, reported, k - 1, n_total)
                if (
                    checkpoint_every
                    and on_checkpoint is not None
                    and k <= n_total
                    and (k - 1) - last_ckpt_k >= checkpoint_every
                    and abs(t - float(grid[k - 1])) <= eps * 10
                ):
                    last_ckpt_k = k - 1
                    self.last_checkpoint = self._checkpoint(t, rng, queue, u, obs, event_log)
                    on_checkpoint(self.last_checkpoint)
        except SolverError as exc:
            report.error("solver.failed", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))

        self.last_checkpoint = self._checkpoint(t, rng, queue, u, obs, event_log)
        self.final_state = self.last_checkpoint.state
        if self.status is S.CANCELLED and on_checkpoint is not None:
            on_checkpoint(self.last_checkpoint)
        if self.status is S.RUNNING:
            report.extend(self._validate_final(u))
            if report.is_valid:
                self.lifecycle.transition(S.COMPLETED)
            else:
                self.lifecycle.transition(S.FAILED, "final state validation failed")
        resumed_from = None if resume is None else resume.state.simulation_time
        return self._result(obs, report, wall_start, event_log, resumed_from, (u, t))

    # -- bookkeeping ------------------------------------------------------------------------
    @staticmethod
    def _report(progress: ProgressCallback | None, reported: float, done: int, total: int) -> float:
        if progress is None or not total:
            return reported
        frac = min(1.0, done / total)
        if frac >= reported + 0.005 or (frac == 1.0 and reported < 1.0):
            progress(frac)
            return frac
        return reported

    def _check_control(self, control: RunControl | None) -> bool:
        """Honour pause; True when the run was cancelled."""
        if control is None:
            return False
        if control.paused and not control.cancelled:
            self.lifecycle.transition(S.PAUSED)
            control.wait_until_running()
            if not control.cancelled:
                self.lifecycle.transition(S.RUNNING)
        if control.cancelled and self.status is S.PAUSED:
            self.lifecycle.transition(S.RUNNING)
        return control.cancelled

    def _observe(self, obs: _Observations, u: Units, t_si: float, t_cfg: float) -> None:
        obs.times.append(t_cfg)
        obs.rows.append(self._row(u))
        stride = self.configuration.snapshot_every
        end = self.configuration.t_end
        n = len(obs.times) - 1
        if (
            n == 0
            or (stride is not None and n % stride == 0)
            or abs(t_cfg - end) <= 1e-9 * max(1.0, abs(end))
        ):
            obs.snapshots.append((t_cfg, u.state.copy(), t_si - u.entry, u.counts.copy()))

    def _validate_final(self, u: Units) -> ValidationReport:
        report = ValidationReport()
        if not (np.all(np.isfinite(u.entry)) and np.all(np.isfinite(u.acc))):
            report.error("state.non_finite", "non-finite values in the final unit state")
        n_states = len(self.model.states)
        if u.n and (u.state.min() < 0 or u.state.max() >= n_states):
            report.error("state.unknown", "a unit is in an undeclared state")
        return report

    def _checkpoint(
        self,
        t: float,
        rng: np.random.Generator,
        queue: EventQueue,
        u: Units,
        obs: _Observations,
        event_log: list[dict[str, Any]],
    ) -> Checkpoint:
        state = SimulationState(
            simulation_id=self.id,
            simulation_time=float(t),
            entity_states={"units": float(u.n)},
            pending_events=[e.to_dict() for e in queue.pending()],
            random_state=dict(rng.bit_generator.state),
            metadata={"seed": self.seed, "model_hash": self.model.model_hash},
        )
        n_out = len(self.output_variables)
        return Checkpoint(
            state=state,
            times=np.asarray(obs.times, dtype=float),
            values_si=np.asarray(obs.rows, dtype=float).reshape(len(obs.times), n_out),
            expected_conserved=np.zeros((len(obs.times), 0)),
            event_log=list(event_log),
            extra={
                "units": u.to_dict(),
                "base_parameters": [dict(p) for p in self._base],
                "stats": dict(self.stats),
                "snapshots": [
                    {
                        "time": s[0],
                        "state": s[1].tolist(),
                        "age": encode_array(s[2]),
                        "counts": s[3].tolist(),
                    }
                    for s in obs.snapshots
                ],
            },
        )

    def _result(
        self,
        obs: _Observations,
        report: ValidationReport,
        wall_start: float,
        event_log: list[dict[str, Any]],
        resumed_from: float | None,
        final: tuple[Units, float] | None,
    ) -> SimulationResult:
        m = self.model
        n_out = len(self.output_variables)
        values = np.asarray(obs.rows, dtype=float).reshape(len(obs.times), n_out)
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
            "unit_population": {
                "unit": m.unit_name,
                "variable": m.variable,
                "states": list(m.states),
                "initial_units": m.initial_units,
                "initial_state": m.initial_state,
                "transitions": [
                    {
                        "binding": tr.binding_ref,
                        "mechanism": f"{tr.mechanism.contract.key}@{tr.mechanism.contract.version}",
                        "source": m.states[tr.source],
                        "target": m.states[tr.target],
                        "event": tr.event,
                    }
                    for tr in m.transitions
                ],
            },
            "aggregations": {
                **{f"{m.population_name}.{s}": f"number of units in state '{s}'" for s in m.states},
                **{
                    f"{m.population_name}.{e} (cumulative)": f"cumulative number of '{e}' events"
                    for e in self._events
                },
            },
        }
        if resumed_from is not None:
            metadata["resumed_from_s"] = resumed_from
        return SimulationResult(
            simulation_id=self.id,
            status=self.status,
            times=np.asarray(obs.times, dtype=float),
            time_unit=self.configuration.time_unit,
            variables=self.output_variables,
            values=values,
            seed=self.seed,
            validation=report,
            metadata=metadata,
            agents=self._agent_data(obs, final),
        )

    def _agent_data(self, obs: _Observations, final: tuple[Units, float] | None) -> AgentData:
        m = self.model
        tf = self.configuration.time_factor
        if obs.snapshots:
            n = len(obs.snapshots[0][1])
            times = np.concatenate([np.full(n, s[0]) for s in obs.snapshots])
            ids = np.tile(np.arange(n, dtype=np.int64), len(obs.snapshots))
            states = np.concatenate([s[1] for s in obs.snapshots])
            ages = np.concatenate([s[2] for s in obs.snapshots]) / tf
            counts = (
                np.vstack([s[3] for s in obs.snapshots])
                if n
                else np.zeros((0, len(self._events)), dtype=np.int64)
            )
        else:
            times, ids, ages = np.zeros(0), np.zeros(0, dtype=np.int64), np.zeros(0)
            states = np.zeros(0, dtype=np.int64)
            counts = np.zeros((0, len(self._events)), dtype=np.int64)
        names = np.array(m.states, dtype=object)
        snapshots: dict[str, np.ndarray] = {
            "time": times,
            "unit_id": ids,
            m.variable: names[np.asarray(states, dtype=np.int64)]
            if len(states)
            else np.zeros(0, dtype=object),
            f"{m.variable}_age": np.asarray(ages, dtype=float),
        }
        for i, e in enumerate(self._events):
            snapshots[e] = counts[:, i].astype(np.int64)
        rows = [list(s) for s in (final[0].sojourns if final is not None else [])]
        if final is not None and self.configuration.record_sojourns:
            u, t_end = final
            for r in range(u.n):  # sojourns in progress at the end are right-censored
                rows.append(
                    [
                        r,
                        m.states[int(u.state[r])],
                        float(u.entry[r]) / tf,
                        t_end / tf,
                        "",
                        1,
                        int(u.entry[r] < 0),
                    ]
                )
        sojourns: dict[str, np.ndarray] = {
            "unit_id": np.array([r[0] for r in rows], dtype=np.int64),
            "state": np.array([r[1] for r in rows], dtype=object),
            "entry_time": np.array([r[2] for r in rows], dtype=float),
            "exit_time": np.array([r[3] for r in rows], dtype=float),
            "next_state": np.array([r[4] for r in rows], dtype=object),
            "censored": np.array([r[5] for r in rows], dtype=np.int64),
            "left_truncated": np.array([r[6] for r in rows], dtype=np.int64),
        }
        snapshot_times = np.array([s[0] for s in obs.snapshots], dtype=float)
        return AgentData(snapshots=snapshots, lineage=sojourns, snapshot_times=snapshot_times)


def _restore_observations(ck: Checkpoint) -> _Observations:
    obs = _Observations()
    obs.times = [float(x) for x in ck.times]
    obs.rows = [row.copy() for row in ck.values_si]
    obs.snapshots = [
        (
            float(s["time"]),
            np.array(s["state"], dtype=np.int64),
            decode_array(s["age"]),
            np.array(s["counts"], dtype=np.int64).reshape(len(s["state"]), -1),
        )
        for s in ck.extra["snapshots"]
    ]
    return obs
