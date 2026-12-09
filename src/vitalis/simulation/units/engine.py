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

Unit variables (milestone A3, decision D6): every unit carries its own values of the
numeric variables of the unit and its compartments. They change only when the unit
takes a transition (the transition's ``updates``, clipped to each variable's valid
range), so a unit's hazards stay piecewise constant in time. Bridged parameters are
read from the unit's values (``per_individual``) or from shared environment variables
(``shared``), which interventions can change like parameters, with the same D3 rules.
Threshold transitions fire as soon as their condition holds, before any hazard-driven
exit of the same state; fixed-duration transitions fire at exactly their duration.
Models without unit variables, environment variables, bridges or these transitions
run exactly as before: the same random draws in the same order, the same outputs.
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
    evaluate_environment_rules,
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
    #: (n_units, n_variables) SI values of the unit variables (A3).
    vars: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))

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
            self.vars.copy(),
        )

    def to_dict(self) -> dict[str, Any]:
        d = {
            "state": self.state.tolist(),
            "entry": encode_array(self.entry),
            "acc": encode_array(self.acc),
            "acc_age": encode_array(self.acc_age),
            "E": encode_array(self.E),
            "counts": self.counts.tolist(),
            "sojourns": [list(s) for s in self.sojourns],
        }
        if self.vars.size or (self.vars.ndim == 2 and self.vars.shape[1]):
            d["vars"] = encode_array(self.vars.ravel())
            d["n_vars"] = int(self.vars.shape[1])
        return d

    @classmethod
    def from_dict(cls, d: dict[str, Any], n_events: int) -> Units:
        state = np.array(d["state"], dtype=np.int64)
        counts = np.array(d["counts"], dtype=np.int64).reshape(state.size, n_events)
        n_vars = int(d.get("n_vars", 0))
        values = (
            decode_array(d["vars"]).reshape(state.size, n_vars)
            if n_vars
            else np.zeros((state.size, 0))
        )
        return cls(
            state,
            decode_array(d["entry"]),
            decode_array(d["acc"]),
            decode_array(d["acc_age"]),
            decode_array(d["E"]),
            counts,
            [list(s) for s in d["sojourns"]],
            values,
        )


class _Observations:
    def __init__(self) -> None:
        self.times: list[float] = []  # configuration time unit
        self.rows: list[np.ndarray] = []
        #: (t_cfg, state, age_s, counts, unit variables SI) per snapshot
        self.snapshots: list[tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []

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
        #: Hazard-driven exits per state (threshold exits are kept apart).
        self._exits = [
            tuple(k for k in model.exits(s) if model.transitions[k].mechanism.timing == "hazard")
            for s in range(len(model.states))
        ]
        self._thresholds = [
            tuple(k for k in model.exits(s) if model.transitions[k].mechanism.timing == "threshold")
            for s in range(len(model.states))
        ]
        self._competing = any(len(x) > 1 for x in self._exits)
        self._bridged = [model.bridged(k) for k in range(len(model.transitions))]
        self._has_updates = any(tr.updates for tr in model.transitions)
        if self._has_updates:
            self.stats["clipped_updates"] = 0
        #: Transition rules run when a unit takes each transition, in dependency order.
        self._rules_for = [
            tuple(r for r in model.rules if (r.source, r.target) == (tr.source, tr.target))
            for tr in model.transitions
        ]
        if model.rules:
            self.stats["clipped_rule_values"] = 0
        if any(v.cv is not None for v in model.variables):
            self.stats["clipped_initial_values"] = 0
        #: Shared environment values (SI): base values and the values in force.
        self._env_base = [v.initial_si for v in model.environment]
        self._env = list(self._env_base)
        self._derive_environment()
        n_vars = len(model.variables)
        self._var_lo = np.array(
            [-np.inf if v.lower_si is None else v.lower_si for v in model.variables]
        ).reshape(n_vars)
        self._var_hi = np.array(
            [np.inf if v.upper_si is None else v.upper_si for v in model.variables]
        ).reshape(n_vars)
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
        out += [
            StateVariable(
                f"{pop}:mean:{v.entity_id}:{v.variable}",
                v.entity_id,
                f"mean:{v.variable}",
                f"{m.population_name}.{v.label} (mean)",
                v.unit,
                v.factor,
            )
            for v in m.variables
        ]
        out += [
            StateVariable(
                f"{v.entity_id}:{v.variable}", v.entity_id, v.variable, v.label, v.unit, v.factor
            )
            for v in m.environment
        ]
        return tuple(out)

    def _row(self, u: Units) -> np.ndarray:
        n_states = len(self.model.states)
        per_state = np.bincount(u.state, minlength=n_states).astype(float)
        events = u.counts.sum(axis=0).astype(float) if u.n else np.zeros(len(self._events))
        if not self.model.variables and not self.model.environment:
            return np.concatenate([per_state, events])
        means = u.vars.mean(axis=0) if u.n else np.full(len(self.model.variables), np.nan)
        return np.concatenate([per_state, events, means, np.array(self._env, dtype=float)])

    def _derive_environment(self) -> None:
        """Recompute derived environment variables from the values in force (D8)."""
        if not self.model.environment_rules:
            return
        try:
            self._env = evaluate_environment_rules(
                self.model.environment_rules,
                self._env,
                [v.non_negative for v in self.model.environment],
            )
        except ValueError as exc:
            raise SolverError(str(exc)) from exc

    # -- parameters -------------------------------------------------------------------------
    def _p(self, k: int, u: Units | None = None, rows: np.ndarray | None = None) -> Any:
        """Parameter values of transition ``k`` for units ``rows``: the values in force,
        with bridged parameters read from each unit's variables or the environment."""
        bridges = self._bridged[k]
        if not bridges:
            return self._params[k]
        p: dict[str, Any] = dict(self._params[k])
        for b in bridges:
            if b.shared:
                x = np.array([self._env[b.source]])
            else:
                assert u is not None and rows is not None
                x = u.vars[rows, b.source]
            y = b.mapping(x)
            lo = b.lower_si if b.lower_si is not None else (0.0 if b.non_negative else None)
            if lo is not None or b.upper_si is not None:
                y = np.clip(y, lo, b.upper_si)
            p[b.parameter] = float(y[0]) if b.shared else y
        return p

    def _met(self, s: int, u: Units, rows: np.ndarray) -> np.ndarray:
        """Index of the first threshold exit of state ``s`` each unit meets (-1: none)."""
        pick = np.full(rows.size, -1, dtype=np.int64)
        for k in reversed(self._thresholds[s]):
            tr = self.model.transitions[k]
            assert tr.watch is not None
            met = tr.mechanism.met(u.vars[rows, tr.watch], self._p(k, u, rows))
            pick = np.where(met, k, pick)
        return pick

    # -- hazards ----------------------------------------------------------------------------
    def _total_H(
        self, state: int, age: np.ndarray, u: Units | None = None, rows: np.ndarray | None = None
    ) -> np.ndarray:
        total = np.zeros_like(age, dtype=float)
        for k in self._exits[state]:
            tr = self.model.transitions[k]
            total = total + tr.mechanism.cumulative_hazard(age, self._p(k, u, rows))
        return total

    def _next_times(
        self, u: Units, rows: np.ndarray | None = None, now: float = -math.inf
    ) -> np.ndarray:
        """Absolute SI time of each unit's next transition (inf: never)."""
        idx = np.arange(u.n) if rows is None else rows
        out = np.full(idx.size, np.inf)
        states = u.state[idx]
        for s in np.unique(states):
            exits = self._exits[int(s)]
            thresholds = self._thresholds[int(s)]
            if not exits and not thresholds:
                continue
            sel = np.flatnonzero(states == s)
            rows_s = idx[sel]
            acc_age = u.acc_age[rows_s]
            if exits:
                target = u.E[rows_s] - u.acc[rows_s] + self._total_H(int(s), acc_age, u, rows_s)
                if len(exits) == 1:
                    k = exits[0]
                    tr = self.model.transitions[k]
                    age = tr.mechanism.age_at(target, self._p(k, u, rows_s))
                else:
                    age = self._solve_competing(int(s), acc_age, target, u, rows_s)
                out[sel] = u.entry[rows_s] + np.maximum(age, acc_age)
            if thresholds:
                met = self._met(int(s), u, rows_s) >= 0
                if met.any():
                    at = np.maximum(u.entry[rows_s] + acc_age, now)
                    out[sel] = np.where(met, at, out[sel])
        return out

    def _solve_competing(
        self,
        state: int,
        lo: np.ndarray,
        target: np.ndarray,
        u: Units | None = None,
        rows: np.ndarray | None = None,
    ) -> np.ndarray:
        exits = self._exits[state]
        his = np.min(
            np.vstack(
                [
                    self.model.transitions[k].mechanism.age_at(target, self._p(k, u, rows))
                    for k in exits
                ]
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

            row = None if rows is None else rows[i : i + 1]

            def f(a: float, tgt: float = tgt, row: np.ndarray | None = row) -> float:
                return float(self._total_H(state, np.array([a]), u, row)[0]) - tgt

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
            u.acc[rows] += self._total_H(s, age, u, rows) - self._total_H(
                s, u.acc_age[rows], u, rows
            )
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
            vars=np.tile(np.array([v.initial_si for v in m.variables], dtype=float), (n, 1)),
        )
        if m.initial_state != STATIONARY:
            u.state[:] = m.states.index(m.initial_state)
            u.E[:] = rng.standard_exponential(n)
            self._spread_initial(u, rng)
            return u
        weights = np.array(stationary_weights(m))
        u.state[:] = rng.choice(len(m.states), size=n, p=weights)
        for s in range(len(m.states)):
            rows = np.flatnonzero(u.state == s)
            if rows.size == 0:
                continue
            k = m.stationary_exits[s] if m.stationary_exits else self._exits[s][0]
            tr = m.transitions[k]
            biased = tr.mechanism.length_biased(rng, rows.size, self._p(k, u, rows))
            age = rng.random(rows.size) * biased
            u.entry[rows] = -age
            # Conditioned on having survived to ``age``: threshold = H(age) + Exp(1).
            u.E[rows] = self._total_H(s, age, u, rows) + rng.standard_exponential(rows.size)
        self._spread_initial(u, rng)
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
            elif len(exits) > 1:
                r = rows[sel]
                age = times[sel] - u.entry[r]
                h = np.vstack(
                    [m.transitions[k].mechanism.hazard(age, self._p(k, u, r)) for k in exits]
                )
                total = h.sum(axis=0)
                cum = np.cumsum(h, axis=0) / np.where(total > 0, total, 1.0)
                assert draws is not None
                pick = (draws[sel][None, :] >= cum).sum(axis=0)
                chosen[sel] = np.asarray(exits)[np.minimum(pick, len(exits) - 1)]
            if self._thresholds[int(s)]:
                met = self._met(int(s), u, rows[sel])
                chosen[sel] = np.where(met >= 0, met, chosen[sel])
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
        if self._has_updates:
            self._update(u, rows, chosen)
        if self.model.rules:
            self._apply_rules(u, rows, chosen)
        u.state[rows] = targets
        u.entry[rows] = times
        u.acc[rows] = 0.0
        u.acc_age[rows] = 0.0
        u.E[rows] = rng.standard_exponential(rows.size)
        self.stats["transitions"] = int(self.stats["transitions"]) + int(rows.size)
        if int(self.stats["transitions"]) > self.configuration.max_events:
            raise SolverError(f"exceeded max_events={self.configuration.max_events}")

    def _update(self, u: Units, rows: np.ndarray, chosen: np.ndarray) -> None:
        """Apply the updates of the transitions just taken, clipped to valid ranges."""
        for k in np.unique(chosen):
            updates = self.model.transitions[int(k)].updates
            if not updates:
                continue
            r = rows[chosen == k]
            for up in updates:
                j = up.variable
                x = u.vars[r, j]
                if up.operation == "set":
                    new = np.full(r.size, up.value_si)
                elif up.operation == "add":
                    new = x + up.value_si
                else:
                    new = x * up.value_si
                clipped = np.clip(new, self._var_lo[j], self._var_hi[j])
                self.stats["clipped_updates"] = int(self.stats["clipped_updates"]) + int(
                    np.count_nonzero(clipped != new)
                )
                u.vars[r, j] = clipped

    def _apply_rules(self, u: Units, rows: np.ndarray, chosen: np.ndarray) -> None:
        """Run the transition rules of the transitions just taken (decision D7)."""
        for k in np.unique(chosen):
            rules = self._rules_for[int(k)]
            if not rules:
                continue
            r = rows[chosen == k]
            for rule in rules:
                values = {
                    port: np.full(r.size, self._env[i]) if shared else u.vars[r, i]
                    for port, shared, i in rule.inputs
                }
                out = rule.mechanism.apply(values, rule.mechanism.params)
                for port, j in rule.outputs:
                    new = np.asarray(out[port], dtype=float)
                    if not np.all(np.isfinite(new)):
                        raise SolverError(f"rule '{rule.binding_ref}' gave non-finite values")
                    clipped = np.clip(new, self._var_lo[j], self._var_hi[j])
                    self.stats["clipped_rule_values"] = int(
                        self.stats["clipped_rule_values"]
                    ) + int(np.count_nonzero(clipped != new))
                    u.vars[r, j] = clipped

    def _spread_initial(self, u: Units, rng: np.random.Generator) -> None:
        """Log-normal per-unit starting values (mean = the initial value, CV as declared).
        Drawn after every other initial draw, so models without spreads are unchanged."""
        for j, v in enumerate(self.model.variables):
            if v.cv is None:
                continue
            s2 = math.log1p(v.cv**2)
            draws = np.exp(
                math.log(v.initial_si) - s2 / 2 + math.sqrt(s2) * rng.standard_normal(u.n)
            )
            clipped = np.clip(draws, self._var_lo[j], self._var_hi[j])
            self.stats["clipped_initial_values"] = int(self.stats["clipped_initial_values"]) + int(
                np.count_nonzero(clipped != draws)
            )
            u.vars[:, j] = clipped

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
        m = self.model
        bridged = {(b.transition, b.parameter) for b in m.bridges}
        for seq, iv in enumerate(self.interventions):
            ref = iv.describe()
            env: int | None = None
            if m.environment:
                try:
                    env = m.resolve_environment(iv.target)
                except KeyError:
                    env = None
            if env is not None and env in m.derived_environment:
                report.error(
                    "intervention.derived_target",
                    f"'{m.environment[env].label}' is computed by an environment rule; "
                    "intervene on one of its inputs instead",
                    ref,
                )
                continue
            if env is not None:
                var = m.environment[env]
                if iv.operation.value == "multiply":
                    value_si = iv.value.value
                else:
                    try:
                        value_si = iv.value.to(var.unit).value * var.factor
                    except Exception as exc:
                        report.error(
                            "units.incompatible", f"intervention on '{iv.target}': {exc}", ref
                        )
                        continue
                slot = (-1 - env, var.variable)
                payload: dict[str, Any] = {
                    "transition": -1,
                    "environment": env,
                    "parameter": var.variable,
                    "target": var.label,
                }
            else:
                try:
                    k, name = m.resolve_parameter(iv.target)
                except KeyError as exc:
                    where = (
                        " or an environment variable ('<entity>:<variable>')"
                        if m.environment
                        else ""
                    )
                    report.error(
                        "intervention.unknown_target",
                        f"unit-population interventions target a transition parameter "
                        f"('<binding>.<parameter>'){where}: {exc}",
                        ref,
                    )
                    continue
                tr = m.transitions[k]
                if (k, name) in bridged:
                    report.error(
                        "intervention.bridged_target",
                        f"'{tr.binding_ref}.{name}' is supplied by a scale bridge; intervene on "
                        "the bridge's source instead",
                        ref,
                    )
                    continue
                pdef = tr.mechanism.contract.parameter(name)
                assert pdef is not None
                if iv.operation.value == "multiply":
                    value_si = iv.value.value
                else:
                    try:
                        unit = pdef.unit or "1"
                        if pdef.unit is None and tr.watch is not None:
                            unit = m.variables[tr.watch].unit
                        value_si = iv.value.to(unit).value * parse_unit(unit).factor
                    except Exception as exc:
                        report.error(
                            "units.incompatible", f"intervention on '{iv.target}': {exc}", ref
                        )
                        continue
                slot = (k, name)
                payload = {
                    "transition": k,
                    "parameter": name,
                    "target": f"{tr.binding_ref}.{name}",
                }
            start = iv.time.to_si()
            end = iv.until.to_si() if iv.until is not None else None
            if end is not None:
                windows.setdefault(slot, []).append((start, end, ref))
            payload.update(
                {
                    "operation": iv.operation.value,
                    "value_si": value_si,
                    "description": ref,
                    "sustained": end is not None,
                    "sequence": seq,
                }
            )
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
            target = (
                m.environment[-1 - k].label if k < 0 else f"{m.transitions[k].binding_ref}.{name}"
            )
            for (_s0, e0, r0), (s1, _e1, r1) in itertools.pairwise(spans):
                if s1 < e0:
                    report.error(
                        "intervention.overlap",
                        f"sustained interventions '{r0}' and '{r1}' on '{target}' overlap; no "
                        "composition rule is declared for this target",
                        r1,
                    )
        return events

    @staticmethod
    def _slot(pl: dict[str, Any]) -> tuple[int, str]:
        """(transition, parameter) of a parameter payload; (-1 - index, variable) of an
        environment payload."""
        if "environment" in pl:
            return -1 - int(pl["environment"]), str(pl["parameter"])
        return int(pl["transition"]), str(pl["parameter"])

    def _base_value(self, slot: tuple[int, str]) -> float:
        k, name = slot
        return self._env_base[-1 - k] if k < 0 else self._base[k][name]

    def _effective(self, k: int, name: str) -> float:
        base = self._base_value((k, name))
        for pl in self._sustained.values():
            if self._slot(pl) == (k, name):
                v = float(pl["value_si"])
                op = pl["operation"]
                return v if op == "set" else base + v if op == "add" else base * v
        return base

    def _current(self, slot: tuple[int, str]) -> float:
        k, name = slot
        return self._env[-1 - k] if k < 0 else self._params[k][name]

    def _set_current(self, slot: tuple[int, str]) -> tuple[float, bool]:
        """Put the value in force for ``slot``; returns it and whether it was clipped."""
        k, name = slot
        raw = self._effective(k, name)
        if k < 0:
            var = self.model.environment[-1 - k]
            value = max(raw, 0.0) if var.non_negative else raw
            self._env[-1 - k] = value
        else:
            pdef = self.model.transitions[k].mechanism.contract.parameter(name)
            value = max(raw, 0.0) if pdef is None or pdef.non_negative else raw
            self._params[k][name] = value
        return value, value != raw

    def _apply_interventions(
        self, queue: EventQueue, u: Units, t: float, log_entries: list[dict[str, Any]]
    ) -> bool:
        due = queue.pop_due(t, 1e-12 * max(1.0, abs(t)))
        if not due:
            return False
        changed: set[int] = set()
        for e in due:
            k, _ = self._slot(e.payload)
            if k >= 0:
                changed.add(k)
            elif self.model.environment_rules:
                # a derived variable may depend on this input: refresh every shared bridge
                changed.update(b.transition for b in self.model.bridges if b.shared)
            else:
                changed.update(
                    b.transition for b in self.model.bridges if b.shared and b.source == -1 - k
                )
        self._fold(u, t, changed)
        entries: list[tuple[tuple[int, str], dict[str, Any]]] = []
        for event in due:
            pl = event.payload
            slot = self._slot(pl)
            before = self._current(slot)
            if event.kind == "intervention_end":
                self._sustained.pop(int(pl["sequence"]), None)
            elif pl["sustained"]:
                self._sustained[int(pl["sequence"])] = pl
            else:
                v, op = float(pl["value_si"]), pl["operation"]
                b = self._base_value(slot)
                new = v if op == "set" else b + v if op == "add" else b * v
                k, name = slot
                if k < 0:
                    self._env_base[-1 - k] = new
                else:
                    self._base[k][name] = new
            entries.append(
                (
                    slot,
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
        clipped = {slot: self._set_current(slot)[1] for slot in {slot for slot, _ in entries}}
        self._derive_environment()
        for slot, entry in entries:
            entry["after_si"] = self._current(slot)
            entry["clipped_to_zero"] = clipped[slot]
            log_entries.append(entry)
        for tr_params, tr in zip(self._params, self.model.transitions, strict=True):
            for name, v in tr_params.items():
                if not math.isfinite(v):
                    raise SolverError(f"parameter '{tr.binding_ref}.{name}' became non-finite")
        for v, var in zip(self._env, self.model.environment, strict=True):
            if not math.isfinite(v):
                raise SolverError(f"environment variable '{var.label}' became non-finite")
        return True

    def _restore_interventions(self, queue: EventQueue, events: list[ScheduledEvent]) -> None:
        """D3: rebuild the active sustained set and the values in force from the pending
        queue."""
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
                self._set_current((k, name))
        for i in range(len(self._env)):
            self._set_current((-1 - i, self.model.environment[i].variable))
        self._derive_environment()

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
            if self.model.environment:
                self._env_base = [float(v) for v in resume.extra["environment_base"]]
                self._env = list(self._env_base)
            self._restore_interventions(queue, events)
            obs = _restore_observations(resume, len(self.model.variables))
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
                T = self._next_times(u, now=t)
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
            obs.snapshots.append(
                (t_cfg, u.state.copy(), t_si - u.entry, u.counts.copy(), u.vars.copy())
            )

    def _validate_final(self, u: Units) -> ValidationReport:
        report = ValidationReport()
        if not (
            np.all(np.isfinite(u.entry))
            and np.all(np.isfinite(u.acc))
            and np.all(np.isfinite(u.vars))
        ):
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
        extra: dict[str, Any] = {
            "units": u.to_dict(),
            "base_parameters": [dict(p) for p in self._base],
            "stats": dict(self.stats),
            "snapshots": [
                {
                    "time": s[0],
                    "state": s[1].tolist(),
                    "age": encode_array(s[2]),
                    "counts": s[3].tolist(),
                    **({"vars": encode_array(s[4].ravel())} if s[4].size else {}),
                }
                for s in obs.snapshots
            ],
        }
        if self.model.environment:
            extra["environment_base"] = list(self._env_base)
        return Checkpoint(
            state=state,
            times=np.asarray(obs.times, dtype=float),
            values_si=np.asarray(obs.rows, dtype=float).reshape(len(obs.times), n_out),
            expected_conserved=np.zeros((len(obs.times), 0)),
            event_log=list(event_log),
            extra=extra,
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
        if m.variables or m.environment:
            values = values / np.array([v.si_factor for v in self.output_variables])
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
            "assumptions": list(REPRESENTATION_ASSUMPTIONS) + self._extra_assumptions(),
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
        self._describe_typed_state(metadata)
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

    def _extra_assumptions(self) -> list[str]:
        m = self.model
        out: list[str] = []
        if m.variables:
            out.append(
                "Each unit's numeric variables change only when it takes a transition "
                "(declared updates); there is no continuous dynamics within a state."
            )
        if self._has_updates:
            out.append("Updated values are clipped to each variable's valid range.")
        if m.bridges:
            out.append(
                "Bridged parameters follow their source without delay and are clipped to "
                "the parameter's declared bounds (and to zero when non-negative)."
            )
        if m.environment:
            out.append(
                "Environment variables are shared by all units and constant except when an "
                "intervention changes them."
            )
        if m.environment_rules:
            out.append(
                "Derived environment variables follow their inputs at once (environment "
                "rules, re-evaluated whenever an input changes)."
            )
        if m.stationary_exits:
            out.append(
                "The stationary start leaves empty the states reachable only through exits "
                "whose rate is zero at time zero."
            )
        if m.rules:
            out.append(
                "Transition rules compute new unit values only when the unit takes their "
                "transition, after the transition's updates; results are clipped to each "
                "variable's valid range."
            )
        if any(v.cv is not None for v in m.variables):
            out.append("Units differ at the start only in the variables given a log-normal spread.")
        if any(tr.mechanism.timing == "threshold" for tr in m.transitions):
            out.append("Threshold exits fire at once and take precedence over hazard exits.")
        return out

    def _describe_typed_state(self, metadata: dict[str, Any]) -> None:
        """A3 additions to the metadata; nothing is added for models without them."""
        m = self.model
        up = metadata["unit_population"]
        if m.variables:
            up["variables"] = [
                {
                    "entity": v.entity_name,
                    "variable": v.variable,
                    "kind": v.kind.value,
                    "unit": v.unit,
                    "initial": v.initial_si / v.factor,
                    "lower": None if v.lower_si is None else v.lower_si / v.factor,
                    "upper": None if v.upper_si is None else v.upper_si / v.factor,
                    **({} if v.cv is None else {"initial_cv": v.cv}),
                }
                for v in m.variables
            ]
            for entry, tr in zip(up["transitions"], m.transitions, strict=True):
                if tr.updates:
                    entry["updates"] = [
                        {
                            "name": u.name,
                            "variable": m.variables[u.variable].label,
                            "operation": u.operation,
                            "value": u.value_si
                            if u.operation == "multiply"
                            else u.value_si / m.variables[u.variable].factor,
                        }
                        for u in tr.updates
                    ]
                if tr.watch is not None:
                    entry["watch"] = m.variables[tr.watch].label
        if m.rules:
            up["rules"] = [
                {
                    "binding": r.binding_ref,
                    "mechanism": f"{r.mechanism.contract.key}@{r.mechanism.contract.version}",
                    "on": f"{m.states[r.source]} -> {m.states[r.target]}",
                    "reads": [
                        (m.environment[i] if shared else m.variables[i]).label
                        for _p, shared, i in r.inputs
                    ],
                    "writes": [m.variables[j].label for _p, j in r.outputs],
                }
                for r in m.rules
            ]
        if m.environment:
            derived = m.derived_environment
            up["environment"] = [
                {
                    "variable": v.label,
                    "unit": v.unit,
                    "initial": v.initial_si / v.factor,
                    **({"derived": True} if i in derived else {}),
                }
                for i, v in enumerate(m.environment)
            ]
        if m.environment_rules:
            up["environment_rules"] = [
                {
                    "binding": r.binding_ref,
                    "mechanism": f"{r.mechanism.contract.key}@{r.mechanism.contract.version}",
                    "reads": [m.environment[i].label for _p, i in r.inputs],
                    "writes": [m.environment[i].label for _p, i in r.outputs],
                }
                for r in m.environment_rules
            ]
        if m.bridges:
            up["bridges"] = [
                {
                    "label": b.bridge.label,
                    "target": f"{m.transitions[b.transition].binding_ref}.{b.parameter}",
                    "source": (
                        m.environment[b.source] if b.shared else m.variables[b.source]
                    ).label,
                    "aggregation": b.bridge.aggregation.value,
                    "mapping": b.bridge.mapping.describe(),
                    "validation_status": b.bridge.validation_status.value,
                }
                for b in m.bridges
            ]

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
        if m.variables:
            values = (
                np.vstack([s[4] for s in obs.snapshots])
                if obs.snapshots
                else np.zeros((0, len(m.variables)))
            )
            for j, v in enumerate(m.variables):
                snapshots[v.label] = values[:, j] / v.factor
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


def _restore_observations(ck: Checkpoint, n_vars: int = 0) -> _Observations:
    obs = _Observations()
    obs.times = [float(x) for x in ck.times]
    obs.rows = [row.copy() for row in ck.values_si]
    obs.snapshots = [
        (
            float(s["time"]),
            np.array(s["state"], dtype=np.int64),
            decode_array(s["age"]),
            np.array(s["counts"], dtype=np.int64).reshape(len(s["state"]), -1),
            decode_array(s["vars"]).reshape(len(s["state"]), -1)
            if "vars" in s
            else np.zeros((len(s["state"]), n_vars)),
        )
        for s in ck.extra["snapshots"]
    ]
    return obs
