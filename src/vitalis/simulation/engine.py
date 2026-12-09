"""Simulation coordinator: lifecycle, synchronization boundaries, discrete events,
pause/cancel control, checkpoints and final-state validation."""

from __future__ import annotations

import logging
import threading
import time
from collections.abc import Callable, Sequence
from typing import Any
from uuid import UUID

import numpy as np

from vitalis.domain.identifiers import new_id
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.compiler import CompiledModel
from vitalis.simulation.events import (
    EventQueue,
    Intervention,
    ScheduledEvent,
    apply_event,
    compile_interventions,
)
from vitalis.simulation.lifecycle import Lifecycle, SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import (
    SolverConfiguration,
    SolverError,
    SolverInterrupted,
    SolverKind,
    get_solver,
)
from vitalis.simulation.state import SimulationState

log = logging.getLogger(__name__)
S = SimulationStatus

#: Observations per integration segment (an algorithm constant recorded in results).
SEGMENT_OBSERVATIONS = 1000


class RunControl:
    """Thread-safe pause / resume / cancel flags checked at synchronization boundaries."""

    def __init__(self) -> None:
        self._cancel = threading.Event()
        self._running = threading.Event()
        self._running.set()

    def cancel(self) -> None:
        self._cancel.set()
        self._running.set()  # wake a paused run so it can stop

    def pause(self) -> None:
        self._running.clear()

    def resume(self) -> None:
        self._running.set()

    @property
    def cancelled(self) -> bool:
        return self._cancel.is_set()

    @property
    def paused(self) -> bool:
        return not self._running.is_set()

    def wait_until_running(self, timeout: float | None = None) -> bool:
        return self._running.wait(timeout)


#: Backwards-compatible name from Sprint 1.
CancellationToken = RunControl


def draw_seed() -> int:
    """A fresh seed that is recorded, so even 'unseeded' runs are reproducible."""
    return int(np.random.SeedSequence().generate_state(1, dtype=np.uint64)[0] >> np.uint64(1))


def validate_final_state(
    model: CompiledModel, values_si: np.ndarray, expected_conserved: np.ndarray | None = None
) -> ValidationReport:
    """Check finiteness, non-negativity and conservation laws for every observation.

    ``expected_conserved`` (n_obs x n_laws) gives the conserved totals each observation
    must satisfy; it differs from the initial totals only where events added or removed
    material. Defaults to the totals of the first observation.
    """
    report = ValidationReport()
    if not np.all(np.isfinite(values_si)):
        report.error("result.non_finite", "simulation produced non-finite values")
        return report
    if values_si.size == 0:
        return report
    scale = float(np.max(np.abs(values_si)))
    neg_tol = 1e-9 * max(scale, 1e-300) + 1e-15
    for i, v in enumerate(model.variables):
        lowest = float(values_si[:, i].min())
        if lowest < -neg_tol:
            report.error(
                "result.negative_state",
                f"'{v.name}' became negative ({lowest / v.si_factor:g} {v.unit})",
                v.key,
            )
    laws = model.conservation_laws
    if len(laws):
        if expected_conserved is None:
            expected_conserved = np.tile(laws @ values_si[0], (len(values_si), 1))
        conserved = values_si @ laws.T
        for j, w in enumerate(laws):
            ref = float(np.abs(w) @ np.max(np.abs(values_si), axis=0))
            drift = float(np.max(np.abs(conserved[:, j] - expected_conserved[:, j])))
            if drift > 1e-6 * ref + 1e-15:
                report.error(
                    "result.conservation_violated",
                    f"conservation law {j} drifted by {drift:g} "
                    f"(relative {drift / max(ref, 1e-300):.2e})",
                )
    return report


#: Initial values closer than this factor to ``atol`` are resolved poorly by the ODE
#: integrator (measured: ~2.5% error for a decaying species at 1e3 x atol, ~16% at 1x).
ATOL_RESOLUTION_FACTOR = 1e4


def tolerance_preflight(model: CompiledModel, atol: float) -> ValidationReport:
    """Warn about non-zero initial values too small for the absolute tolerance (SI units).

    The integrator controls error to about ``atol + rtol * |y|``, so a species whose
    magnitude is comparable to ``atol`` is only resolved to ``atol``: the run completes
    but that species' relative accuracy is poor. Values that only become small later
    (decay) cannot be checked in advance."""
    report = ValidationReport()
    limit = ATOL_RESOLUTION_FACTOR * atol
    for v, y in zip(model.variables, model.y0, strict=True):
        if y != 0 and abs(y) < limit:
            report.warning(
                "solver.atol_resolution",
                f"'{v.name}' starts at {y / v.si_factor:g} {v.unit}, within "
                f"{ATOL_RESOLUTION_FACTOR:g} x atol ({atol:g} in SI units); its relative "
                f"accuracy will be poor. Lower atol (e.g. to {abs(y) * 1e-6:.1e}) "
                "or rescale the model.",
                v.key,
            )
    return report


ProgressCallback = Callable[[float], None]
CheckpointCallback = Callable[[Checkpoint], None]


class Simulation:
    def __init__(
        self,
        model: CompiledModel,
        configuration: SolverConfiguration,
        *,
        seed: int | None = None,
        simulation_id: UUID | None = None,
        interventions: Sequence[Intervention] = (),
    ) -> None:
        if configuration.kind is SolverKind.AGENT_BASED:
            raise ValueError(
                "agent-based runs need a cell-population model; use "
                "vitalis.simulation.factory.create_simulation"
            )
        self.model = model
        self.configuration = configuration
        self.seed = draw_seed() if seed is None else int(seed)
        self.id = simulation_id or new_id()
        self.interventions = tuple(interventions)
        self.lifecycle = Lifecycle()
        self.final_state: SimulationState | None = None
        self.last_checkpoint: Checkpoint | None = None

    @property
    def status(self) -> SimulationStatus:
        return self.lifecycle.status

    # ------------------------------------------------------------------------------
    def run(
        self,
        *,
        control: RunControl | None = None,
        progress: ProgressCallback | None = None,
        checkpoint_every: int | None = None,
        on_checkpoint: CheckpointCallback | None = None,
        resume: Checkpoint | None = None,
        start_state: SimulationState | None = None,
        cancel: RunControl | None = None,
    ) -> SimulationResult:
        """Execute the simulation.

        ``resume`` continues an interrupted run (its observations are kept, and the
        result equals an uninterrupted run bit for bit). ``start_state`` starts a *new*
        trajectory from an arbitrary state (e.g. branching from a snapshot).
        """
        control = control or cancel
        cfg, model = self.configuration, self.model
        tf = cfg.time_factor
        report = ValidationReport()
        wall_start = time.perf_counter()
        n_vars = len(model.variables)
        empty = (np.zeros(0), np.zeros((0, n_vars)))

        self.lifecycle.transition(S.VALIDATING)
        solver = get_solver(cfg.kind)
        report.extend(solver.validate_model(model))
        if cfg.kind is SolverKind.ODE:
            report.extend(tolerance_preflight(model, cfg.atol))
        iv_report, events = compile_interventions(model, self.interventions)
        report.extend(iv_report)
        if not report.is_valid:
            self.lifecycle.transition(S.FAILED, "validation failed")
            return self._result(*empty, report, solver, wall_start, [], None)

        self.lifecycle.transition(S.INITIALIZING)
        rng = np.random.Generator(np.random.PCG64(self.seed))
        laws = model.conservation_laws
        event_log: list[dict[str, Any]] = []
        if resume is not None:
            st = resume.state
            y = np.array([st.entity_states[v.key] for v in model.variables], dtype=float)
            t = st.simulation_time
            rng.bit_generator.state = st.random_state
            queue = EventQueue([ScheduledEvent.from_dict(e) for e in st.pending_events])
            times_done = list(resume.times)
            values_done = list(resume.values_si)
            expected_done = list(resume.expected_conserved)
            conserved_ref = np.array(resume.expected_conserved[-1], dtype=float)
            event_log = list(resume.event_log)
            self.lifecycle.history[-1] = (
                S.INITIALIZING,
                self.lifecycle.history[-1][1],
                f"resumed from t={t:g} s",
            )
        else:
            if start_state is not None:
                y = np.array(
                    [start_state.entity_states[v.key] for v in model.variables], dtype=float
                )
                t = start_state.simulation_time
                if start_state.random_state:
                    rng.bit_generator.state = start_state.random_state
            else:
                y, t = model.y0.copy(), 0.0
            queue = EventQueue([e for e in events if e.time >= t - 1e-12 * max(1.0, t)])
            conserved_ref = laws @ y if len(laws) else np.zeros(0)
            y, conserved_ref = self._apply_due(queue, y, t, conserved_ref, event_log)
            times_done, values_done, expected_done = [t / tf], [y.copy()], [conserved_ref.copy()]
        try:
            solver.initialize(model, cfg)
        except SolverError as exc:
            report.error("solver.initialization", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))
            return self._result(*empty, report, solver, wall_start, event_log, None)

        # Integration segments. The integrator restarts only at segment ends: every
        # SEGMENT_OBSERVATIONS observations of the grid anchored at the run's origin,
        # and at event times. Both depend only on the configuration and interventions,
        # never on checkpointing or interruptions, so resumed runs are bitwise identical.
        origin = float(resume.times[0]) if resume is not None else t / tf
        grid = cfg.observation_times(origin) * tf
        n_total = len(grid) - 1
        eps = 1e-12 * max(1.0, abs(t))
        k_done = int(np.searchsorted(grid, t + eps))  # observations already recorded
        last_ckpt_k = k_done - 1

        t_origin, t_final = float(grid[0]), float(grid[-1])
        reported = [-1.0]

        def report_progress(fraction: float) -> None:
            if progress is not None and n_total and fraction >= reported[0] + 0.005:
                reported[0] = fraction
                progress(fraction)

        def interrupt(t_now: float) -> None:
            if progress is not None and t_final > t_origin:
                # Within a segment: time-based estimate, capped below completion.
                report_progress(min(0.999, max(0.0, (t_now - t_origin) / (t_final - t_origin))))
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
            k = k_done  # index of the next observation to record
            while k <= n_total:
                seg_end_k = min(n_total, (k // SEGMENT_OBSERVATIONS + 1) * SEGMENT_OBSERVATIONS)
                seg_end = float(grid[seg_end_k])
                due = [e for e in queue.times_in(t, seg_end) if e > t + eps]
                stop = min(due) if due else seg_end
                targets = [float(g) for g in grid[k : seg_end_k + 1] if g <= stop + eps]
                if not targets or targets[-1] < stop - eps:
                    targets.append(stop)  # an event between observations
                rng_before = dict(rng.bit_generator.state)
                try:
                    states = solver.advance(
                        y, t, np.asarray(targets), rng, interrupt if (control or progress) else None
                    )
                except SolverInterrupted:
                    rng.bit_generator.state = rng_before  # back to the segment start
                    if self.status is S.PAUSED:
                        self.lifecycle.transition(S.RUNNING)
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
                for b, y_b in zip(targets, states, strict=True):
                    t, y = b, y_b.copy()
                    is_obs = k <= n_total and abs(b - float(grid[k])) <= eps * 10
                    if b == targets[-1]:
                        y, conserved_ref = self._apply_due(queue, y, t, conserved_ref, event_log)
                    if is_obs:
                        times_done.append(b / tf)
                        values_done.append(y.copy())
                        expected_done.append(conserved_ref.copy())
                        k += 1
                if progress is not None and n_total:
                    fraction = min(1.0, (k - 1) / n_total)
                    if fraction > reported[0]:
                        reported[0] = fraction
                        progress(fraction)
                if (
                    checkpoint_every
                    and on_checkpoint is not None
                    and k <= n_total
                    and (k - 1) - last_ckpt_k >= checkpoint_every
                ):
                    last_ckpt_k = k - 1
                    self.last_checkpoint = self._checkpoint(
                        y, t, rng, queue, times_done, values_done, expected_done, event_log
                    )
                    on_checkpoint(self.last_checkpoint)
                if control is not None and control.cancelled and k <= n_total:
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
        except SolverError as exc:
            report.error("solver.failed", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))

        times = np.asarray(times_done, dtype=float)
        values = np.asarray(values_done, dtype=float).reshape(len(times_done), n_vars)
        expected = np.asarray(expected_done, dtype=float).reshape(len(times_done), len(laws))
        self.last_checkpoint = self._checkpoint(
            y, t, rng, queue, times_done, values_done, expected_done, event_log
        )
        self.final_state = self.last_checkpoint.state
        if self.status is S.CANCELLED and on_checkpoint is not None:
            on_checkpoint(self.last_checkpoint)  # a cancelled run can be resumed later
        if self.status is S.RUNNING:
            report.extend(validate_final_state(model, values, expected))
            if report.is_valid:
                self.lifecycle.transition(S.COMPLETED)
            else:
                self.lifecycle.transition(S.FAILED, "final state validation failed")
        log.info("simulation %s finished with status %s", self.id, self.status)
        resumed_from = None if resume is None else resume.state.simulation_time
        return self._result(times, values, report, solver, wall_start, event_log, resumed_from)

    # ------------------------------------------------------------------------------
    def _apply_due(
        self,
        queue: EventQueue,
        y: np.ndarray,
        t: float,
        conserved_ref: np.ndarray,
        event_log: list[dict[str, Any]],
    ) -> tuple[np.ndarray, np.ndarray]:
        for event in queue.pop_due(t, 1e-12 * max(1.0, abs(t))):
            before = y
            y, entry = apply_event(y, event)
            if len(conserved_ref):
                conserved_ref = conserved_ref + self.model.conservation_laws @ (y - before)
            event_log.append(entry)
            if entry["clipped_to_zero"]:
                log.warning("event %s emptied '%s'", entry["description"], entry["variable"])
        return y, conserved_ref

    def _checkpoint(
        self,
        y: np.ndarray,
        t: float,
        rng: np.random.Generator,
        queue: EventQueue,
        times: list[float],
        values: list[np.ndarray],
        expected: list[np.ndarray],
        event_log: list[dict[str, Any]],
    ) -> Checkpoint:
        n_laws = len(self.model.conservation_laws)
        state = SimulationState(
            simulation_id=self.id,
            simulation_time=float(t),
            entity_states={v.key: float(y[i]) for i, v in enumerate(self.model.variables)},
            mechanism_states={m.setup.binding_ref: m.export_state() for m in self.model.mechanisms},
            pending_events=[e.to_dict() for e in queue.pending()],
            random_state=dict(rng.bit_generator.state),
            metadata={"seed": self.seed, "model_hash": self.model.model_hash},
        )
        return Checkpoint(
            state=state,
            times=np.asarray(times, dtype=float),
            values_si=np.asarray(values, dtype=float).reshape(
                len(times), len(self.model.variables)
            ),
            expected_conserved=np.asarray(expected, dtype=float).reshape(len(times), n_laws),
            event_log=list(event_log),
        )

    def _result(
        self,
        times: np.ndarray,
        values_si: np.ndarray,
        report: ValidationReport,
        solver: Any,
        wall_start: float,
        event_log: list[dict[str, Any]],
        resumed_from: float | None,
    ) -> SimulationResult:
        factors = np.array([v.si_factor for v in self.model.variables])
        values = values_si / factors if values_si.size else values_si
        metadata: dict[str, Any] = {
            "model_id": str(self.model.model_id),
            "model_version": self.model.model_version,
            "model_hash": self.model.model_hash,
            "representation": self.model.representation.value,
            "solver": self.configuration.model_dump(mode="json"),
            "solver_statistics": solver.statistics(),
            "wall_time_s": time.perf_counter() - wall_start,
            "lifecycle": [(s.value, ts.isoformat(), r) for s, ts, r in self.lifecycle.history],
            "events": event_log,
            "integration_segment_observations": SEGMENT_OBSERVATIONS,
        }
        if resumed_from is not None:
            metadata["resumed_from_s"] = resumed_from
        return SimulationResult(
            simulation_id=self.id,
            status=self.status,
            times=np.asarray(times, dtype=float),
            time_unit=self.configuration.time_unit,
            variables=self.model.variables,
            values=values,
            seed=self.seed,
            validation=report,
            metadata=metadata,
        )
