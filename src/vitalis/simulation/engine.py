"""Simulation coordinator: lifecycle, observation loop and final-state validation."""

from __future__ import annotations

import logging
import threading
import time
from collections.abc import Callable
from uuid import UUID

import numpy as np

from vitalis.domain.identifiers import new_id
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel
from vitalis.simulation.lifecycle import Lifecycle, SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverError, get_solver
from vitalis.simulation.state import SimulationState

log = logging.getLogger(__name__)
S = SimulationStatus


class CancellationToken:
    def __init__(self) -> None:
        self._event = threading.Event()

    def cancel(self) -> None:
        self._event.set()

    @property
    def cancelled(self) -> bool:
        return self._event.is_set()


def draw_seed() -> int:
    """A fresh seed that is recorded, so even 'unseeded' runs are reproducible."""
    return int(np.random.SeedSequence().generate_state(1, dtype=np.uint64)[0] >> np.uint64(1))


def validate_final_state(
    model: CompiledModel, y0: np.ndarray, values_si: np.ndarray
) -> ValidationReport:
    report = ValidationReport()
    if not np.all(np.isfinite(values_si)):
        report.error("result.non_finite", "simulation produced non-finite values")
        return report
    scale = float(np.max(np.abs(values_si))) if values_si.size else 0.0
    neg_tol = 1e-9 * max(scale, 1e-300) + 1e-15
    for i, v in enumerate(model.variables):
        lowest = float(values_si[:, i].min())
        if lowest < -neg_tol:
            report.error(
                "result.negative_state",
                f"'{v.name}' became negative ({lowest / v.si_factor:g} {v.unit})",
                v.key,
            )
    for w in model.conservation_laws:
        conserved = values_si @ w
        ref = float(np.abs(w) @ np.max(np.abs(values_si), axis=0))
        drift = float(np.max(np.abs(conserved - w @ y0)))
        if drift > 1e-6 * ref + 1e-15:
            report.error(
                "result.conservation_violated",
                f"conservation law drifted by {drift:g} (relative {drift / max(ref, 1e-300):.2e})",
            )
    return report


class Simulation:
    def __init__(
        self,
        model: CompiledModel,
        configuration: SolverConfiguration,
        *,
        seed: int | None = None,
        simulation_id: UUID | None = None,
    ) -> None:
        self.model = model
        self.configuration = configuration
        self.seed = draw_seed() if seed is None else int(seed)
        self.id = simulation_id or new_id()
        self.lifecycle = Lifecycle()
        self.final_state: SimulationState | None = None

    @property
    def status(self) -> SimulationStatus:
        return self.lifecycle.status

    def run(
        self,
        *,
        cancel: CancellationToken | None = None,
        progress: Callable[[float], None] | None = None,
        start_state: SimulationState | None = None,
    ) -> SimulationResult:
        cfg, model = self.configuration, self.model
        tf = cfg.time_factor
        report = ValidationReport()
        wall_start = time.perf_counter()

        self.lifecycle.transition(S.VALIDATING)
        solver = get_solver(cfg.kind)
        report.extend(solver.validate_model(model))
        if not report.is_valid:
            self.lifecycle.transition(S.FAILED, "model incompatible with solver")
            return self._result(
                np.zeros(0), np.zeros((0, len(model.variables))), report, solver, wall_start
            )

        self.lifecycle.transition(S.INITIALIZING)
        rng = np.random.Generator(np.random.PCG64(self.seed))
        if start_state is not None:
            y = np.array([start_state.entity_states[v.key] for v in model.variables], dtype=float)
            t_start_si = start_state.simulation_time
            if start_state.random_state:
                rng.bit_generator.state = start_state.random_state
        else:
            y, t_start_si = model.y0.copy(), 0.0
        y_initial = y.copy()
        try:
            solver.initialize(model, cfg)
        except SolverError as exc:
            report.error("solver.initialization", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))
            return self._result(
                np.zeros(0), np.zeros((0, len(model.variables))), report, solver, wall_start
            )

        obs_times = cfg.observation_times(t_start_si / tf)
        values = np.empty((len(obs_times), len(model.variables)))
        values[0] = y
        self.lifecycle.transition(S.RUNNING)
        done = 1
        try:
            for k in range(1, len(obs_times)):
                if cancel is not None and cancel.cancelled:
                    self.lifecycle.transition(S.CANCELLED, "cancelled by user")
                    break
                y = solver.step(y, obs_times[k - 1] * tf, obs_times[k] * tf, rng)
                values[k] = y
                done = k + 1
                if progress is not None:
                    progress(k / (len(obs_times) - 1))
        except SolverError as exc:
            report.error("solver.failed", str(exc))
            self.lifecycle.transition(S.FAILED, str(exc))
        values, obs_times = values[:done], obs_times[:done]

        self.final_state = SimulationState(
            simulation_id=self.id,
            simulation_time=float(obs_times[-1] * tf),
            entity_states={v.key: float(y[i]) for i, v in enumerate(model.variables)},
            mechanism_states={m.setup.binding_ref: m.export_state() for m in model.mechanisms},
            random_state=dict(rng.bit_generator.state),
            metadata={"seed": self.seed, "model_hash": model.model_hash},
        )
        if self.status is S.RUNNING:
            report.extend(validate_final_state(model, y_initial, values))
            if report.is_valid:
                self.lifecycle.transition(S.COMPLETED)
            else:
                self.lifecycle.transition(S.FAILED, "final state validation failed")
        log.info("simulation %s finished with status %s", self.id, self.status)
        return self._result(obs_times, values, report, solver, wall_start)

    def _result(self, times, values_si, report, solver, wall_start) -> SimulationResult:  # type: ignore[no-untyped-def]
        factors = np.array([v.si_factor for v in self.model.variables])
        values = values_si / factors if values_si.size else values_si
        return SimulationResult(
            simulation_id=self.id,
            status=self.status,
            times=np.asarray(times, dtype=float),
            time_unit=self.configuration.time_unit,
            variables=self.model.variables,
            values=values,
            seed=self.seed,
            validation=report,
            metadata={
                "model_id": str(self.model.model_id),
                "model_version": self.model.model_version,
                "model_hash": self.model.model_hash,
                "representation": self.model.representation.value,
                "solver": self.configuration.model_dump(mode="json"),
                "solver_statistics": solver.statistics(),
                "wall_time_s": time.perf_counter() - wall_start,
                "lifecycle": [(s.value, ts.isoformat(), r) for s, ts, r in self.lifecycle.history],
            },
        )
