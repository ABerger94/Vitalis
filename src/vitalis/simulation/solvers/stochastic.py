"""Exact stochastic simulation (Gillespie 1977, direct method).

Observation boundaries are handled using the memoryless property of the exponential
waiting time: a proposed event beyond the boundary is discarded and re-sampled in the
next interval, which leaves the process distribution unchanged.
"""

from __future__ import annotations

import numpy as np

from vitalis.domain.representation import Representation
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel
from vitalis.simulation.solvers.base import (
    InterruptHook,
    SolverConfiguration,
    SolverError,
    SolverKind,
)


class GillespieSolver:
    kind = SolverKind.STOCHASTIC_SSA

    def __init__(self) -> None:
        self._model: CompiledModel | None = None
        self._config: SolverConfiguration | None = None
        self._events = 0

    def validate_model(self, model: CompiledModel) -> ValidationReport:
        report = ValidationReport()
        if model.representation is not Representation.COUNT:
            report.error(
                "solver.representation", "stochastic SSA requires the discrete count representation"
            )
        return report

    def initialize(self, model: CompiledModel, configuration: SolverConfiguration) -> None:
        self._model, self._config = model, configuration
        self._columns = [model.stoichiometry[:, j] for j in range(model.stoichiometry.shape[1])]

    def step(self, y: np.ndarray, t: float, t_next: float, rng: np.random.Generator) -> np.ndarray:
        assert self._model is not None and self._config is not None
        y = y.copy()
        while True:
            a = self._model.propensities(y)
            a0 = float(a.sum())
            if a0 <= 0.0:
                return y
            tau = rng.exponential(1.0 / a0)
            if t + tau > t_next:
                return y
            t += tau
            j = int(np.searchsorted(np.cumsum(a), rng.random() * a0, side="right"))
            y += self._columns[min(j, len(a) - 1)]
            self._events += 1
            if self._events > self._config.max_events:
                raise SolverError(f"exceeded max_events={self._config.max_events}")

    def advance(
        self,
        y: np.ndarray,
        t: float,
        times: np.ndarray,
        rng: np.random.Generator,
        interrupt: InterruptHook | None = None,
    ) -> np.ndarray:
        # Exact at every boundary (memoryless waiting times), so stepping observation
        # by observation is the same process as one uninterrupted trajectory.
        out = np.empty((len(times), y.size), dtype=float)
        for i, t_next in enumerate(times):
            if interrupt is not None:
                interrupt(t)
            y = self.step(y, t, float(t_next), rng)
            t = float(t_next)
            out[i] = y
        return out

    def statistics(self) -> dict[str, int | float]:
        return {"events": self._events}
