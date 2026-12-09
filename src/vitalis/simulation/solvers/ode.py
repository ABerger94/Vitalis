"""Deterministic ODE solver adapter (SciPy ``solve_ivp``)."""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from vitalis.domain.representation import Representation
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel
from vitalis.simulation.solvers.base import (
    InterruptHook,
    SolverConfiguration,
    SolverError,
    SolverKind,
)

SUPPORTED_METHODS = frozenset({"LSODA", "BDF", "Radau", "RK45", "DOP853"})


class ODESolver:
    kind = SolverKind.ODE

    def __init__(self) -> None:
        self._model: CompiledModel | None = None
        self._config: SolverConfiguration | None = None
        self._stats = {"rhs_evaluations": 0, "integrator_restarts": 0}

    def validate_model(self, model: CompiledModel) -> ValidationReport:
        report = ValidationReport()
        if model.representation is not Representation.CONCENTRATION:
            report.error(
                "solver.representation",
                "ODE solver requires the continuous concentration representation",
            )
        return report

    def initialize(self, model: CompiledModel, configuration: SolverConfiguration) -> None:
        if configuration.method not in SUPPORTED_METHODS:
            raise SolverError(f"unsupported ODE method '{configuration.method}'")
        self._model, self._config = model, configuration

    def step(self, y: np.ndarray, t: float, t_next: float, rng: np.random.Generator) -> np.ndarray:
        assert self._model is not None and self._config is not None
        if y.size == 0 or t_next <= t:
            return y.copy()
        sol = solve_ivp(
            self._model.rhs,
            (t, t_next),
            y,
            method=self._config.method,
            rtol=self._config.rtol,
            atol=self._config.atol,
        )
        self._stats["rhs_evaluations"] += int(sol.nfev)
        self._stats["integrator_restarts"] += 1
        if not sol.success:
            raise SolverError(f"ODE integration failed at t={t}: {sol.message}")
        return np.asarray(sol.y[:, -1], dtype=float)

    def advance(
        self,
        y: np.ndarray,
        t: float,
        times: np.ndarray,
        rng: np.random.Generator,
        interrupt: InterruptHook | None = None,
    ) -> np.ndarray:
        """One integration over the whole segment; observations come from ``t_eval``.

        Restarting the integrator at every observation degrades the accuracy of
        multistep methods (LSODA/BDF restart at first order), so observations inside a
        segment are read from the solver's dense output instead.
        """
        assert self._model is not None and self._config is not None
        times = np.asarray(times, dtype=float)
        if y.size == 0 or times[-1] <= t:
            return np.tile(y, (len(times), 1))
        model_rhs = self._model.rhs

        def rhs(t_: float, y_: np.ndarray) -> np.ndarray:
            if interrupt is not None:
                interrupt(t_)
            return model_rhs(t_, y_)

        sol = solve_ivp(
            rhs,
            (t, float(times[-1])),
            y,
            method=self._config.method,
            t_eval=times,
            rtol=self._config.rtol,
            atol=self._config.atol,
        )
        self._stats["rhs_evaluations"] += int(sol.nfev)
        self._stats["integrator_restarts"] += 1
        if not sol.success:
            raise SolverError(f"ODE integration failed after t={t}: {sol.message}")
        return np.asarray(sol.y.T, dtype=float)

    def statistics(self) -> dict[str, int | float]:
        return dict(self._stats)
