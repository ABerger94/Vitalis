"""Common solver interface and configuration."""

from __future__ import annotations

from collections.abc import Callable
from enum import StrEnum
from typing import Protocol

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from vitalis.domain.units import parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel


class SolverKind(StrEnum):
    ODE = "ode"
    STOCHASTIC_SSA = "stochastic_ssa"


class SolverInterrupted(Exception):
    """Raised by an interrupt hook to abandon the current integration segment."""


#: Called with the solver's current time (SI); may raise :class:`SolverInterrupted`.
InterruptHook = Callable[[float], None]


class SolverError(RuntimeError):
    pass


class SolverConfiguration(BaseModel):
    """Immutable solver configuration, recorded verbatim with every run."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: SolverKind
    t_end: float = Field(gt=0)
    observation_interval: float = Field(gt=0)
    time_unit: str = "s"
    method: str = "LSODA"  # ODE integrator (scipy.integrate.solve_ivp method)
    rtol: float = Field(default=1e-8, gt=0)
    atol: float = Field(default=1e-12, gt=0)  # SI state units
    max_events: int = Field(default=50_000_000, gt=0)  # SSA safety limit

    @field_validator("time_unit")
    @classmethod
    def _time_unit(cls, v: str) -> str:
        if parse_unit(v).dimensions != (0, 0, 1, 0, 0, 0):
            raise ValueError(f"'{v}' is not a unit of time")
        return v

    @model_validator(mode="after")
    def _interval(self) -> SolverConfiguration:
        if self.observation_interval > self.t_end:
            raise ValueError("observation_interval must not exceed t_end")
        if self.t_end / self.observation_interval > 1_000_000:
            raise ValueError("more than one million observations requested")
        return self

    @property
    def time_factor(self) -> float:
        return parse_unit(self.time_unit).factor

    def observation_times(self, t_start: float = 0.0) -> np.ndarray:
        """Observation times in ``time_unit``; always includes ``t_end`` exactly."""
        n = int(np.floor((self.t_end - t_start) / self.observation_interval + 1e-9))
        times = t_start + np.arange(n + 1) * self.observation_interval
        if self.t_end - times[-1] > 1e-9 * self.t_end:
            times = np.append(times, self.t_end)
        return times


class SimulationSolver(Protocol):
    kind: SolverKind

    def validate_model(self, model: CompiledModel) -> ValidationReport: ...

    def initialize(self, model: CompiledModel, configuration: SolverConfiguration) -> None: ...

    def step(self, y: np.ndarray, t: float, t_next: float, rng: np.random.Generator) -> np.ndarray:
        """Advance the SI state ``y`` from ``t`` to ``t_next`` (SI seconds)."""
        ...

    def advance(
        self,
        y: np.ndarray,
        t: float,
        times: np.ndarray,
        rng: np.random.Generator,
        interrupt: InterruptHook | None = None,
    ) -> np.ndarray:
        """Integrate one segment from ``t`` without restarting; return the states at
        ``times`` (increasing, last = segment end) as an array ``(len(times), n)``.

        ``interrupt(t)`` is called regularly and may raise :class:`SolverInterrupted`.
        """
        ...

    def statistics(self) -> dict[str, int | float]: ...


def get_solver(kind: SolverKind) -> SimulationSolver:
    from vitalis.simulation.solvers.ode import ODESolver
    from vitalis.simulation.solvers.stochastic import GillespieSolver

    if kind is SolverKind.ODE:
        return ODESolver()
    return GillespieSolver()
