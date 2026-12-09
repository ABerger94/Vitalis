"""Common solver interface and configuration."""

from __future__ import annotations

from collections.abc import Callable
from enum import StrEnum
from typing import Any, Protocol

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    field_validator,
    model_serializer,
    model_validator,
)

from vitalis.domain.units import parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel


class SolverKind(StrEnum):
    ODE = "ode"
    STOCHASTIC_SSA = "stochastic_ssa"
    #: Individual cells: continuous within-cell dynamics plus division/death events.
    AGENT_BASED = "agent_based"
    #: Individual units changing named state by exact stochastic events.
    UNIT_EVENTS = "unit_events"


class SolverInterrupted(Exception):
    """Raised by an interrupt hook to abandon the current integration segment."""


#: Called with the solver's current time (SI); may raise :class:`SolverInterrupted`.
InterruptHook = Callable[[float], None]


class SolverError(RuntimeError):
    pass


#: Default integrator for agent-based runs (see ``SolverConfiguration.method``).
AGENT_DEFAULT_METHOD = "RK45"


class SolverConfiguration(BaseModel):
    """Immutable solver configuration, recorded verbatim with every run."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: SolverKind
    t_end: float = Field(gt=0)
    observation_interval: float = Field(gt=0)
    time_unit: str = "s"
    #: ODE integrator (scipy.integrate.solve_ivp method). Agent-based runs default to
    #: RK45: the state grows with the number of cells, and LSODA/BDF/Radau keep a dense
    #: Jacobian whose size grows with its square.
    method: str = "LSODA"
    rtol: float = Field(default=1e-8, gt=0)
    atol: float = Field(default=1e-12, gt=0)  # SI state units
    max_events: int = Field(default=50_000_000, gt=0)  # SSA / cell-event safety limit
    #: Largest number of living cells an agent-based run may reach (None: engine default).
    #: Omitted from the saved configuration when unset, so older hashes are unchanged.
    max_agents: int | None = Field(default=None, gt=0)
    #: Agent-based runs: keep per-cell snapshots every this many observations (the first
    #: and last are always kept). None keeps every observation. Omitted when unset.
    snapshot_every: int | None = Field(default=None, gt=0)
    #: Agent-based runs: operator splitting. Cells integrate independently, each with its
    #: own step size and events, against a medium held at its estimated mid-step value;
    #: the medium is updated from the cells' exact exchange every ``coupling_step``
    #: (``time_unit``; halved automatically where the medium would turn negative).
    #: Second-order accurate in the coupling step and much faster for large populations.
    #: None (the default) integrates cells and medium as one coupled system, which is
    #: exact up to the integrator tolerance. Omitted when unset.
    coupling_step: float | None = Field(default=None, gt=0)
    #: Unit-population runs: record every completed sojourn (unit, state, entry and exit
    #: times, next state) plus the sojourns still in progress at the end (censored).
    #: Omitted when unset.
    record_sojourns: bool | None = None

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        for name in ("max_agents", "snapshot_every", "coupling_step", "record_sojourns"):
            if getattr(self, name) is None:
                data.pop(name, None)
        return data

    @model_validator(mode="before")
    @classmethod
    def _default_method(cls, data: Any) -> Any:
        if (
            isinstance(data, dict)
            and "method" not in data
            and str(data.get("kind")) == SolverKind.AGENT_BASED.value
        ):
            data = {**data, "method": AGENT_DEFAULT_METHOD}
        return data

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
        if self.coupling_step is not None and self.kind is not SolverKind.AGENT_BASED:
            raise ValueError("coupling_step applies to agent-based (cell population) runs only")
        if self.record_sojourns is not None and self.kind is not SolverKind.UNIT_EVENTS:
            raise ValueError("record_sojourns applies to unit-population runs only")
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
    if kind is SolverKind.STOCHASTIC_SSA:
        return GillespieSolver()
    raise SolverError(f"solver '{kind.value}' runs cell or unit populations, not molecular models")
