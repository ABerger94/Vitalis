"""Simulation lifecycle state machine.

A simulation is never COMPLETED merely because its process terminated: completion
requires validation of the final state and output integrity.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime
from enum import StrEnum

from vitalis.domain.identifiers import utc_now


class SimulationStatus(StrEnum):
    CREATED = "created"
    VALIDATING = "validating"
    INITIALIZING = "initializing"
    RUNNING = "running"
    PAUSED = "paused"
    COMPLETED = "completed"
    FAILED = "failed"
    CANCELLED = "cancelled"


S = SimulationStatus

TERMINAL: frozenset[SimulationStatus] = frozenset({S.COMPLETED, S.FAILED, S.CANCELLED})

ALLOWED_TRANSITIONS: dict[SimulationStatus, frozenset[SimulationStatus]] = {
    S.CREATED: frozenset({S.VALIDATING, S.CANCELLED}),
    S.VALIDATING: frozenset({S.INITIALIZING, S.FAILED, S.CANCELLED}),
    S.INITIALIZING: frozenset({S.RUNNING, S.FAILED, S.CANCELLED}),
    S.RUNNING: frozenset({S.PAUSED, S.COMPLETED, S.FAILED, S.CANCELLED}),
    S.PAUSED: frozenset({S.RUNNING, S.FAILED, S.CANCELLED}),
    S.COMPLETED: frozenset(),
    S.FAILED: frozenset(),
    S.CANCELLED: frozenset(),
}


class InvalidTransitionError(RuntimeError):
    pass


@dataclass
class Lifecycle:
    status: SimulationStatus = S.CREATED
    history: list[tuple[SimulationStatus, datetime, str]] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not self.history:
            self.history.append((self.status, utc_now(), ""))

    def transition(self, new: SimulationStatus, reason: str = "") -> None:
        if new not in ALLOWED_TRANSITIONS[self.status]:
            raise InvalidTransitionError(f"cannot transition {self.status} -> {new}")
        self.status = new
        self.history.append((new, utc_now(), reason))

    @property
    def is_terminal(self) -> bool:
        return self.status in TERMINAL
