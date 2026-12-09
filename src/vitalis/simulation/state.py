"""Simulation state snapshots (the basis for checkpoints, replay and branching)."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any
from uuid import UUID


@dataclass
class SimulationState:
    simulation_id: UUID
    simulation_time: float  # SI seconds
    entity_states: dict[str, float]  # state variable key -> SI value
    mechanism_states: dict[str, dict[str, Any]] = field(default_factory=dict)
    environment_state: dict[str, Any] = field(default_factory=dict)
    pending_events: list[dict[str, Any]] = field(default_factory=list)
    random_state: dict[str, Any] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "simulation_id": str(self.simulation_id),
            "simulation_time": self.simulation_time,
            "entity_states": dict(self.entity_states),
            "mechanism_states": self.mechanism_states,
            "environment_state": self.environment_state,
            "pending_events": self.pending_events,
            "random_state": _jsonable(self.random_state),
            "metadata": self.metadata,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SimulationState:
        return cls(
            simulation_id=UUID(data["simulation_id"]),
            simulation_time=float(data["simulation_time"]),
            entity_states={k: float(v) for k, v in data["entity_states"].items()},
            mechanism_states=data.get("mechanism_states", {}),
            environment_state=data.get("environment_state", {}),
            pending_events=data.get("pending_events", []),
            random_state=_from_jsonable(data.get("random_state", {})),
            metadata=data.get("metadata", {}),
        )


def _jsonable(obj: Any) -> Any:
    # PCG64 state contains Python ints larger than 2**64; JSON handles them, but we
    # encode as strings so that every JSON consumer round-trips them exactly.
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, int) and not isinstance(obj, bool):
        return {"__int__": str(obj)}
    return obj


def _from_jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        if set(obj) == {"__int__"}:
            return int(obj["__int__"])
        return {k: _from_jsonable(v) for k, v in obj.items()}
    return obj
