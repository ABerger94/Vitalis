"""Discrete events: a deterministic event queue and experimental interventions.

Events are applied at synchronization boundaries. Every event time becomes a boundary,
so continuous solvers never integrate across a discontinuity. Ordering is fully
deterministic: (time, priority, sequence).

Convention: an observation recorded at the same time as an event shows the
**post-event** state (state trajectories are right-continuous).

Interventions are the first event type: experimenter actions such as "add a 50 uM
bolus of S at t = 10 s". Discrete *biological* events (division, death) will use the
same queue from Phase 4.
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Any

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)

from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity, UnitError, parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import CompiledModel

_TIME_DIMS = (0, 0, 1, 0, 0, 0)


class InterventionOperation(StrEnum):
    SET = "set"
    ADD = "add"
    MULTIPLY = "multiply"


class Intervention(BaseModel):
    """An experimenter action on one state variable at a given simulation time."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    time: Quantity
    target: str = Field(min_length=1)  # entity name, entity id or "<entity>:<variable>"
    operation: InterventionOperation
    value: Quantity
    label: str | None = None
    #: End of a sustained intervention: the target returns to the value it had before
    #: ``time``. Supported for parameter targets of unit populations only. Omitted from
    #: saved documents when unset, so existing experiments keep their hashes.
    until: Quantity | None = None

    @model_serializer(mode="wrap")
    def _omit_until(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if self.until is None:
            data.pop("until", None)
        return data

    @model_validator(mode="after")
    def _check(self) -> Intervention:
        if self.time.parsed_unit.dimensions != _TIME_DIMS:
            raise ValueError(f"intervention time must be a time, got '{self.time.unit}'")
        if self.time.value < 0:
            raise ValueError("intervention time must be non-negative")
        if self.until is not None:
            if self.until.parsed_unit.dimensions != _TIME_DIMS:
                raise ValueError(f"'until' must be a time, got '{self.until.unit}'")
            if self.until.to_si() <= self.time.to_si():
                raise ValueError("'until' must be later than the intervention time")
        if (
            self.operation is InterventionOperation.MULTIPLY
            and not self.value.parsed_unit.is_dimensionless
        ):
            raise ValueError("a multiply intervention needs a dimensionless factor")
        return self

    def describe(self) -> str:
        if self.label:
            return self.label
        text = f"{self.operation.value} {self.target} {self.value} at t={self.time}"
        return text if self.until is None else f"{text} until t={self.until}"


@dataclass(order=True, frozen=True)
class ScheduledEvent:
    time: float  # SI seconds
    priority: int
    sequence: int
    kind: str = field(compare=False)
    payload: dict[str, Any] = field(compare=False, default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "time": self.time,
            "priority": self.priority,
            "sequence": self.sequence,
            "kind": self.kind,
            "payload": self.payload,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> ScheduledEvent:
        return cls(
            float(d["time"]), int(d["priority"]), int(d["sequence"]), d["kind"], d["payload"]
        )


class EventQueue:
    """Deterministic priority queue of scheduled events."""

    def __init__(self, events: list[ScheduledEvent] | None = None) -> None:
        self._heap: list[ScheduledEvent] = list(events or [])
        heapq.heapify(self._heap)

    def push(self, event: ScheduledEvent) -> None:
        heapq.heappush(self._heap, event)

    def peek_time(self) -> float | None:
        return self._heap[0].time if self._heap else None

    def pop_due(self, t: float, tol: float) -> list[ScheduledEvent]:
        due = []
        while self._heap and self._heap[0].time <= t + tol:
            due.append(heapq.heappop(self._heap))
        return due

    def times_in(self, t0: float, t1: float) -> list[float]:
        return sorted({e.time for e in self._heap if t0 < e.time <= t1})

    def pending(self) -> list[ScheduledEvent]:
        return sorted(self._heap)

    def __len__(self) -> int:
        return len(self._heap)


def compile_interventions(
    model: CompiledModel, interventions: tuple[Intervention, ...] | list[Intervention]
) -> tuple[ValidationReport, list[ScheduledEvent]]:
    """Resolve targets, check units and convert to SI scheduled events."""
    report = ValidationReport()
    events: list[ScheduledEvent] = []
    for seq, iv in enumerate(interventions):
        ref = iv.describe()
        if iv.until is not None:
            report.error(
                "intervention.until_unsupported",
                "sustained interventions ('until') apply to unit-population parameters only",
                ref,
            )
            continue
        try:
            index = model.index(iv.target)
        except KeyError:
            report.error("intervention.unknown_target", f"no state variable '{iv.target}'", ref)
            continue
        var = model.variables[index]
        if iv.operation is InterventionOperation.MULTIPLY:
            value_si = iv.value.value
        else:
            try:
                value_si = (
                    iv.value.value
                    * iv.value.parsed_unit.conversion_factor_to(parse_unit(var.unit))
                    * var.si_factor
                )
            except UnitError as exc:
                report.error("units.incompatible", f"intervention on '{var.name}': {exc}", ref)
                continue
            if iv.operation is InterventionOperation.SET and value_si < 0:
                report.error("intervention.negative", "cannot set a negative amount", ref)
        if model.representation is Representation.COUNT:
            if iv.operation is InterventionOperation.MULTIPLY:
                report.error(
                    "intervention.unsupported",
                    "multiply is not defined for discrete counts (it would need stochastic "
                    "thinning); use set or add",
                    ref,
                )
                continue
            if not float(value_si).is_integer():
                report.error(
                    "intervention.non_integer_count", "count changes must be integers", ref
                )
                continue
        events.append(
            ScheduledEvent(
                time=iv.time.to_si(),
                priority=0,
                sequence=seq,
                kind="intervention",
                payload={
                    "index": index,
                    "variable": var.name,
                    "operation": iv.operation.value,
                    "value_si": value_si,
                    "description": iv.describe(),
                },
            )
        )
    return report, events


def apply_event(y: np.ndarray, event: ScheduledEvent) -> tuple[np.ndarray, dict[str, Any]]:
    """Apply an event; returns the new state and a log entry (never changes silently)."""
    if event.kind != "intervention":
        raise ValueError(f"unsupported event kind '{event.kind}'")
    p = event.payload
    y = y.copy()
    i, v = int(p["index"]), float(p["value_si"])
    before = float(y[i])
    if p["operation"] == "set":
        y[i] = v
    elif p["operation"] == "add":
        y[i] = before + v
    else:
        y[i] = before * v
    clipped = bool(y[i] < 0)
    if clipped:
        y[i] = 0.0  # removing more than is present empties the pool; recorded below
    entry = {
        "time_s": event.time,
        "kind": event.kind,
        "description": p["description"],
        "variable": p["variable"],
        "before_si": before,
        "after_si": float(y[i]),
        "clipped_to_zero": clipped,
    }
    return y, entry
