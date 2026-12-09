"""Checkpoints: everything needed to continue an interrupted run bit-for-bit.

A checkpoint holds the simulation state (values, time, RNG state, pending events) and
the observations recorded so far. Arrays are stored as base64-encoded little-endian
float64 bytes, so a resumed run produces exactly the same data as an uninterrupted one.
"""

from __future__ import annotations

import base64
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from vitalis.data.atomic import atomic_write_text
from vitalis.simulation.state import SimulationState

CHECKPOINT_FORMAT_VERSION = 1


def encode_array(a: np.ndarray) -> dict[str, Any]:
    a = np.ascontiguousarray(a, dtype="<f8")
    return {"shape": list(a.shape), "data": base64.b64encode(a.tobytes()).decode("ascii")}


def decode_array(d: dict[str, Any]) -> np.ndarray:
    raw = base64.b64decode(d["data"])
    return np.frombuffer(raw, dtype="<f8").reshape(d["shape"]).astype(float)


@dataclass
class Checkpoint:
    state: SimulationState
    times: np.ndarray  # observation times recorded so far (configuration time unit)
    values_si: np.ndarray  # observations recorded so far (SI)
    expected_conserved: np.ndarray  # (n_obs, n_laws) conserved totals including event jumps
    event_log: list[dict[str, Any]] = field(default_factory=list)
    context: dict[str, Any] = field(default_factory=dict)  # caller identifiers (run, condition)
    #: Engine-specific state (e.g. the individuals of an agent-based run).
    extra: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "format_version": CHECKPOINT_FORMAT_VERSION,
            "state": self.state.to_dict(),
            "times": encode_array(self.times),
            "values_si": encode_array(self.values_si),
            "expected_conserved": encode_array(self.expected_conserved),
            "event_log": self.event_log,
            "context": self.context,
            **({"extra": self.extra} if self.extra else {}),
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> Checkpoint:
        if d.get("format_version") != CHECKPOINT_FORMAT_VERSION:
            raise ValueError(f"unsupported checkpoint format {d.get('format_version')}")
        return cls(
            state=SimulationState.from_dict(d["state"]),
            times=decode_array(d["times"]),
            values_si=decode_array(d["values_si"]),
            expected_conserved=decode_array(d["expected_conserved"]),
            event_log=list(d.get("event_log", [])),
            context=dict(d.get("context", {})),
            extra=dict(d.get("extra", {})),
        )

    def save(self, path: Path) -> None:
        atomic_write_text(path, json.dumps(self.to_dict()))

    @classmethod
    def load(cls, path: Path) -> Checkpoint:
        return cls.from_dict(json.loads(path.read_text()))
