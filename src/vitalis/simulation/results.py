"""Simulation results: observations in display units plus full execution metadata."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

import numpy as np

from vitalis.domain.validation import ValidationReport
from vitalis.simulation.compiler import StateVariable
from vitalis.simulation.lifecycle import SimulationStatus


@dataclass
class AgentData:
    """Per-individual data of an agent-based run.

    ``snapshots`` holds one row per living cell per observation (``time``, ``cell_id``
    and every cell variable in its display unit). ``lineage`` holds one row per cell
    that ever existed: ``cell_id``, ``parent_id`` (-1 for founders), ``generation``,
    ``birth_time``, ``end_time`` (NaN while alive), ``fate`` and ``cause``.
    """

    snapshots: dict[str, np.ndarray]
    lineage: dict[str, np.ndarray]
    #: Every time a snapshot was taken, including times with no living cells (which
    #: contribute no rows). None for results saved before this field existed.
    snapshot_times: np.ndarray | None = None

    def update_hash(self, h: Any) -> None:
        for table in (self.snapshots, self.lineage):
            for name in sorted(table):
                col = table[name]
                h.update(name.encode())
                if col.dtype.kind in "fi":
                    dtype = "<f8" if col.dtype.kind == "f" else "<i8"
                    h.update(np.ascontiguousarray(col, dtype=dtype).tobytes())
                else:
                    h.update("\x1f".join(str(x) for x in col).encode())
        if self.snapshot_times is not None:
            h.update(b"snapshot_times")
            h.update(np.ascontiguousarray(self.snapshot_times, dtype="<f8").tobytes())

    def nearest_snapshot_time(self, time: float) -> float | None:
        times = (
            self.snapshot_times
            if self.snapshot_times is not None
            else np.unique(self.snapshots["time"])
        )
        if times.size == 0:
            return None
        return float(times[np.argmin(np.abs(times - time))])

    def cells_at(self, time: float) -> dict[str, np.ndarray]:
        """Snapshot rows at the snapshot closest to ``time`` (no rows if no cell was
        alive then)."""
        nearest = self.nearest_snapshot_time(time)
        mask = (
            self.snapshots["time"] == nearest
            if nearest is not None
            else np.zeros(self.snapshots["time"].size, dtype=bool)
        )
        return {k: v[mask] for k, v in self.snapshots.items()}


@dataclass
class SimulationResult:
    simulation_id: UUID
    status: SimulationStatus
    times: np.ndarray  # in ``time_unit``
    time_unit: str
    variables: tuple[StateVariable, ...]
    values: np.ndarray  # (n_observations, n_variables), each column in its display unit
    seed: int
    validation: ValidationReport = field(default_factory=ValidationReport)
    metadata: dict[str, Any] = field(default_factory=dict)
    #: Individual-level data (cell-population runs only).
    agents: AgentData | None = None

    def column_index(self, ref: str | UUID) -> int:
        ref = str(ref)
        for i, v in enumerate(self.variables):
            if ref in (v.key, str(v.entity_id), v.name):
                return i
        raise KeyError(f"no variable matches '{ref}'")

    def series(self, ref: str | UUID) -> np.ndarray:
        return self.values[:, self.column_index(ref)]

    def final(self, ref: str | UUID) -> float:
        return float(self.series(ref)[-1])

    def unit_of(self, ref: str | UUID) -> str:
        return self.variables[self.column_index(ref)].unit

    def data_hash(self) -> str:
        """Hash of the exact observation data (bitwise), used for reproduction checks."""
        h = hashlib.sha256()
        h.update(np.ascontiguousarray(self.times, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.values, dtype="<f8").tobytes())
        for v in self.variables:
            h.update(f"{v.key}|{v.unit}\n".encode())
        if self.agents is not None:  # absent for molecular runs: their hashes are unchanged
            self.agents.update_hash(h)
        return h.hexdigest()

    def summary(self) -> list[dict[str, Any]]:
        return [
            {
                "variable": v.name,
                "unit": v.unit,
                "initial": float(self.values[0, i]),
                "final": float(self.values[-1, i]),
                "min": float(self.values[:, i].min()),
                "max": float(self.values[:, i].max()),
            }
            for i, v in enumerate(self.variables)
        ]
