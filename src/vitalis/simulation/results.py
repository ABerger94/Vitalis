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
