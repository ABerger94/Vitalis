"""Parquet storage for simulation observations, with integrity verification."""

from __future__ import annotations

import io
import json
from pathlib import Path
from typing import Any
from uuid import UUID

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from vitalis.data.atomic import atomic_write_bytes
from vitalis.domain.validation import ValidationIssue, ValidationReport
from vitalis.simulation.compiler import StateVariable
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.results import SimulationResult

_META_KEY = b"vitalis.result"


class ResultIntegrityError(RuntimeError):
    pass


def result_to_table(result: SimulationResult) -> pa.Table:
    columns: dict[str, Any] = {"time": pa.array(result.times, type=pa.float64())}
    for i, v in enumerate(result.variables):
        columns[v.key] = pa.array(result.values[:, i], type=pa.float64())
    meta = {
        "format_version": 1,
        "simulation_id": str(result.simulation_id),
        "status": result.status.value,
        "time_unit": result.time_unit,
        "seed": str(result.seed),
        "variables": [
            {
                "key": v.key,
                "entity_id": str(v.entity_id),
                "variable": v.variable,
                "name": v.name,
                "unit": v.unit,
                "si_factor": v.si_factor,
            }
            for v in result.variables
        ],
        "validation": [i.model_dump(mode="json") for i in result.validation.issues],
        "metadata": result.metadata,
        "data_hash": result.data_hash(),
    }
    table = pa.table(columns)
    return table.replace_schema_metadata({_META_KEY: json.dumps(meta, default=str).encode()})


def write_result(path: Path, result: SimulationResult) -> str:
    buffer = io.BytesIO()
    pq.write_table(result_to_table(result), buffer, compression="zstd")
    atomic_write_bytes(path, buffer.getvalue())
    return result.data_hash()


def read_result(path: Path) -> SimulationResult:
    table = pq.read_table(path)
    raw = (table.schema.metadata or {}).get(_META_KEY)
    if raw is None:
        raise ResultIntegrityError(f"{path} is not a VITALIS result file")
    meta = json.loads(raw)
    variables = tuple(
        StateVariable(
            key=v["key"],
            entity_id=UUID(v["entity_id"]),
            variable=v["variable"],
            name=v["name"],
            unit=v["unit"],
            si_factor=float(v["si_factor"]),
        )
        for v in meta["variables"]
    )
    times = table.column("time").to_numpy()
    values = (
        np.column_stack([table.column(v.key).to_numpy() for v in variables])
        if variables
        else np.zeros((len(times), 0))
    )
    result = SimulationResult(
        simulation_id=UUID(meta["simulation_id"]),
        status=SimulationStatus(meta["status"]),
        times=times,
        time_unit=meta["time_unit"],
        variables=variables,
        values=values,
        seed=int(meta["seed"]),
        validation=ValidationReport(
            issues=[ValidationIssue.model_validate(i) for i in meta["validation"]]
        ),
        metadata=meta["metadata"],
    )
    if result.data_hash() != meta["data_hash"]:
        raise ResultIntegrityError(f"{path}: observation data does not match its recorded hash")
    return result
