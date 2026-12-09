"""Parquet storage for simulation observations, with integrity verification.

Cell-population runs also keep per-cell data in two companion files next to the result,
``<name>.cells.parquet`` (snapshots) and ``<name>.lineage.parquet``. The result's data
hash covers them, so a missing or altered companion file is detected on reading.
"""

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
from vitalis.simulation.results import AgentData, SimulationResult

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
    if result.agents is not None:
        agents: dict[str, Any] = {"snapshots": "cells", "lineage": "lineage"}
        if result.agents.snapshot_times is not None:
            agents["snapshot_times"] = [float(t) for t in result.agents.snapshot_times]
        meta["agents"] = agents
    table = pa.table(columns)
    return table.replace_schema_metadata({_META_KEY: json.dumps(meta, default=str).encode()})


def companion_path(path: Path, kind: str) -> Path:
    """Path of a per-cell companion file (``kind`` is ``cells`` or ``lineage``)."""
    return path.with_name(f"{path.stem}.{kind}{path.suffix}")


def _write_table(path: Path, table: pa.Table) -> None:
    buffer = io.BytesIO()
    pq.write_table(table, buffer, compression="zstd")
    atomic_write_bytes(path, buffer.getvalue())


def _columns_table(columns: dict[str, np.ndarray]) -> pa.Table:
    arrays = {}
    for name, col in columns.items():
        if col.dtype.kind == "f":
            arrays[name] = pa.array(col, type=pa.float64())
        elif col.dtype.kind == "i":
            arrays[name] = pa.array(col, type=pa.int64())
        else:
            arrays[name] = pa.array([str(x) for x in col], type=pa.string())
    return pa.table(arrays)


def _table_columns(table: pa.Table) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    for name in table.column_names:
        col = table.column(name)
        if pa.types.is_string(col.type):
            out[name] = np.array(col.to_pylist(), dtype=object)
        else:
            out[name] = col.to_numpy()
    return out


def write_result(path: Path, result: SimulationResult) -> str:
    if result.agents is not None:  # companions first: the main file marks completion
        _write_table(companion_path(path, "cells"), _columns_table(result.agents.snapshots))
        _write_table(companion_path(path, "lineage"), _columns_table(result.agents.lineage))
    _write_table(path, result_to_table(result))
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
    if "agents" in meta:
        try:
            result.agents = AgentData(
                snapshots=_table_columns(pq.read_table(companion_path(path, "cells"))),
                lineage=_table_columns(pq.read_table(companion_path(path, "lineage"))),
                snapshot_times=(
                    np.array(meta["agents"]["snapshot_times"], dtype=float)
                    if "snapshot_times" in meta["agents"]
                    else None
                ),
            )
        except (OSError, pa.ArrowInvalid) as exc:
            raise ResultIntegrityError(
                f"{path}: per-cell data is missing or unreadable: {exc}"
            ) from exc
    if result.data_hash() != meta["data_hash"]:
        raise ResultIntegrityError(f"{path}: observation data does not match its recorded hash")
    return result
