"""Dataset registry (milestone A7).

A :class:`DatasetRecord` is a registry entry for an external dataset (a GEO series,
a proteomics table, a trial result, a researcher-supplied file). It keeps a stable id,
the source provenance, the data layer (raw/normalized/derived), the normalization method
and transformation history, a missing-data policy, and quality-control results. The
registry assigns deterministic ids and never silently overwrites a conflicting record:
conflicting versions are kept side by side (spec: conflicting evidence is preserved).
"""

from __future__ import annotations

from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.identifiers import stable_id
from vitalis.evidence.provenance import DataLayer, SourceProvenance, Transformation


def dataset_id(database: str, accession: str, layer: DataLayer) -> UUID:
    """A deterministic id for a dataset record, so re-ingesting the same artifact at the
    same layer resolves to the same id."""
    return stable_id(f"dataset:{database}:{accession}:{layer.value}")


class DatasetRecord(BaseModel):
    """A registered external dataset, with full provenance."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID
    title: str = Field(min_length=1)
    source: SourceProvenance
    layer: DataLayer
    #: Free-form but required description of what one row/sample is and the units.
    units: str | None = None
    platform: str | None = None
    sample_count: int | None = Field(default=None, ge=0)
    normalization_method: str | None = None  # required (by QC) when layer != RAW
    transformations: tuple[Transformation, ...] = ()
    missing_data_policy: str | None = None
    fields: tuple[str, ...] = ()  # column / variable names, if known
    notes: str | None = None


class DatasetConflict(Exception):
    """Raised when a different record is registered under an existing id."""


class DatasetRegistry:
    """An in-memory registry of dataset records keyed by their stable id.

    Registering the identical record again is idempotent; registering a *different*
    record under the same id raises :class:`DatasetConflict` (the existing record is
    kept). Call :meth:`add_version` to keep a genuinely new version alongside the old."""

    def __init__(self) -> None:
        self._by_id: dict[UUID, DatasetRecord] = {}

    def __len__(self) -> int:
        return len(self._by_id)

    def __contains__(self, rid: UUID) -> bool:
        return rid in self._by_id

    def get(self, rid: UUID) -> DatasetRecord | None:
        return self._by_id.get(rid)

    def all(self) -> tuple[DatasetRecord, ...]:
        return tuple(self._by_id.values())

    def register(self, record: DatasetRecord) -> DatasetRecord:
        existing = self._by_id.get(record.id)
        if existing is not None and existing != record:
            raise DatasetConflict(
                f"a different record is already registered under {record.id} "
                f"({existing.source.accession}); register a new version instead"
            )
        self._by_id[record.id] = record
        return record

    def add_version(self, record: DatasetRecord, *, version: str) -> DatasetRecord:
        """Register a record under a version-suffixed id, preserving any earlier one."""
        versioned = record.model_copy(update={"id": stable_id(f"{record.id}:v:{version}")})
        self._by_id[versioned.id] = versioned
        return versioned
