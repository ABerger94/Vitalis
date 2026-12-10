"""Provenance primitives for ingested evidence and datasets (milestone A7).

Every import records where the bytes came from, when, their hash, and the licence, and
keeps raw, normalized and derived data distinguishable. These records are data, not
trust: a verified bibliographic record still says nothing about whether a claim holds
(that is a human review, A1).
"""

from __future__ import annotations

import hashlib
from datetime import datetime
from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.identifiers import utc_now


def sha256_hex(raw: bytes) -> str:
    """Hex SHA-256 of the exact bytes received from a source."""
    return hashlib.sha256(raw).hexdigest()


class DataLayer(StrEnum):
    """Which processing layer a dataset record holds. Raw, normalized and derived data
    are always distinguishable (spec A7)."""

    RAW = "raw"
    NORMALIZED = "normalized"
    DERIVED = "derived"


class SourceProvenance(BaseModel):
    """Where an imported artifact came from, and how to find it again."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    database: str = Field(min_length=1)  # e.g. "europe_pmc", "ncbi_geo"
    accession: str = Field(min_length=1)  # e.g. a PMID, DOI or GEO series id
    url: str = Field(min_length=1)
    retrieved_at: datetime = Field(default_factory=utc_now)
    raw_sha256: str = Field(min_length=64, max_length=64)
    raw_bytes: int = Field(ge=0)
    license: str | None = None  # None means "not stated by the source" (recorded as such)
    retrieved_by: str = Field(min_length=1)  # a generic client name, never personal data


class Transformation(BaseModel):
    """One step applied to raw data on the way to a normalized or derived record."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    step: str = Field(min_length=1)  # e.g. "parse_json", "map_fields", "units:TPM->log2"
    detail: str | None = None
    at: datetime = Field(default_factory=utc_now)
