"""Evidence records and evidence status.

VITALIS distinguishes biological knowledge from model assumptions. Evidence status
labels describe the *support* for a model component, not absolute truth.
"""

from __future__ import annotations

from datetime import datetime
from enum import StrEnum
from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.identifiers import new_id, utc_now


class EvidenceType(StrEnum):
    EXPERIMENTAL_OBSERVATION = "experimental_observation"
    PUBLISHED_RESEARCH = "published_research"
    CURATED_DATABASE = "curated_database"
    ESTABLISHED_MODEL = "established_model"
    USER_SUPPLIED = "user_supplied"
    SIMPLIFIED_ASSUMPTION = "simplified_assumption"
    ARTIFICIAL_LIFE_RULE = "artificial_life_rule"
    SPECULATIVE_HYPOTHESIS = "speculative_hypothesis"


class EvidenceStatus(StrEnum):
    SUPPORTED = "supported"
    PARTIALLY_SUPPORTED = "partially_supported"
    UNVALIDATED = "unvalidated"
    EXPERIMENTAL = "experimental"
    ARTIFICIAL = "artificial"
    CONTRADICTED = "contradicted"


class EvidenceRecord(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: UUID = Field(default_factory=new_id)
    evidence_type: EvidenceType
    title: str | None = None
    authors: list[str] = Field(default_factory=list)
    publication_year: int | None = None
    source_identifier: str | None = None  # e.g. DOI, PMID, UniProt accession
    source_url: str | None = None
    supported_claims: list[str] = Field(default_factory=list)
    limitations: list[str] = Field(default_factory=list)
    license: str | None = None
    imported_at: datetime = Field(default_factory=utc_now)


#: Statuses that assert something about the evidence, so they need at least one record.
EVIDENCE_BACKED_STATUSES = frozenset(
    {EvidenceStatus.SUPPORTED, EvidenceStatus.PARTIALLY_SUPPORTED, EvidenceStatus.CONTRADICTED}
)
