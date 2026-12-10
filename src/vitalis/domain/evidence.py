"""Evidence records and evidence status.

VITALIS distinguishes biological knowledge from model assumptions. Evidence status
labels describe the *support* for a model component, not absolute truth.
"""

from __future__ import annotations

from datetime import datetime
from enum import StrEnum
from typing import Any, Literal
from uuid import UUID

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)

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


class ExperimentalSystem(StrEnum):
    IN_VIVO = "in_vivo"
    EX_VIVO_ORGAN_CULTURE = "ex_vivo_organ_culture"
    CELL_CULTURE = "cell_culture"
    ORGANOID = "organoid"
    CLINICAL_OBSERVATIONAL = "clinical_observational"
    CLINICAL_TRIAL = "clinical_trial"
    COMPUTATIONAL = "computational"


class PublicationKind(StrEnum):
    PRIMARY = "primary"
    REVIEW = "review"
    CLINICAL_STUDY = "clinical_study"


#: Context fields added in Sprint A7; omitted from documents when unset so that contexts
#: written before A7 keep their content hashes.
_OPTIONAL_CONTEXT_FIELDS = ("disease_subtype", "biological_population", "conditions")


class EvidenceContext(BaseModel):
    """The biological context a finding was observed in. Findings from human scalp,
    mouse dorsal skin and cultured cells are different evidence and must stay apart."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    species: str = Field(min_length=1)
    anatomical_site: str | None = None
    disease_context: str | None = None
    experimental_system: ExperimentalSystem | None = None
    cell_or_tissue_type: str | None = None
    measurement_method: str | None = None
    sample_size: int | None = Field(default=None, ge=1)
    biological_replicates: int | None = Field(default=None, ge=1)
    time_point: str | None = None
    effect_direction: Literal["increase", "decrease", "no_change", "mixed"] | None = None
    effect_size: str | None = None  # value with units, e.g. "2.3-fold" or "-40 %"
    uncertainty: str | None = None
    # Added in Sprint A7 (Phase 0 evidence-context schema). Omitted from documents when
    # unset so that existing contexts keep their content hashes (additive only).
    disease_subtype: str | None = None  # e.g. "lichen planopilaris" within cicatricial alopecia
    biological_population: str | None = None  # cohort, strain or cell line, e.g. "C3H/HeJ"
    conditions: str | None = None  # experimental conditions, e.g. "IFN-gamma 50 IU/mL, 4 days"

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        for name in _OPTIONAL_CONTEXT_FIELDS:
            if getattr(self, name) is None:
                data.pop(name, None)
        return data


class BibliographicVerification(BaseModel):
    """A check of the bibliographic record against a database (PubMed, Europe PMC).

    This verifies that the publication exists as cited, not that it supports any claim:
    that is assessed per use (``MechanismBinding.evidence_assessments``)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    database: Literal["pubmed", "europe_pmc"]
    verified_by: str = Field(min_length=1)
    verified_at: datetime
    doi: str | None = None
    pmid: str | None = None
    pmcid: str | None = None

    @model_validator(mode="after")
    def _identifier(self) -> BibliographicVerification:
        if not (self.doi or self.pmid or self.pmcid):
            raise ValueError("a verification needs a DOI, PMID or PMCID")
        return self


#: Fields added in Sprint A1; omitted from documents when unset so that existing models
#: keep their content hashes.
_OPTIONAL_EVIDENCE_FIELDS = ("context", "publication_kind", "verification")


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
    context: EvidenceContext | None = None
    publication_kind: PublicationKind | None = None
    verification: BibliographicVerification | None = None

    @model_serializer(mode="wrap")
    def _omit_unset(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        for name in _OPTIONAL_EVIDENCE_FIELDS:
            if getattr(self, name) is None:
                data.pop(name, None)
        return data

    @property
    def needs_verification(self) -> bool:
        """Published research is trusted only once its bibliographic record is verified."""
        return self.evidence_type is EvidenceType.PUBLISHED_RESEARCH and self.verification is None

    @property
    def speculative(self) -> bool:
        return self.evidence_type in SPECULATIVE_EVIDENCE_TYPES


#: Statuses that assert something about the evidence, so they need at least one record.
EVIDENCE_BACKED_STATUSES = frozenset(
    {EvidenceStatus.SUPPORTED, EvidenceStatus.PARTIALLY_SUPPORTED, EvidenceStatus.CONTRADICTED}
)


#: Evidence that does not describe observed biology; components resting on it are listed
#: as speculative on every run (spec §3.3).
SPECULATIVE_EVIDENCE_TYPES = frozenset(
    {EvidenceType.SPECULATIVE_HYPOTHESIS, EvidenceType.ARTIFICIAL_LIFE_RULE}
)
SPECULATIVE_STATUSES = frozenset({EvidenceStatus.EXPERIMENTAL, EvidenceStatus.ARTIFICIAL})
