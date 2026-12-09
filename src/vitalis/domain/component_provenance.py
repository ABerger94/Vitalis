"""Scientific provenance of model components (spec: alopecia extension v1.1, §3.4).

* Where each parameter value comes from (evidence, or an explicit assumption).
* For each cited evidence record, the claim it is cited for and whether it supports it:
  a publication can be bibliographically valid and still not support a given mechanism.
* For evidence from another species or site than the model's reference context, the
  assumption that makes the transfer plausible and how the model reflects its uncertainty.

All of these are part of the component's content (and of its content hash), so changing
them voids a review of the component.
"""

from __future__ import annotations

from typing import Any, ClassVar, Literal
from uuid import UUID

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)


class ReferenceContext(BaseModel):
    """The biological context a model describes (e.g. human, scalp)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    species: str = Field(min_length=1)
    anatomical_site: str | None = None


class ParameterSource(BaseModel):
    """Evidence for a parameter value, or the explicit assumption it rests on."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    evidence_ids: tuple[UUID, ...] = ()
    assumption: str | None = None

    @model_validator(mode="after")
    def _one(self) -> ParameterSource:
        has_assumption = bool((self.assumption or "").strip())
        if bool(self.evidence_ids) == has_assumption:
            raise ValueError("a parameter source names evidence or an assumption (exactly one)")
        return self


class EvidenceAssessment(BaseModel):
    """Whether one cited evidence record supports the claim it is cited for."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    claim: str = Field(min_length=1)
    supports: Literal["yes", "partially", "no"]
    notes: str | None = None


class SpeciesTransfer(BaseModel):
    """Why evidence from another species or site may inform this component."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    assumption: str = Field(min_length=1)
    uncertainty: str = Field(min_length=1)
    #: How the model reflects that uncertainty (e.g. "parameter range widened 3-fold").
    model_treatment: str = Field(min_length=1)


_PROVENANCE_FIELDS = ("parameter_sources", "evidence_assessments", "species_transfers")


class ComponentProvenance(BaseModel):
    """Provenance fields shared by mechanism bindings and scale bridges.

    Omitted from documents when empty, so existing models keep their content hashes."""

    parameter_sources: dict[str, ParameterSource] = Field(default_factory=dict)
    evidence_assessments: dict[UUID, EvidenceAssessment] = Field(default_factory=dict)
    species_transfers: dict[UUID, SpeciesTransfer] = Field(default_factory=dict)

    #: Fields left out of the document while empty (subclasses may add their own).
    omitted_when_empty: ClassVar[tuple[str, ...]] = _PROVENANCE_FIELDS

    @model_serializer(mode="wrap")
    def _omit_empty_provenance(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        for name in self.omitted_when_empty:
            if not getattr(self, name):
                data.pop(name, None)
        return data

    def provenance_evidence_ids(self) -> set[UUID]:
        """Evidence referenced by the provenance fields."""
        ids: set[UUID] = set(self.evidence_assessments) | set(self.species_transfers)
        for src in self.parameter_sources.values():
            ids.update(src.evidence_ids)
        return ids
