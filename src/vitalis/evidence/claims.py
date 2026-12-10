"""Proposed claims from ingested evidence (milestone A7).

**Hard rule (spec A7):** automated extraction may only *propose* claims. A proposed
claim never becomes a trusted, executable mechanism by itself, and repetition across
papers never auto-promotes it. A proposal becomes trusted only through a human review
record (A1). Nothing in this module sets a trusted state, and nothing classifies a claim
as "established".
"""

from __future__ import annotations

from enum import StrEnum
from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.evidence import (
    EvidenceContext,
    EvidenceRecord,
    EvidenceType,
    ExperimentalSystem,
    PublicationKind,
)
from vitalis.domain.identifiers import stable_id, utc_now


class EvidenceClass(StrEnum):
    """The distinct evidence classes (spec A7). They never collapse into one another, and
    ``ESTABLISHED_HUMAN`` is never assigned automatically - it is a human judgement."""

    ESTABLISHED_HUMAN = "established_human"
    HUMAN_OBSERVATIONAL = "human_observational"
    HUMAN_EXPERIMENTAL = "human_experimental"
    ANIMAL_MODEL = "animal_model"
    IN_VITRO = "in_vitro"
    ORGANOID = "organoid"
    COMPUTATIONAL_INFERENCE = "computational_inference"
    SPECULATIVE_HYPOTHESIS = "speculative_hypothesis"


class ClaimStatus(StrEnum):
    """Review state of a proposed claim. Only ``PROPOSED`` is ever set by automation;
    the trusted states are reached solely through human review (A1)."""

    PROPOSED = "proposed"
    UNDER_REVIEW = "under_review"
    ACCEPTED = "accepted"
    REJECTED = "rejected"


_HUMAN = "homo sapiens"


def classify(context: EvidenceContext, kind: PublicationKind | None = None) -> EvidenceClass:
    """Propose a *conservative* evidence class from the context. Never returns
    ``ESTABLISHED_HUMAN`` (which requires human judgement) and never upgrades on
    repetition. A record with no context cannot be classified by automation (the class
    is left unset for human review); callers handle that case, this requires a context."""
    species = (context.species or "").strip().lower()
    system = context.experimental_system
    if system is ExperimentalSystem.ORGANOID:
        return EvidenceClass.ORGANOID
    if system is ExperimentalSystem.CELL_CULTURE:
        return EvidenceClass.IN_VITRO
    if system is ExperimentalSystem.COMPUTATIONAL:
        return EvidenceClass.COMPUTATIONAL_INFERENCE
    if species == _HUMAN:
        if system in (ExperimentalSystem.CLINICAL_TRIAL, ExperimentalSystem.EX_VIVO_ORGAN_CULTURE):
            return EvidenceClass.HUMAN_EXPERIMENTAL
        return EvidenceClass.HUMAN_OBSERVATIONAL
    # any non-human in-vivo / ex-vivo system
    return EvidenceClass.ANIMAL_MODEL


class ProposedClaim(BaseModel):
    """A candidate claim extracted from an evidence record. Not trusted until reviewed."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID
    text: str = Field(min_length=1)
    evidence_id: UUID
    #: None when automation cannot classify the evidence (no context); a human review
    #: assigns the class. Automation never assigns ESTABLISHED_HUMAN.
    evidence_class: EvidenceClass | None
    status: ClaimStatus = ClaimStatus.PROPOSED
    source_excerpt: str | None = None  # the text it was drawn from (data, not a claim)
    proposed_by: str = "automated ingestion"
    proposed_at: object = Field(default_factory=utc_now)
    note: str = (
        "Proposed by automated extraction. Not a trusted mechanism: it becomes executable "
        "only through a human review record (A1). Repetition across papers does not promote it."
    )


def propose_claims(
    record: EvidenceRecord, *, abstract: str | None = None, max_claims: int = 3
) -> list[ProposedClaim]:
    """Propose candidate claims from a record's title and (optional) abstract.

    Each proposal is ``PROPOSED`` and carries the sentence it came from. The abstract is
    split naively into sentences; this is deliberately conservative - it proposes, it does
    not decide. Speculative-type evidence yields speculative-class proposals."""
    kind = record.publication_kind
    if record.evidence_type in (
        EvidenceType.SPECULATIVE_HYPOTHESIS,
        EvidenceType.ARTIFICIAL_LIFE_RULE,
    ):
        cls: EvidenceClass | None = EvidenceClass.SPECULATIVE_HYPOTHESIS
    elif record.context is not None:
        cls = classify(record.context, kind)
    else:
        cls = None  # not classifiable by automation; a human review assigns the class
    candidates: list[tuple[str, str | None]] = []
    if record.title:
        candidates.append((record.title.strip().rstrip("."), record.title))
    if abstract:
        for sentence in _sentences(abstract):
            candidates.append((sentence, sentence))
    seen: set[str] = set()
    out: list[ProposedClaim] = []
    for text, excerpt in candidates:
        key = text.lower()
        if not text or key in seen:
            continue
        seen.add(key)
        out.append(
            ProposedClaim(
                id=stable_id(f"claim:{record.id}:{len(out)}"),
                text=text,
                evidence_id=record.id,
                evidence_class=cls,
                source_excerpt=excerpt,
            )
        )
        if len(out) >= max_claims:
            break
    return out


def _sentences(text: str) -> list[str]:
    import re

    parts = re.split(r"(?<=[.!?])\s+", text.strip())
    return [p.strip() for p in parts if len(p.strip()) > 20]
