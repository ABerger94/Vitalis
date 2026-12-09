"""Scientific review of model components (spec: alopecia extension v1.1, §3).

Review state is separate from evidence status. Evidence status says what the literature
supports; review state says who checked the model's use of it, and how.

A review approves specific components, each pinned by its content hash, so an edited
component is unreviewed again. Records are immutable: a correction is a new record that
revokes the old one.

Limit: software cannot prove that a reviewer is a human expert. The rules below stop
accidental or automated promotion; the recorded identity and credentials make a false
claim attributable. AI assistants must never create ``human_expert`` records.
"""

from __future__ import annotations

from datetime import datetime
from enum import StrEnum
from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field, model_validator

from vitalis.domain.identifiers import new_id, utc_now


class ReviewLevel(StrEnum):
    """Ordered: ``UNREVIEWED < TECHNICALLY_REVIEWED < BIOLOGICALLY_REVIEWED`` (by rank,
    not alphabetically, so ``min``/``max`` over levels mean least/most reviewed)."""

    UNREVIEWED = "unreviewed"
    TECHNICALLY_REVIEWED = "technically_reviewed"
    BIOLOGICALLY_REVIEWED = "biologically_reviewed"

    @property
    def rank(self) -> int:
        return _RANK[self]

    def __lt__(self, other: object) -> bool:
        if not isinstance(other, ReviewLevel):
            return NotImplemented
        return self.rank < other.rank

    def __le__(self, other: object) -> bool:
        if not isinstance(other, ReviewLevel):
            return NotImplemented
        return self.rank <= other.rank

    def __gt__(self, other: object) -> bool:
        if not isinstance(other, ReviewLevel):
            return NotImplemented
        return self.rank > other.rank

    def __ge__(self, other: object) -> bool:
        if not isinstance(other, ReviewLevel):
            return NotImplemented
        return self.rank >= other.rank

    __hash__ = StrEnum.__hash__


_RANK = {
    ReviewLevel.UNREVIEWED: 0,
    ReviewLevel.TECHNICALLY_REVIEWED: 1,
    ReviewLevel.BIOLOGICALLY_REVIEWED: 2,
}


class ReviewerKind(StrEnum):
    #: A qualified subject-matter expert (the only kind that may approve biology).
    HUMAN_EXPERT = "human_expert"
    #: A person checking implementation, units, assumptions and traceability.
    HUMAN_TECHNICAL = "human_technical"
    #: Checks performed by or with an AI assistant.
    AI_ASSISTED = "ai_assisted"


class ComponentKind(StrEnum):
    BINDING = "binding"
    BRIDGE = "bridge"


class Reviewer(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str = Field(min_length=1)
    kind: ReviewerKind
    credentials: str | None = None
    affiliation: str | None = None


class ReviewedComponent(BaseModel):
    """One component a review covers, pinned to its content at review time."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: ComponentKind
    component_id: UUID
    content_hash: str = Field(min_length=64, max_length=64)


class ReviewRecord(BaseModel):
    """An immutable review (or, with ``revokes``, the revocation of one)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID = Field(default_factory=new_id)
    model_id: UUID
    model_version: int = Field(ge=1)
    reviewer: Reviewer
    level: ReviewLevel
    reviewed_at: datetime = Field(default_factory=utc_now)
    scope: tuple[ReviewedComponent, ...] = ()
    #: Approves the combination of the components in this model version (pinned by the
    #: model's content hash), not just each component on its own.
    composition: bool = False
    model_hash: str | None = None
    findings: tuple[str, ...] = ()
    conditions: tuple[str, ...] = ()
    revokes: UUID | None = None

    @model_validator(mode="after")
    def _check(self) -> ReviewRecord:
        if self.revokes is not None:
            if self.scope or self.composition or self.level is not ReviewLevel.UNREVIEWED:
                raise ValueError("a revocation has no scope, composition or level")
            if not self.findings:
                raise ValueError("a revocation needs a reason (findings)")
            return self
        if self.level is ReviewLevel.UNREVIEWED:
            raise ValueError("a review must record a level above 'unreviewed'")
        if not self.scope:
            raise ValueError("a review must name the components it covers")
        if len({(c.kind, c.component_id) for c in self.scope}) != len(self.scope):
            raise ValueError("a review names a component twice")
        if self.composition and not self.model_hash:
            raise ValueError("approving the composition needs the model's content hash")
        if self.level is ReviewLevel.BIOLOGICALLY_REVIEWED:
            if self.reviewer.kind is not ReviewerKind.HUMAN_EXPERT:
                raise ValueError(
                    "biological review requires a human subject-matter expert "
                    f"(reviewer kind is '{self.reviewer.kind.value}')"
                )
            if not (self.reviewer.credentials or "").strip():
                raise ValueError("biological review requires the reviewer's credentials")
        return self


class ComponentReview(BaseModel):
    """The review state of one component, as computed from the review records."""

    model_config = ConfigDict(frozen=True)

    kind: ComponentKind
    component_id: UUID
    ref: str
    level: ReviewLevel
    review_ids: tuple[UUID, ...] = ()
    speculative: bool = False


class ReviewStatus(BaseModel):
    """Review state of a model version: every component, and the model as a whole."""

    model_config = ConfigDict(frozen=True)

    model_id: UUID
    model_version: int
    level: ReviewLevel
    components: tuple[ComponentReview, ...]
    composition_approved: bool
    speculative: tuple[str, ...]

    @property
    def release_label(self) -> str:
        if self.level is ReviewLevel.BIOLOGICALLY_REVIEWED and self.composition_approved:
            return "scientifically reviewed"
        return self.level.value.replace("_", " ")

    def reasons_not_reviewed(self) -> list[str]:
        """Why the model does not qualify as scientifically reviewed (empty if it does)."""
        out = [
            f"{c.kind.value} '{c.ref}' is {c.level.value.replace('_', ' ')}"
            for c in self.components
            if c.level is not ReviewLevel.BIOLOGICALLY_REVIEWED
        ]
        if self.speculative:
            out.append(
                "speculative components are never part of a scientifically reviewed release: "
                + ", ".join(self.speculative)
            )
        elif not self.composition_approved:
            out.append("no biological review approves the composition of this model version")
        return out


class RunReview(BaseModel):
    """The review state a run was computed with (a snapshot at recording time)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    level: ReviewLevel
    release_label: str
    components: dict[str, ReviewLevel] = Field(default_factory=dict)
    speculative: tuple[str, ...] = ()

    @classmethod
    def from_status(cls, status: ReviewStatus) -> RunReview:
        return cls(
            level=status.level,
            release_label=status.release_label,
            components={c.ref: c.level for c in status.components},
            speculative=status.speculative,
        )
