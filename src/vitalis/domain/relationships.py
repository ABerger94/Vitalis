"""Typed biological relationships with formal semantics.

A relationship is *descriptive* unless it references a mechanism binding, in which case
the referenced mechanism defines its mathematics. In particular, ``inhibits`` is never
silently translated into a negative coefficient: only an explicit mechanism can do that.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum
from typing import Any
from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.entities import EntityType as E
from vitalis.domain.evidence import EvidenceStatus
from vitalis.domain.identifiers import new_id


class RelationshipType(StrEnum):
    CONTAINS = "contains"
    EXPRESSES = "expresses"
    ENCODES = "encodes"
    REGULATES = "regulates"
    ACTIVATES = "activates"
    INHIBITS = "inhibits"
    CATALYZES = "catalyzes"
    BINDS = "binds"
    TRANSPORTS = "transports"
    INTERACTS_WITH = "interacts_with"
    DIFFERENTIATES_INTO = "differentiates_into"
    DIVIDES_INTO = "divides_into"
    INHERITS_FROM = "inherits_from"
    COMPETES_WITH = "competes_with"
    CONSUMES = "consumes"
    PRODUCES = "produces"
    INFLUENCES_SURVIVAL_OF = "influences_survival_of"
    INFLUENCES_REPRODUCTION_OF = "influences_reproduction_of"


class Direction(StrEnum):
    DIRECTED = "directed"
    UNDIRECTED = "undirected"


class ScaleRule(StrEnum):
    NONE = "none"
    SOURCE_AT_OR_ABOVE_TARGET = "source_at_or_above_target"


@dataclass(frozen=True)
class RelationshipSemantics:
    relationship_type: str
    description: str
    direction: Direction = Direction.DIRECTED
    source_types: frozenset[str] | None = None  # None = any registered type
    target_types: frozenset[str] | None = None
    scale_rule: ScaleRule = ScaleRule.NONE
    regulatory: bool = False  # participates in feedback-loop analysis
    tags: frozenset[str] = field(default_factory=frozenset)


_MOLECULAR = frozenset({E.MOLECULE, E.GENE, E.RNA, E.PROTEIN, E.METABOLITE})
_REGULATOR_TARGETS = _MOLECULAR | {E.REACTION, E.PATHWAY, E.CELL, E.CELL_TYPE}
_CELLS = frozenset({E.CELL, E.CELL_TYPE})
_LIVING = frozenset({E.CELL, E.CELL_TYPE, E.ORGANISM, E.POPULATION})


def _s(*types: str) -> frozenset[str]:
    return frozenset(types)


_BUILTIN: list[RelationshipSemantics] = [
    RelationshipSemantics(
        RelationshipType.CONTAINS,
        "Source physically or organizationally contains target.",
        scale_rule=ScaleRule.SOURCE_AT_OR_ABOVE_TARGET,
    ),
    RelationshipSemantics(
        RelationshipType.EXPRESSES,
        "A cell, tissue or organism expresses a gene product.",
        source_types=_s(E.CELL, E.CELL_TYPE, E.TISSUE, E.ORGAN, E.ORGANISM),
        target_types=_s(E.GENE, E.RNA, E.PROTEIN),
    ),
    RelationshipSemantics(
        RelationshipType.ENCODES,
        "A gene encodes an RNA or protein; an RNA encodes a protein.",
        source_types=_s(E.GENE, E.RNA),
        target_types=_s(E.RNA, E.PROTEIN),
    ),
    RelationshipSemantics(
        RelationshipType.REGULATES,
        "Source regulates target with unspecified sign.",
        source_types=_MOLECULAR,
        target_types=_REGULATOR_TARGETS,
        regulatory=True,
    ),
    RelationshipSemantics(
        RelationshipType.ACTIVATES,
        "Source increases target activity or abundance.",
        source_types=_MOLECULAR,
        target_types=_REGULATOR_TARGETS,
        regulatory=True,
    ),
    RelationshipSemantics(
        RelationshipType.INHIBITS,
        "Source decreases target activity or abundance.",
        source_types=_MOLECULAR,
        target_types=_REGULATOR_TARGETS,
        regulatory=True,
    ),
    RelationshipSemantics(
        RelationshipType.CATALYZES,
        "An enzyme or ribozyme catalyzes a reaction.",
        source_types=_s(E.PROTEIN, E.RNA, E.MOLECULE),
        target_types=_s(E.REACTION),
    ),
    RelationshipSemantics(
        RelationshipType.BINDS,
        "Two molecular entities physically bind.",
        direction=Direction.UNDIRECTED,
        source_types=_MOLECULAR,
        target_types=_MOLECULAR,
    ),
    RelationshipSemantics(
        RelationshipType.TRANSPORTS,
        "A transporter, organelle or cell moves a molecular entity.",
        source_types=_s(E.PROTEIN, E.ORGANELLE, E.CELL),
        target_types=_MOLECULAR,
    ),
    RelationshipSemantics(
        RelationshipType.INTERACTS_WITH,
        "Generic, unspecified interaction.",
        direction=Direction.UNDIRECTED,
    ),
    RelationshipSemantics(
        RelationshipType.DIFFERENTIATES_INTO,
        "A cell or cell type differentiates into another.",
        source_types=_CELLS,
        target_types=_CELLS,
    ),
    RelationshipSemantics(
        RelationshipType.DIVIDES_INTO,
        "A cell divides into daughter cells.",
        source_types=_s(E.CELL),
        target_types=_s(E.CELL),
    ),
    RelationshipSemantics(
        RelationshipType.INHERITS_FROM,
        "Target is the ancestor from which source inherits.",
        source_types=_s(E.CELL, E.ORGANISM, E.GENE),
        target_types=_s(E.CELL, E.ORGANISM, E.GENE),
    ),
    RelationshipSemantics(
        RelationshipType.COMPETES_WITH,
        "Two living entities compete for a resource.",
        direction=Direction.UNDIRECTED,
        source_types=_LIVING,
        target_types=_LIVING,
    ),
    RelationshipSemantics(
        RelationshipType.CONSUMES,
        "A reaction or living entity consumes the target.",
        source_types=_s(E.REACTION) | _LIVING,
    ),
    RelationshipSemantics(
        RelationshipType.PRODUCES,
        "A reaction or living entity produces the target.",
        source_types=_s(E.REACTION) | _LIVING,
    ),
    RelationshipSemantics(
        RelationshipType.INFLUENCES_SURVIVAL_OF,
        "Source influences survival of a living target.",
        target_types=_LIVING,
    ),
    RelationshipSemantics(
        RelationshipType.INFLUENCES_REPRODUCTION_OF,
        "Source influences reproduction of a living target.",
        target_types=_LIVING,
    ),
]


class RelationshipSemanticsRegistry:
    def __init__(self) -> None:
        self._semantics: dict[str, RelationshipSemantics] = {
            str(s.relationship_type): s for s in _BUILTIN
        }

    def register(self, semantics: RelationshipSemantics) -> None:
        key = str(semantics.relationship_type)
        if key in self._semantics:
            raise ValueError(f"relationship type '{key}' is already registered")
        self._semantics[key] = semantics

    def get(self, relationship_type: str) -> RelationshipSemantics | None:
        return self._semantics.get(relationship_type)

    def regulatory_types(self) -> set[str]:
        return {k for k, s in self._semantics.items() if s.regulatory}


DEFAULT_RELATIONSHIP_SEMANTICS = RelationshipSemanticsRegistry()


class BiologicalRelationship(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)

    id: UUID = Field(default_factory=new_id)
    source_entity_id: UUID
    target_entity_id: UUID
    relationship_type: str
    direction: Direction | None = None  # None = use the type's default
    properties: dict[str, Any] = Field(default_factory=dict)
    mechanism_id: UUID | None = None  # id of a MechanismBinding in the model
    evidence_ids: list[UUID] = Field(default_factory=list)
    evidence_status: EvidenceStatus = EvidenceStatus.UNVALIDATED
    confidence: float | None = Field(default=None, ge=0.0, le=1.0)

    def model_post_init(self, __context: Any) -> None:
        if self.direction is None:
            semantics = DEFAULT_RELATIONSHIP_SEMANTICS.get(self.relationship_type)
            self.direction = semantics.direction if semantics else Direction.DIRECTED
