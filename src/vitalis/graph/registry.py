"""In-memory Living Systems Graph with referentially safe mutation operations."""

from __future__ import annotations

from collections.abc import Iterator
from typing import Any, Literal
from uuid import UUID

import networkx as nx

from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.evidence import EvidenceRecord
from vitalis.domain.identifiers import utc_now
from vitalis.domain.relationships import BiologicalRelationship, Direction


class GraphError(ValueError):
    pass


class LivingSystemsGraph:
    """Entities, typed relationships and evidence records.

    Mutation methods keep the graph referentially consistent (no dangling
    relationships). The validator still checks consistency, because documents can be
    edited or imported outside this API.
    """

    def __init__(self) -> None:
        self._entities: dict[UUID, BiologicalEntity] = {}
        self._relationships: dict[UUID, BiologicalRelationship] = {}
        self._evidence: dict[UUID, EvidenceRecord] = {}

    # -- entities ----------------------------------------------------------------------
    def add_entity(self, entity: BiologicalEntity) -> BiologicalEntity:
        if entity.id in self._entities:
            raise GraphError(f"entity {entity.id} already exists")
        self._entities[entity.id] = entity
        return entity

    def get_entity(self, entity_id: UUID) -> BiologicalEntity:
        try:
            return self._entities[entity_id]
        except KeyError:
            raise GraphError(f"entity {entity_id} does not exist") from None

    def has_entity(self, entity_id: UUID) -> bool:
        return entity_id in self._entities

    def update_entity(self, entity_id: UUID, **changes: Any) -> BiologicalEntity:
        if "id" in changes:
            raise GraphError("entity identity is immutable")
        current = self.get_entity(entity_id)
        updated = BiologicalEntity.model_validate(
            {**current.model_dump(), **changes, "updated_at": utc_now()}
        )
        self._entities[entity_id] = updated
        return updated

    def remove_entity(self, entity_id: UUID, *, cascade: bool = False) -> None:
        self.get_entity(entity_id)
        incident = [r.id for r in self.relationships_of(entity_id, direction="both")]
        if incident and not cascade:
            raise GraphError(
                f"entity {entity_id} has {len(incident)} relationships; pass cascade=True"
            )
        for rid in incident:
            del self._relationships[rid]
        del self._entities[entity_id]

    @property
    def entities(self) -> list[BiologicalEntity]:
        return list(self._entities.values())

    def find_entities(
        self,
        *,
        entity_type: str | None = None,
        scale: str | None = None,
        name: str | None = None,
    ) -> list[BiologicalEntity]:
        return [
            e
            for e in self._entities.values()
            if (entity_type is None or e.entity_type == entity_type)
            and (scale is None or e.biological_scale == scale)
            and (name is None or e.name == name)
        ]

    def entity_by_name(self, name: str) -> BiologicalEntity:
        matches = self.find_entities(name=name)
        if len(matches) != 1:
            raise GraphError(f"expected exactly one entity named '{name}', found {len(matches)}")
        return matches[0]

    def resolve_entity(self, ref: str | UUID) -> BiologicalEntity:
        """Resolve an entity by UUID or unique name."""
        if isinstance(ref, UUID):
            return self.get_entity(ref)
        try:
            return self.get_entity(UUID(ref))
        except ValueError:
            return self.entity_by_name(ref)

    # -- relationships -----------------------------------------------------------------
    def add_relationship(self, relationship: BiologicalRelationship) -> BiologicalRelationship:
        if relationship.id in self._relationships:
            raise GraphError(f"relationship {relationship.id} already exists")
        for endpoint in (relationship.source_entity_id, relationship.target_entity_id):
            if endpoint not in self._entities:
                raise GraphError(f"relationship endpoint {endpoint} does not exist")
        self._relationships[relationship.id] = relationship
        return relationship

    def connect(
        self,
        source: BiologicalEntity | UUID,
        relationship_type: str,
        target: BiologicalEntity | UUID,
        **fields: Any,
    ) -> BiologicalRelationship:
        """Convenience wrapper around :meth:`add_relationship`."""
        sid = source.id if isinstance(source, BiologicalEntity) else source
        tid = target.id if isinstance(target, BiologicalEntity) else target
        return self.add_relationship(
            BiologicalRelationship(
                source_entity_id=sid,
                target_entity_id=tid,
                relationship_type=relationship_type,
                **fields,
            )
        )

    def get_relationship(self, relationship_id: UUID) -> BiologicalRelationship:
        try:
            return self._relationships[relationship_id]
        except KeyError:
            raise GraphError(f"relationship {relationship_id} does not exist") from None

    def remove_relationship(self, relationship_id: UUID) -> None:
        self.get_relationship(relationship_id)
        del self._relationships[relationship_id]

    @property
    def relationships(self) -> list[BiologicalRelationship]:
        return list(self._relationships.values())

    def relationships_of(
        self,
        entity_id: UUID,
        *,
        direction: Literal["out", "in", "both"] = "out",
        relationship_type: str | None = None,
    ) -> Iterator[BiologicalRelationship]:
        for r in self._relationships.values():
            if relationship_type is not None and r.relationship_type != relationship_type:
                continue
            undirected = r.direction is Direction.UNDIRECTED
            out = r.source_entity_id == entity_id or (
                undirected and r.target_entity_id == entity_id
            )
            inc = r.target_entity_id == entity_id or (
                undirected and r.source_entity_id == entity_id
            )
            if (
                (direction == "out" and out)
                or (direction == "in" and inc)
                or (direction == "both" and (out or inc))
            ):
                yield r

    # -- evidence ----------------------------------------------------------------------
    def add_evidence(self, record: EvidenceRecord) -> EvidenceRecord:
        if record.id in self._evidence:
            raise GraphError(f"evidence {record.id} already exists")
        self._evidence[record.id] = record
        return record

    def get_evidence(self, evidence_id: UUID) -> EvidenceRecord:
        try:
            return self._evidence[evidence_id]
        except KeyError:
            raise GraphError(f"evidence {evidence_id} does not exist") from None

    def replace_evidence(self, record: EvidenceRecord) -> EvidenceRecord:
        """Replace an existing record (same id) with an edited copy."""
        if record.id not in self._evidence:
            raise GraphError(f"evidence {record.id} does not exist")
        self._evidence[record.id] = record
        return record

    def has_evidence(self, evidence_id: UUID) -> bool:
        return evidence_id in self._evidence

    @property
    def evidence(self) -> list[EvidenceRecord]:
        return list(self._evidence.values())

    # -- analysis view -----------------------------------------------------------------
    def to_networkx(self, relationship_types: set[str] | None = None) -> nx.MultiDiGraph:
        """Directed multigraph view; undirected relationships become two arcs."""
        g = nx.MultiDiGraph()
        for e in self._entities.values():
            g.add_node(e.id, name=e.name, entity_type=e.entity_type, scale=e.biological_scale)
        for r in self._relationships.values():
            if relationship_types is not None and r.relationship_type not in relationship_types:
                continue
            g.add_edge(r.source_entity_id, r.target_entity_id, key=r.id, type=r.relationship_type)
            if r.direction is Direction.UNDIRECTED:
                g.add_edge(
                    r.target_entity_id, r.source_entity_id, key=r.id, type=r.relationship_type
                )
        return g

    def __len__(self) -> int:
        return len(self._entities)
