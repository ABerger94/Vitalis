"""Deterministic serialization and content hashing.

Canonical JSON (sorted keys, fixed separators, collections ordered by id) means equal
content always produces the same bytes and the same hash. Volatile timestamps are
excluded from content hashes so that hashes identify *scientific* content.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any

from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.evidence import EvidenceRecord
from vitalis.domain.relationships import BiologicalRelationship
from vitalis.graph.registry import LivingSystemsGraph

GRAPH_SCHEMA_VERSION = 1
VOLATILE_KEYS = frozenset({"created_at", "updated_at", "imported_at"})


def graph_to_dict(graph: LivingSystemsGraph) -> dict[str, Any]:
    return {
        "schema_version": GRAPH_SCHEMA_VERSION,
        "entities": [
            e.model_dump(mode="json") for e in sorted(graph.entities, key=lambda e: str(e.id))
        ],
        "relationships": [
            r.model_dump(mode="json") for r in sorted(graph.relationships, key=lambda r: str(r.id))
        ],
        "evidence": [
            ev.model_dump(mode="json") for ev in sorted(graph.evidence, key=lambda e: str(e.id))
        ],
    }


def graph_from_dict(data: dict[str, Any], *, strict: bool = True) -> LivingSystemsGraph:
    """Rebuild a graph. With ``strict=False`` dangling relationships are kept so the
    validator can report them instead of failing the load."""
    if data.get("schema_version") != GRAPH_SCHEMA_VERSION:
        raise ValueError(f"unsupported graph schema version {data.get('schema_version')}")
    graph = LivingSystemsGraph()
    for e in data.get("entities", []):
        graph.add_entity(BiologicalEntity.model_validate(e))
    for ev in data.get("evidence", []):
        graph.add_evidence(EvidenceRecord.model_validate(ev))
    for r in data.get("relationships", []):
        rel = BiologicalRelationship.model_validate(r)
        if strict:
            graph.add_relationship(rel)
        else:
            graph._relationships[rel.id] = rel
    return graph


def _strip_volatile(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _strip_volatile(v) for k, v in obj.items() if k not in VOLATILE_KEYS}
    if isinstance(obj, list):
        return [_strip_volatile(v) for v in obj]
    return obj


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def content_hash(obj: Any) -> str:
    return hashlib.sha256(canonical_json(_strip_volatile(obj)).encode()).hexdigest()
