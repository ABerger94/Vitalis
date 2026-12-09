import pytest

from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.evidence import EvidenceRecord, EvidenceType
from vitalis.graph import GraphError, LivingSystemsGraph
from vitalis.graph.serialization import content_hash, graph_from_dict, graph_to_dict
from vitalis.graph.traversal import (
    clusters,
    connected_components,
    degree_centrality,
    dependencies,
    downstream,
    find_cycles,
    neighbors,
)


def _graph() -> tuple[LivingSystemsGraph, dict[str, BiologicalEntity]]:
    g = LivingSystemsGraph()
    e = {
        n: g.add_entity(BiologicalEntity(entity_type=t, name=n))
        for n, t in [
            ("geneA", EntityType.GENE),
            ("protA", EntityType.PROTEIN),
            ("protB", EntityType.PROTEIN),
            ("cell", EntityType.CELL),
            ("isolated", EntityType.METABOLITE),
        ]
    }
    g.connect(e["geneA"], "encodes", e["protA"])
    g.connect(e["protA"], "activates", e["protB"])
    g.connect(e["protB"], "inhibits", e["protA"])
    g.connect(e["cell"], "contains", e["protA"])
    return g, e


def test_entity_crud_and_cascade() -> None:
    g, e = _graph()
    with pytest.raises(GraphError):
        g.add_entity(e["geneA"])
    updated = g.update_entity(e["protA"].id, description="kinase")
    assert updated.description == "kinase"
    assert updated.updated_at >= e["protA"].updated_at
    with pytest.raises(GraphError):
        g.update_entity(e["protA"].id, id=e["protB"].id)
    with pytest.raises(GraphError, match="cascade"):
        g.remove_entity(e["protA"].id)
    g.remove_entity(e["protA"].id, cascade=True)
    assert len(g.relationships) == 0
    assert len(g) == 4


def test_relationships_require_existing_endpoints() -> None:
    g, e = _graph()
    ghost = BiologicalEntity(entity_type="protein", name="ghost")
    with pytest.raises(GraphError):
        g.connect(e["protA"], "binds", ghost)


def test_search_and_resolution() -> None:
    g, e = _graph()
    assert {x.name for x in g.find_entities(entity_type="protein")} == {"protA", "protB"}
    assert {x.name for x in g.find_entities(scale="cellular")} == {"cell"}
    assert g.resolve_entity("protB").id == e["protB"].id
    assert g.resolve_entity(str(e["protB"].id)).name == "protB"
    with pytest.raises(GraphError):
        g.resolve_entity("nope")


def test_undirected_relationships_are_visible_from_both_ends() -> None:
    g, e = _graph()
    g.connect(e["protA"], "binds", e["protB"])
    assert any(r.relationship_type == "binds" for r in g.relationships_of(e["protB"].id))


def test_traversal() -> None:
    g, e = _graph()
    assert downstream(g, e["geneA"].id) == {e["protA"].id, e["protB"].id}
    assert e["cell"].id in dependencies(g, e["protA"].id)
    assert neighbors(g, e["protA"].id) == {e["geneA"].id, e["protB"].id, e["cell"].id}
    cycles = find_cycles(g, {"activates", "inhibits"})
    assert len(cycles) == 1 and set(cycles[0]) == {e["protA"].id, e["protB"].id}
    comps = connected_components(g)
    assert len(comps) == 2 and comps[1] == {e["isolated"].id}
    assert sum(len(c) for c in clusters(g)) == 5
    assert degree_centrality(g)[e["protA"].id] > degree_centrality(g)[e["geneA"].id]


def test_serialization_round_trip_and_stable_hash() -> None:
    g, _ = _graph()
    g.add_evidence(EvidenceRecord(evidence_type=EvidenceType.PUBLISHED_RESEARCH, title="x"))
    doc = graph_to_dict(g)
    g2 = graph_from_dict(doc)
    assert graph_to_dict(g2) == doc
    assert content_hash(doc) == content_hash(graph_to_dict(g2))
    # Timestamps are volatile and must not affect the scientific content hash.
    first = g2.entities[0]
    g2.update_entity(first.id)
    assert content_hash(graph_to_dict(g2)) == content_hash(doc)
    g2.update_entity(first.id, description="changed")
    assert content_hash(graph_to_dict(g2)) != content_hash(doc)


def test_unsupported_schema_version() -> None:
    with pytest.raises(ValueError):
        graph_from_dict({"schema_version": 99})
