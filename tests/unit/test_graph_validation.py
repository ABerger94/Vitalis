from uuid import uuid4

from vitalis.domain.entities import BiologicalEntity, Property
from vitalis.graph import LivingSystemsGraph
from vitalis.graph.serialization import graph_from_dict, graph_to_dict
from vitalis.graph.validation import validate_graph


def _g(*specs: tuple[str, str]) -> tuple[LivingSystemsGraph, list[BiologicalEntity]]:
    g = LivingSystemsGraph()
    return g, [g.add_entity(BiologicalEntity(entity_type=t, name=n)) for n, t in specs]


def test_valid_graph() -> None:
    g, (gene, prot) = _g(("g", "gene"), ("p", "protein"))
    g.connect(gene, "encodes", prot)
    assert validate_graph(g).is_valid


def test_unknown_entity_type_and_scale() -> None:
    g, _ = _g(("x", "quark"))
    report = validate_graph(g)
    assert {"entity.unknown_type", "entity.unknown_scale"} <= report.codes()


def test_relationship_type_constraints() -> None:
    g, (met, rxn) = _g(("glucose", "metabolite"), ("rxn", "reaction"))
    g.connect(met, "catalyzes", rxn)  # metabolites are not catalysts
    assert "relationship.invalid_source_type" in validate_graph(g).codes()


def test_containment_must_respect_scale() -> None:
    g, (cell, mol) = _g(("cell", "cell"), ("atp", "molecule"))
    g.connect(mol, "contains", cell)
    assert "relationship.invalid_scale" in validate_graph(g).codes()


def test_feedback_loops_are_information_not_errors() -> None:
    g, (a, b) = _g(("a", "protein"), ("b", "protein"))
    g.connect(a, "activates", b)
    g.connect(b, "inhibits", a)
    report = validate_graph(g)
    assert report.is_valid
    assert "graph.feedback_loop" in report.codes()


def test_containment_cycle_is_an_error() -> None:
    g, (c1, c2) = _g(("c1", "cell"), ("c2", "cell"))
    g.connect(c1, "contains", c2)
    g.connect(c2, "contains", c1)
    assert "graph.containment_cycle" in validate_graph(g).codes()


def test_missing_references_detected_in_loaded_documents() -> None:
    g, (a, b) = _g(("a", "protein"), ("b", "protein"))
    g.connect(a, "binds", b)
    doc = graph_to_dict(g)
    doc["entities"] = [e for e in doc["entities"] if e["name"] != "b"]
    loaded = graph_from_dict(doc, strict=False)
    assert "relationship.missing_reference" in validate_graph(loaded).codes()


def test_missing_evidence_and_invalid_properties() -> None:
    g = LivingSystemsGraph()
    g.add_entity(
        BiologicalEntity(
            entity_type="cell",
            name="c",
            evidence_ids=[uuid4()],
            properties={
                "phase": Property(value="Q", allowed_values=["G1", "S", "G2", "M"]),
                "volume": Property(value=-1.0, unit="fL", valid_range=(0, None)),
            },
        )
    )
    codes = validate_graph(g).codes()
    assert {
        "evidence.missing",
        "entity.property_invalid_state",
        "entity.property_out_of_range",
    } <= codes


def test_directional_type_cannot_be_undirected() -> None:
    g, (a, b) = _g(("a", "gene"), ("b", "protein"))
    g.connect(a, "encodes", b, direction="undirected")
    assert "relationship.invalid_direction" in validate_graph(g).codes()


def test_unknown_relationship_type_is_a_warning() -> None:
    g, (a, b) = _g(("a", "protein"), ("b", "protein"))
    g.connect(a, "phosphorylates", b)
    report = validate_graph(g)
    assert report.is_valid and "relationship.unknown_type" in report.codes()
