"""Citing evidence for entities, mechanisms and scale bridges."""

from __future__ import annotations

import pytest

from vitalis.application.model_diff import diff_models
from vitalis.biology.cellular.examples import build_resource_limited_population
from vitalis.domain.evidence import EvidenceRecord, EvidenceStatus, EvidenceType
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.graph.validation import validate_graph
from vitalis.simulation.compiler import validate_model


def record(title: str = "Glycolytic flux in yeast") -> EvidenceRecord:
    return EvidenceRecord(
        evidence_type=EvidenceType.PUBLISHED_RESEARCH,
        title=title,
        source_identifier="doi:10.0000/example",
        supported_claims=["glycolysis yields 2 ATP per glucose"],
    )


def codes(model) -> set[str]:  # type: ignore[no-untyped-def]
    return validate_model(model, default_registry(), Representation.CELL_POPULATION).codes()


def test_cite_evidence_for_binding_bridge_and_entity() -> None:
    model = build_resource_limited_population()
    glycolysis = model.find_binding("glycolysis")
    bridge = next(b for b in model.bridges.values() if b.label == "ATP -> growth rate")
    atp = model.graph.resolve_entity("ATP")
    rec = record()
    model.cite_evidence(glycolysis.id, rec, EvidenceStatus.SUPPORTED)
    model.cite_evidence(bridge.id, rec, EvidenceStatus.PARTIALLY_SUPPORTED)
    model.cite_evidence(atp.id, rec)
    model.cite_evidence(atp.id, rec)  # idempotent
    assert glycolysis.evidence_ids == [rec.id]
    assert glycolysis.evidence_status is EvidenceStatus.SUPPORTED
    updated = model.bridges[bridge.id]
    assert updated.evidence_ids == (rec.id,)
    assert updated.validation_status is EvidenceStatus.PARTIALLY_SUPPORTED
    assert model.graph.get_entity(atp.id).evidence_ids == [rec.id]
    assert len(model.graph.evidence) == 1
    assert sorted(model.evidence_citations(rec.id)) == [
        "bridge 'ATP -> growth rate'",
        "entity 'ATP'",
        "mechanism 'glycolysis'",
    ]
    assert "evidence.missing" not in codes(model)
    copy = type(model).from_document(model.to_document())
    assert copy.content_hash() == model.content_hash()


def test_citing_evidence_shows_in_the_version_diff() -> None:
    old = build_resource_limited_population()
    new = old.next_version()
    bridge = next(b for b in new.bridges.values() if b.label == "ATP -> growth rate")
    new.cite_evidence(bridge.id, record(), EvidenceStatus.SUPPORTED)
    sections = {c.section for c in diff_models(old, new).changes}
    assert {"evidence", "bridge"} <= sections


def test_unknown_target_is_rejected() -> None:
    model = build_resource_limited_population()
    with pytest.raises(KeyError):
        model.cite_evidence(record().id, record())


def test_supported_without_evidence_is_flagged() -> None:
    model = build_resource_limited_population()
    model.find_binding("glycolysis").evidence_status = EvidenceStatus.SUPPORTED
    bridge = next(iter(model.bridges.values()))
    model.bridges[bridge.id] = bridge.model_copy(
        update={"validation_status": EvidenceStatus.CONTRADICTED}
    )
    atp = model.graph.resolve_entity("ATP")
    model.graph.update_entity(atp.id, evidence_status=EvidenceStatus.SUPPORTED)
    assert "evidence.status_without_evidence" in codes(model)
    assert "evidence.status_without_evidence" in validate_graph(model.graph).codes()


def test_bridge_citing_missing_evidence_is_an_error() -> None:
    model = build_resource_limited_population()
    bridge = next(iter(model.bridges.values()))
    model.bridges[bridge.id] = bridge.model_copy(update={"evidence_ids": (record().id,)})
    assert "evidence.missing" in codes(model)
