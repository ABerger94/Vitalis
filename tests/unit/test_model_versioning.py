"""Model versioning: next_version lineage, diffs, and hash stability."""

import pytest

from vitalis.application.model_diff import diff_models
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.units import Q


def test_next_version_records_lineage_and_is_independent(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    v1_hash = enzyme_model.content_hash()
    v2 = enzyme_model.next_version()
    assert v2.version == enzyme_model.version + 1 and v2.id == enzyme_model.id
    assert v2.derived_from == {"version": enzyme_model.version, "content_hash": v1_hash}
    v2.graph.add_entity(BiologicalEntity(entity_type=EntityType.MOLECULE, name="I"))
    assert enzyme_model.content_hash() == v1_hash  # deep copy: v1 untouched
    assert enzyme_model.graph.find_entities(name="I") == []


def test_v1_document_has_no_lineage_key(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    # Keeps content hashes of models saved before lineage existed unchanged.
    assert "derived_from" not in enzyme_model.to_document()


def test_diff_reports_parameter_entity_and_initial_changes(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    v2 = enzyme_model.next_version()
    b = v2.find_binding("catalysis")
    v2.bindings[b.id] = b.model_copy(update={"parameters": {**b.parameters, "k": Q(20, "1/s")}})
    inhibitor = v2.graph.add_entity(BiologicalEntity(entity_type=EntityType.MOLECULE, name="I"))
    v2.set_initial(inhibitor.id, Q(1, "uM"))
    v2.set_initial(v2.graph.entity_by_name("S").id, Q(50, "uM"))

    diff = diff_models(enzyme_model, v2)
    assert not diff.is_empty
    text = str(diff)
    assert "~ binding 'catalysis'" in text and "10.0 -> 20.0" in text
    kinds = {(c.kind, c.section) for c in diff.changes}
    assert ("added", "entity") in kinds
    assert ("added", "initial_condition") in kinds
    assert ("changed", "initial_condition") in kinds
    assert diff_models(enzyme_model, enzyme_model.copy()).is_empty


@pytest.mark.integration
def test_project_versions_are_immutable(tmp_path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    from vitalis.application.projects import ImmutableRecordError, Project

    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        v2 = enzyme_model.next_version()
        v2.description = "edited"
        project.save_model(v2)
        assert project.list_model_versions(enzyme_model.id) == [1, 2]
        assert project.load_model(enzyme_model.id).version == 2
        changes = project.diff_model_versions(enzyme_model.id, 1, 2).changes
        assert any("description" in str(c) for c in changes)
        enzyme_model.description = "sneaky edit"
        with pytest.raises(ImmutableRecordError):
            project.save_model(enzyme_model)
