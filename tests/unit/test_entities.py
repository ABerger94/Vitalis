import pytest
from pydantic import ValidationError

from vitalis.domain.entities import BiologicalEntity, EntityType, Property
from vitalis.domain.relationships import BiologicalRelationship, Direction
from vitalis.domain.scales import DEFAULT_SCALES, ScaleRegistry


def test_entity_defaults_scale_and_state_schema() -> None:
    protein = BiologicalEntity(entity_type=EntityType.PROTEIN, name="p53")
    assert protein.biological_scale == "molecular"
    assert "amount" in protein.state_schema
    cell = BiologicalEntity(entity_type=EntityType.CELL, name="cell")
    assert cell.biological_scale == "cellular"
    assert cell.state_schema == {}


def test_entity_rejects_unknown_fields_and_bad_units() -> None:
    with pytest.raises(ValidationError):
        BiologicalEntity(entity_type="protein", name="x", colour="red")  # type: ignore[call-arg]
    with pytest.raises(ValidationError):
        Property(value=1.0, unit="furlongs")
    with pytest.raises(ValidationError):
        BiologicalEntity(entity_type="protein", name="")


def test_relationship_direction_defaults_from_semantics() -> None:
    a = BiologicalEntity(entity_type="protein", name="a")
    b = BiologicalEntity(entity_type="protein", name="b")
    binds = BiologicalRelationship(
        source_entity_id=a.id, target_entity_id=b.id, relationship_type="binds"
    )
    inhibits = BiologicalRelationship(
        source_entity_id=a.id, target_entity_id=b.id, relationship_type="inhibits"
    )
    assert binds.direction is Direction.UNDIRECTED
    assert inhibits.direction is Direction.DIRECTED
    with pytest.raises(ValidationError):
        BiologicalRelationship(
            source_entity_id=a.id, target_entity_id=b.id, relationship_type="binds", confidence=1.5
        )


def test_scales_are_ordered_and_extensible() -> None:
    assert DEFAULT_SCALES.rank("molecular") < DEFAULT_SCALES.rank("cellular")
    assert DEFAULT_SCALES.rank("population") < DEFAULT_SCALES.rank("ecosystem")
    registry = ScaleRegistry()
    registry.register("microbiome", 6.5)
    assert registry.names().index("microbiome") == registry.names().index("population") + 1
    with pytest.raises(ValueError):
        registry.register("cellular", 99)
