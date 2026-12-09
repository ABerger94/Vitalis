import numpy as np
import pytest

from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.domain.validation import ModelValidationError
from vitalis.simulation.compiler import compile_model, validate_model

C = Representation.CONCENTRATION


def _codes(model, registry, rep=C) -> set[str]:  # type: ignore[no-untyped-def]
    return validate_model(model, registry, rep).codes()


def test_enzyme_model_compiles_with_two_conservation_laws(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, C)
    assert [v.name for v in compiled.variables] == ["E", "ES", "P", "S"]
    assert compiled.stoichiometry.shape == (4, 3)
    assert compiled.conservation_laws.shape == (2, 4)
    # E + ES and S + ES + P must lie in the span of the computed laws.
    for law in (np.array([1, 1, 0, 0]), np.array([0, 1, 1, 1])):
        coeffs, *_ = np.linalg.lstsq(compiled.conservation_laws.T, law, rcond=None)
        assert np.allclose(compiled.conservation_laws.T @ coeffs, law)
    assert np.allclose(compiled.y0, [1e-3, 0, 0, 0.1])  # SI mol/m^3
    assert {mv.binding_ref for mv in compiled.mechanism_versions} == {
        "binding",
        "unbinding",
        "catalysis",
    }


def test_rate_law_dimensional_analysis(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    ok = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "uM")},
        [("dimerize", [("A", 2)], [("B", 1)], Q(1e3, "1/(M*s)"))],
    )
    assert validate_model(ok, registry, C).is_valid
    wrong = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "uM")}, [("dimerize", [("A", 2)], [("B", 1)], Q(1, "1/s"))]
    )
    assert "units.inconsistent_rate_law" in _codes(wrong, registry)


def test_mixed_species_dimensions_are_rejected(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "mol/m^3")}, [("r", [("A", 1)], [("B", 1)], Q(1, "1/s"))]
    )
    assert validate_model(model, registry, C).is_valid  # same dimensions, different units: OK
    with pytest.raises(ModelValidationError):
        bad = reaction_model(
            {"A": Q(1, "uM"), "B": Q(0, "molecules")}, [("r", [("A", 1)], [("B", 1)], Q(1, "1/s"))]
        )
        compile_model(bad, registry, C)


def test_missing_initial_condition(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "uM")}, [("r", [("A", 1)], [("B", 1)], Q(1, "1/s"))]
    )
    model.initial_conditions = model.initial_conditions[:1]
    assert "initial.missing" in _codes(model, registry)


def test_representation_mismatch(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "uM")}, [("r", [("A", 1)], [("B", 1)], Q(1, "1/s"))]
    )
    assert "units.representation_mismatch" in _codes(model, registry, Representation.COUNT)


def test_structural_binding_errors(registry) -> None:  # type: ignore[no-untyped-def]
    model = ModelDefinition("bad")
    a = model.graph.add_entity(BiologicalEntity(entity_type="molecule", name="A"))
    cell = model.graph.add_entity(BiologicalEntity(entity_type="cell", name="cell"))
    model.add_binding(
        MechanismBinding(label="ghost", mechanism_key="x.y", mechanism_version="1.0.0")
    )
    model.add_binding(
        MechanismBinding(
            label="wrong_type",
            mechanism_key="vitalis.kinetics.mass_action",
            mechanism_version="1.0.0",
            ports={"reactants": [PortBinding(entity_id=cell.id)], "catalysts": []},
            parameters={"k": Q(1, "1/s")},
        )
    )
    mm = MechanismBinding(
        label="mm",
        mechanism_key="vitalis.kinetics.michaelis_menten",
        mechanism_version="1.0.0",
        ports={"substrate": [PortBinding(entity_id=a.id)]},
        parameters={"kcat": Q(1, "1/s"), "Km": Q(1, "uM")},
    )
    model.add_binding(mm)
    codes = _codes(model, registry)
    assert {
        "mechanism.not_registered",
        "mechanism.port_entity_type",
        "mechanism.port_unknown",
        "mechanism.port_cardinality",
    } <= codes


def test_parameter_errors(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(1, "uM"), "B": Q(0, "uM")}, [("r", [("A", 1)], [("B", 1)], Q(-1, "1/s"))]
    )
    assert "mechanism.parameter_negative" in _codes(model, registry)
    model.find_binding("r").parameters = {"k": Q(1, "1/s"), "kk": Q(1, "1/s")}
    assert "mechanism.parameter_unknown" in _codes(model, registry)
    model.find_binding("r").parameters = {}
    assert "mechanism.parameter_missing" in _codes(model, registry)


def test_michaelis_menten_has_no_count_representation(registry) -> None:  # type: ignore[no-untyped-def]
    model = ModelDefinition("mm")
    s, p, e = (
        model.graph.add_entity(BiologicalEntity(entity_type=t, name=n))
        for n, t in [("S", "metabolite"), ("P", "metabolite"), ("E", "protein")]
    )
    model.add_binding(
        MechanismBinding(
            label="mm",
            mechanism_key="vitalis.kinetics.michaelis_menten",
            mechanism_version="1.0.0",
            ports={
                k: [PortBinding(entity_id=x.id)]
                for k, x in [("substrate", s), ("product", p), ("enzyme", e)]
            },
            parameters={"kcat": Q(1, "1/s"), "Km": Q(5, "uM")},
        )
    )
    for x, v in ((s, 10), (p, 0), (e, 1)):
        model.set_initial(x.id, Q(v, "molecules"))
    assert "mechanism.representation_unsupported" in _codes(model, registry, Representation.COUNT)
    for x, v in ((s, 10), (p, 0), (e, 1)):
        model.set_initial(x.id, Q(v, "uM"))
    assert validate_model(model, registry, C).is_valid
    model.find_binding("mm").parameters["Km"] = Q(5, "1/s")
    assert "units.inconsistent_rate_law" in _codes(model, registry)
    model.find_binding("mm").parameters["Km"] = Q(0, "uM")  # rate would be 0/0 at S = 0
    assert "mechanism.parameter_out_of_bounds" in _codes(model, registry)


def test_overrides(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(
        enzyme_model,
        registry,
        C,
        parameter_overrides={"catalysis.k": Q(20, "1/s")},
        initial_overrides={"S": Q(50, "uM")},
    )
    cat = next(m for m in compiled.mechanisms if m.setup.binding_ref == "catalysis")
    assert cat.params["k"] == 20
    assert compiled.y0[compiled.index("S")] == pytest.approx(0.05)
    assert compiled.overrides["parameters"]["catalysis.k"]["value"] == 20
    with pytest.raises(ModelValidationError, match=r"override\.unknown_binding"):
        compile_model(enzyme_model, registry, C, parameter_overrides={"nope.k": Q(1, "1/s")})
    with pytest.raises(ModelValidationError, match=r"override\.unknown_entity"):
        compile_model(enzyme_model, registry, C, initial_overrides={"Q": Q(1, "uM")})


def test_relationship_mechanism_reference_must_exist(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    binding = enzyme_model.find_binding("catalysis")
    del enzyme_model.bindings[binding.id]
    assert "relationship.missing_mechanism" in _codes(enzyme_model, registry)


def test_unvalidated_bindings_are_flagged(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model({"A": Q(1, "uM")}, [("decay", [("A", 1)], [], Q(1, "1/s"))])
    assert "mechanism.unsupported_by_evidence" in _codes(model, registry)


def test_model_document_round_trip(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    doc = enzyme_model.to_document()
    again = ModelDefinition.from_document(doc)
    assert again.content_hash() == enzyme_model.content_hash()
    assert again.to_document() == doc
    with pytest.raises(ValueError):
        ModelDefinition.from_document({**doc, "format": "other"})


def test_mass_action_execute_is_explicit_step(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(1, "mol/m^3"), "B": Q(0, "mol/m^3")}, [("r", [("A", 1)], [("B", 1)], Q(2, "1/s"))]
    )
    compiled = compile_model(model, registry, C)
    result = compiled.mechanisms[0].execute(compiled.y0, 0.01)
    assert result.flux == pytest.approx(2.0)
    assert result.deltas == {
        compiled.index("A"): pytest.approx(-0.02),
        compiled.index("B"): pytest.approx(0.02),
    }


def test_initial_override_of_an_unknown_variable_is_rejected(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    """A typo in an experiment condition must not silently run the unmodified model."""
    with pytest.raises(ModelValidationError, match=r"override\.unknown_variable"):
        compile_model(enzyme_model, registry, C, initial_overrides={"S:concentration": Q(1, "uM")})
