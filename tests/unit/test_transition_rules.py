"""Milestone A4: transition rules (decision D7), per-unit initial distributions and
sensitivity on initial values."""

from __future__ import annotations

import numpy as np
import pytest

from vitalis.biology.hair.diseases.aga import build_aga, evidence
from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
from vitalis.discovery.sensitivity import initial_values, model_parameters
from vitalis.domain.entities import StateKind, StateVariableSpec
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.contract import ExecutionType
from vitalis.domain.mechanisms.library.transition_rule import (
    TRANSITION_RULE_MECHANISMS,
    AndrogenConversion,
    Miniaturization,
    PapillaResponse,
    ReceptorActivation,
)
from vitalis.domain.model import InitialCondition, InitialDistribution, ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.domain.validation import ModelValidationError
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.units.compiler import compile_unit_model


def errors(model: ModelDefinition) -> set[str]:
    report, _ = compile_unit_model(model, default_registry())
    return {i.code for i in report.errors}


def _apply(cls: type, values: dict[str, np.ndarray], p: dict[str, float]) -> dict[str, np.ndarray]:
    return object.__new__(cls).apply(values, p)  # type: ignore[no-any-return]


def test_rule_mechanisms_are_registered_with_their_contracts() -> None:
    reg = default_registry()
    for cls in TRANSITION_RULE_MECHANISMS:
        c = cls.contract
        assert c.execution_type is ExecutionType.TRANSITION_RULE
        assert Representation.UNIT_POPULATION in c.supported_representations
        assert reg.get(c.key, c.version).contract.content_hash == c.content_hash
        assert all(p.unit == "1" for p in c.parameters)


def test_rule_formulas() -> None:
    one, two = np.ones(2), np.array([1.0, 2.0])
    assert np.allclose(
        _apply(AndrogenConversion, {"enzyme": two, "substrate": 3 * one}, {"k": 0.5})["product"],
        [1.5, 3.0],
    )
    act = _apply(ReceptorActivation, {"ligand": two, "receptor": 2 * one}, {"K": 1.0, "n": 2.0})
    assert np.allclose(act["activation"], [1.0, 1.6])
    g = _apply(
        PapillaResponse,
        {"activation": np.array([0.0, 1.0])},
        {"wnt": 1.0, "inhibitory_tone": 1.0, "dkk1_gain": 1.0, "tgfb_gain": 1.0},
    )
    assert np.allclose(g["growth_signal"], [0.5, 0.5 / 2.5])
    # more activation, less growth; more Wnt, more growth
    a = np.linspace(0, 3, 7)
    base = {"wnt": 1.0, "inhibitory_tone": 1.0, "dkk1_gain": 1.0, "tgfb_gain": 1.0}
    g1 = _apply(PapillaResponse, {"activation": a}, base)["growth_signal"]
    assert np.all(np.diff(g1) < 0)
    g2 = _apply(PapillaResponse, {"activation": a}, {**base, "wnt": 2.0})["growth_signal"]
    assert np.all(g2 > g1)
    out = _apply(
        Miniaturization,
        {"growth_signal": np.array([0.25, 1.0]), "size": one, "shaft": one, "anagen": one},
        {"setpoint": 0.5, "size_gain": 1.0, "anagen_gain": 2.0},
    )
    assert np.allclose(out["size"], [0.5, 2.0]) and np.allclose(out["shaft"], [0.5, 2.0])
    assert np.allclose(out["anagen"], [0.25, 4.0])
    only = _apply(
        Miniaturization,
        {"growth_signal": np.array([0.25]), "size": np.ones(1)},
        {"setpoint": 0.5, "size_gain": 1.0, "anagen_gain": 1.0},
    )
    assert set(only) == {"size"}


def test_rule_ports_need_continuous_dimensionless_variables() -> None:
    model = build_aga(follicles=10)
    dp = model.graph.resolve_entity("Dermal papilla")
    spec = dp.state_schema["dht"]
    model.graph.update_entity(
        dp.id, state_schema={**dp.state_schema, "dht": spec.model_copy(update={"unit": "nM"})}
    )
    model.set_initial(dp.id, Q(0, "nM"), "dht")
    assert "units.incompatible" in errors(model)
    model = build_aga(follicles=10)
    dp = model.graph.resolve_entity("Dermal papilla")
    count = StateVariableSpec(name="dht", kind=StateKind.COUNT, unit="1")
    model.graph.update_entity(dp.id, state_schema={**dp.state_schema, "dht": count})
    assert "rule.output_kind" in errors(model)


def test_distribution_serialization_and_overrides() -> None:
    ic = InitialCondition(entity_id=build_aga(follicles=5).graph.entities[0].id, value=Q(1, "1"))
    assert "distribution" not in ic.model_dump()
    with_d = ic.model_copy(update={"distribution": InitialDistribution(cv=0.3)})
    dumped = with_d.model_dump(mode="json")
    assert dumped["distribution"] == {"kind": "lognormal", "cv": 0.3}
    assert InitialCondition.model_validate(dumped) == with_d
    # the model document round-trips the distributions
    model = build_aga(follicles=5)
    again = ModelDefinition.from_document(model.to_document())
    spread = {ic.variable: ic.distribution for ic in again.initial_conditions if ic.distribution}
    assert spread == {"srd5a": InitialDistribution(cv=0.2), "receptor": InitialDistribution(cv=0.2)}
    # an initial override changes the mean and keeps the spread
    report, compiled = compile_unit_model(
        model, default_registry(), initial_overrides={"Dermal papilla:receptor": Q(2, "1")}
    )
    assert compiled is not None, report.issues
    var = next(v for v in compiled.variables if v.label == "Dermal papilla.receptor")
    assert var.initial_si == 2.0 and var.cv == 0.2


def test_molecular_models_reject_distributions() -> None:
    model = build_enzyme_kinetics_model()
    first = model.initial_conditions[0]
    model.set_initial(
        first.entity_id, first.value, first.variable, distribution=InitialDistribution(cv=0.1)
    )
    with pytest.raises(ModelValidationError, match=r"initial\.distribution_unsupported"):
        compile_model(model, default_registry(), Representation.CONCENTRATION)


def test_sensitivity_targets_include_initial_values() -> None:
    model = build_aga(follicles=5)
    init = initial_values(model)
    assert init["Systemic circulation:testosterone"] == Q(1, "1")
    assert init["Dermal papilla:receptor"] == Q(1.5, "1")
    assert "Dermal papilla:receptor" not in model_parameters(model)
    assert "miniaturization.setpoint" in model_parameters(model)


def test_evidence_records_are_verified_and_carry_context() -> None:
    recs = evidence()
    assert len(recs) == 7
    for rec in recs.values():
        assert rec.verification is not None and rec.verification.doi
        assert rec.verification.verified_by.startswith("AI assistant (bibliographic")
        assert rec.context is not None and rec.context.species
        assert rec.limitations[0].startswith("Abstract read only")


@pytest.mark.parametrize("cv", [0.0, -0.1])
def test_distribution_needs_a_positive_cv(cv: float) -> None:
    with pytest.raises(ValueError):
        InitialDistribution(cv=cv)
