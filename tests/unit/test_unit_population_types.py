"""Sprint A2 domain types, compiler checks and observables for unit populations."""

from __future__ import annotations

import math

import numpy as np
import pytest
from pydantic import ValidationError
from scipy import stats

from vitalis.application.parsing import parse_intervention
from vitalis.biology.cellular.examples import build_resource_limited_population
from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.biology.units import build_unit_model, constant, lognormal
from vitalis.discovery.metrics import Observable
from vitalis.domain.entities import BiologicalEntity, StateKind, StateVariableSpec
from vitalis.domain.mechanisms import MechanismRegistry, default_registry
from vitalis.domain.mechanisms.library.state_transition import (
    ConstantHazardTransition,
    LogNormalTransition,
)
from vitalis.domain.model import MechanismBinding, ModelDefinition, StateTransition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model, validate_model
from vitalis.simulation.events import Intervention, InterventionOperation, compile_interventions
from vitalis.simulation.factory import compile_for, create_simulation, suggested_representation
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind
from vitalis.simulation.units.compiler import compile_unit_model


def codes(model: ModelDefinition, registry: MechanismRegistry) -> set[str]:
    report, _ = compile_unit_model(model, registry)
    return {i.code for i in report.issues if i.severity.value == "error"}


# -- serialization stays hash-stable ---------------------------------------------------
def test_new_fields_are_omitted_when_unset() -> None:
    assert StateVariableSpec().model_dump(mode="json") == {
        "name": "amount",
        "description": None,
        "unit": None,
        "non_negative": True,
    }
    b = MechanismBinding(mechanism_key="a.b", mechanism_version="1.0.0")
    assert "transition" not in b.model_dump(mode="json")
    iv = Intervention(
        time=Q(1, "s"), target="S", operation=InterventionOperation.ADD, value=Q(1, "uM")
    )
    assert "until" not in iv.model_dump(mode="json")
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1)
    assert "record_sojourns" not in cfg.model_dump(mode="json")


def test_categorical_spec_validation_and_round_trip() -> None:
    spec = StateVariableSpec(name="phase", kind=StateKind.CATEGORICAL, values=("a", "b"))
    assert StateVariableSpec.model_validate(spec.model_dump(mode="json")) == spec
    for bad in (
        {"kind": "categorical", "values": ("a",)},
        {"kind": "categorical", "values": ("a", "a")},
        {"kind": "categorical", "values": ("a", "b"), "unit": "s"},
        {"values": ("a", "b")},
    ):
        with pytest.raises(ValidationError):
            StateVariableSpec(name="phase", **bad)  # type: ignore[arg-type]


def test_hair_model_round_trips_with_same_hash() -> None:
    model = build_hair_cycle(follicles=100)
    again = ModelDefinition.from_document(model.to_document())
    assert again.content_hash() == model.content_hash()
    assert again.find_binding("telogen_exit").transition == StateTransition(
        source="telogen", target="latency", event="shedding"
    )


def test_transition_and_intervention_validation() -> None:
    with pytest.raises(ValidationError):
        StateTransition(source="a", target="a")
    with pytest.raises(ValidationError):
        StateTransition(source="a", target="b", event="Not A Name")
    with pytest.raises(ValidationError):
        Intervention(
            time=Q(5, "day"),
            until=Q(2, "day"),
            target="x.y",
            operation=InterventionOperation.SET,
            value=Q(1, "1"),
        )
    with pytest.raises(ValidationError):
        SolverConfiguration(
            kind=SolverKind.ODE, t_end=1, observation_interval=1, record_sojourns=True
        )


def test_parse_intervention_with_until() -> None:
    iv = parse_intervention("set anagen_exit.hazard_multiplier to 30 at 365 day until 372 day")
    assert iv.until == Q(372, "day")
    assert iv.time == Q(365, "day")
    assert parse_intervention("add S 5 uM at 2 s").until is None


def test_until_is_rejected_by_molecular_and_cell_engines(enzyme_model: ModelDefinition) -> None:
    compiled = compile_model(enzyme_model, default_registry(), Representation.CONCENTRATION)
    iv = Intervention(
        time=Q(1, "s"),
        until=Q(2, "s"),
        target="S",
        operation=InterventionOperation.ADD,
        value=Q(1, "uM"),
    )
    report, _ = compile_interventions(compiled, [iv])
    assert {i.code for i in report.issues} == {"intervention.until_unsupported"}
    cells = compile_for(
        build_resource_limited_population(), default_registry(), Representation.CELL_POPULATION
    )
    cfg = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=1, time_unit="h"
    )
    iv2 = iv.model_copy(update={"target": "Glucose", "value": Q(1, "mM")})
    r = create_simulation(cells, cfg, seed=1, interventions=[iv2]).run()
    assert "intervention.until_unsupported" in {i.code for i in r.validation.issues}


# -- mechanism mathematics --------------------------------------------------------------
def test_lognormal_hazard_matches_scipy() -> None:
    m = LogNormalTransition.__new__(LogNormalTransition)
    p = {"mean": 10.0, "sd": 12.0}
    s2 = math.log1p(1.44)
    ref = stats.lognorm(math.sqrt(s2), scale=math.exp(math.log(10) - s2 / 2))
    assert math.isclose(ref.mean(), 10, rel_tol=1e-12)
    assert math.isclose(ref.std(), 12, rel_tol=1e-12)
    a = np.array([0.01, 0.5, 3.0, 10.0, 50.0, 500.0])
    assert np.allclose(m.cumulative_hazard(a, p), -ref.logsf(a), rtol=1e-12)
    assert np.allclose(m.hazard(a, p), ref.pdf(a) / ref.sf(a), rtol=1e-10)
    assert np.allclose(m.age_at(m.cumulative_hazard(a, p), p), a, rtol=1e-10)
    assert m.cumulative_hazard(np.array([0.0]), p)[0] == 0.0
    k = {**p, "hazard_multiplier": 2.0}
    assert np.allclose(m.cumulative_hazard(a, k), -2 * ref.logsf(a), rtol=1e-12)
    assert np.all(np.isinf(m.age_at(np.array([0.5]), {**p, "hazard_multiplier": 0.0})))


def test_constant_hazard() -> None:
    m = ConstantHazardTransition.__new__(ConstantHazardTransition)
    p = {"rate": 0.25}
    assert np.allclose(m.cumulative_hazard(np.array([4.0]), p), [1.0])
    assert np.allclose(m.age_at(np.array([1.0]), p), [4.0])
    assert m.mean_duration(p) == 4.0
    assert np.isinf(m.age_at(np.array([1.0]), {"rate": 0.0})[0])


# -- compiler ----------------------------------------------------------------------------
def test_hair_model_compiles_and_suggests_unit_population(registry: MechanismRegistry) -> None:
    model = build_hair_cycle(follicles=100)
    assert suggested_representation(model) is Representation.UNIT_POPULATION
    assert validate_model(model, registry, Representation.UNIT_POPULATION).is_valid
    compiled = compile_for(model, registry, Representation.UNIT_POPULATION)
    assert compiled.states == ("anagen", "catagen", "telogen", "latency")
    assert compiled.events == ("shedding",)
    with pytest.raises(ValueError):
        compile_model(model, registry, Representation.UNIT_POPULATION)
    assert not validate_model(model, registry, Representation.CONCENTRATION).is_valid


def test_compiler_rejects_bad_structure(registry: MechanismRegistry) -> None:
    good = [lognormal("x", "A", "B", Q(1, "day"), Q(1, "day"))]
    bad_state = build_unit_model(
        "m",
        ["A", "B"],
        [lognormal("x", "A", "Z", Q(1, "day"), Q(1, "day"))],
        units=3,
        initial_state="A",
    )
    assert "transition.unknown_state" in codes(bad_state, registry)
    two_exits = build_unit_model(
        "m",
        ["A", "B"],
        [*good, constant("y", "A", "B", Q(1, "1/day")), constant("z", "B", "A", Q(1, "1/day"))],
        units=3,
    )
    assert "population.stationary_unsupported" in codes(two_exits, registry)
    no_cycle = build_unit_model("m", ["A", "B"], good, units=3)
    assert "population.stationary_unsupported" in codes(no_cycle, registry)
    bad_initial = build_unit_model("m", ["A", "B"], good, units=3, initial_state="Q")
    assert "population.initial_state" in codes(bad_initial, registry)
    fractional = build_unit_model("m", ["A", "B"], good, units=3, initial_state="A")
    pop = next(e for e in fractional.graph.entities if e.name == "Units")
    fractional.set_initial(pop.id, Q(2.5, "count"), "count")
    assert "initial.population_count" in codes(fractional, registry)
    unit = next(e for e in fractional.graph.entities if e.name == "Unit")
    fractional.set_initial(unit.id, Q(1, "1"), "phase")
    assert "initial.unit_population" in codes(fractional, registry)


def test_transition_field_must_match_execution_type(registry: MechanismRegistry) -> None:
    model = build_unit_model(
        "m",
        ["A", "B"],
        [lognormal("x", "A", "B", Q(1, "day"), Q(1, "day"))],
        units=3,
        initial_state="A",
    )
    b = model.find_binding("x")
    model.bindings[b.id] = b.model_copy(update={"transition": None})
    assert "mechanism.transition_missing" in codes(model, registry)


def test_transition_on_a_flux_mechanism_is_rejected(
    enzyme_model: ModelDefinition, registry: MechanismRegistry
) -> None:
    b = enzyme_model.find_binding("catalysis")
    enzyme_model.bindings[b.id] = b.model_copy(
        update={"transition": StateTransition(source="a", target="b")}
    )
    report = validate_model(enzyme_model, registry, Representation.CONCENTRATION)
    assert "mechanism.transition_unexpected" in {i.code for i in report.issues}


def test_unit_needs_one_categorical_variable(registry: MechanismRegistry) -> None:
    model = build_unit_model(
        "m",
        ["A", "B"],
        [lognormal("x", "A", "B", Q(1, "day"), Q(1, "day"))],
        units=3,
        initial_state="A",
    )
    unit = next(e for e in model.graph.entities if e.name == "Unit")
    unit.state_schema = {"size": StateVariableSpec(name="size", unit="mm")}
    assert "population.unit_state" in codes(model, registry)


def test_cell_model_is_not_a_unit_population(registry: MechanismRegistry) -> None:
    model = build_resource_limited_population()
    assert suggested_representation(model) is Representation.CELL_POPULATION
    # its cell type is a possible unit, but it has no categorical state
    assert "population.unit_state" in codes(model, registry)
    extra = BiologicalEntity(entity_type="molecule", name="X")
    assert suggested_representation(ModelDefinition("x")) is Representation.CONCENTRATION
    assert extra.state_schema["amount"].kind is StateKind.CONTINUOUS


# -- observables ----------------------------------------------------------------------------
def test_unit_population_observables() -> None:
    model = build_hair_cycle(follicles=2000)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=24, observation_interval=1, time_unit="month"
    )
    r = create_simulation(compiled, cfg, seed=4).run()
    shares = [
        Observable.parse(f"fraction:Scalp follicles.{p}").evaluate(r)
        for p in ("anagen", "catagen", "telogen", "latency")
    ]
    assert math.isclose(sum(shares), 1.0, rel_tol=1e-12)
    rate = Observable.parse("rate:Scalp follicles.shedding (cumulative)")
    assert rate.unit(r) == "count/month"
    assert rate.evaluate(r) == r.final("Scalp follicles.shedding (cumulative)") / 24
    peak = Observable.parse("peak_rate_time:Scalp follicles.shedding (cumulative)")
    assert 0 < peak.evaluate(r) < 24
    back = Observable.parse("return_to:Scalp follicles.anagen")
    assert back.fraction == 0.1 and str(back) == "return_to(0.1):Scalp follicles.anagen"
    with pytest.raises(ValueError):
        Observable.parse("return_to(2):x")
