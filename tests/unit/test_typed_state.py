"""Milestone A3: typed state, transition updates, compartments and their compiler checks."""

from __future__ import annotations

import numpy as np
import pytest
from pydantic import ValidationError

from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.biology.hair.ontology import (
    CELL_POPULATIONS,
    COMPARTMENTS,
    add_anatomy,
    add_structural_state,
)
from vitalis.biology.units import (
    ENVIRONMENT,
    LOGNORMAL,
    BridgeSpec,
    CompartmentSpec,
    TransitionSpec,
    UpdateSpec,
    VariableSpec,
    build_unit_model,
    fixed,
    lognormal,
    threshold,
)
from vitalis.domain.bridges import BridgeMapping, MappingKind
from vitalis.domain.entities import StateKind, StateVariableSpec
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.library.state_transition import (
    BridgeableLogNormalTransition,
    ConstantHazardTransition,
    LogNormalTransition,
)
from vitalis.domain.model import ModelDefinition, StateTransition, StateUpdate
from vitalis.domain.units import Q
from vitalis.simulation.units.compiler import compile_unit_model


def errors(model: ModelDefinition, **overrides: object) -> set[str]:
    report, _ = compile_unit_model(model, default_registry(), **overrides)  # type: ignore[arg-type]
    return {i.code for i in report.issues if i.severity.value == "error"}


SIZE = StateVariableSpec(name="size", unit="1", valid_range=(0.0, 2.0))
LINEAR = BridgeMapping(
    kind=MappingKind.LINEAR, parameters={"intercept": Q(0, "day"), "slope": Q(10, "day")}
)


def cycle_model(
    *,
    transitions: list[TransitionSpec] | None = None,
    variables: list[VariableSpec] | None = None,
    bridges: list[BridgeSpec] | None = None,
    compartments: list[CompartmentSpec] | None = None,
    initial_state: str = "a",
) -> ModelDefinition:
    return build_unit_model(
        "typed",
        ["a", "b"],
        transitions
        or [
            lognormal("a_exit", "a", "b", Q(10, "day"), Q(3, "day")),
            lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
        ],
        units=10,
        initial_state=initial_state,
        variables=variables if variables is not None else [VariableSpec("Unit", SIZE, Q(1, "1"))],
        bridges=bridges or [],
        compartments=compartments or [],
    )


# -- domain types ------------------------------------------------------------------------------
def test_new_fields_are_omitted_when_unset() -> None:
    assert "valid_range" not in StateVariableSpec().model_dump()
    assert "evidence_ids" not in StateVariableSpec().model_dump()
    assert "updates" not in StateTransition(source="a", target="b").model_dump()
    spec = StateVariableSpec(name="n", kind=StateKind.COUNT, valid_range=(0, 10))
    assert spec.model_dump(mode="json")["kind"] == "count"
    assert StateVariableSpec.model_validate(spec.model_dump(mode="json")) == spec


def test_pre_a3_contract_hashes_are_unchanged() -> None:
    assert LogNormalTransition.contract.content_hash == (
        "6250c92e71c6c1756520d4fd0e3c2b0f77e928f8d79bbf570e77a2afc121a8c0"
    )
    assert ConstantHazardTransition.contract.content_hash == (
        "3288e753310437c6fa9d10cfcaa66b71fef8b27f07195742d36a5504641fbad6"
    )
    bridgeable = BridgeableLogNormalTransition.contract
    assert bridgeable.version == "1.1.0"
    assert all(p.bridgeable for p in bridgeable.parameters)
    assert default_registry().versions(LOGNORMAL[0]) == ["1.0.0", "1.1.0"]


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": StateKind.COUNT, "unit": "um"},
        {"kind": StateKind.BOOLEAN, "valid_range": (0, 1)},
        {"valid_range": (2.0, 1.0)},
        {"kind": StateKind.CATEGORICAL, "values": ("a", "b"), "valid_range": (0, 1)},
    ],
)
def test_invalid_variable_specs_are_rejected(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValidationError):
        StateVariableSpec(name="x", **kwargs)  # type: ignore[arg-type]


def test_update_rules() -> None:
    eid = Q(1, "1")  # placeholder value
    with pytest.raises(ValidationError):
        StateUpdate(
            name="x",
            entity_id="00000000-0000-0000-0000-000000000001",  # type: ignore[arg-type]
            variable="v",
            operation="multiply",
            value=Q(2, "um"),
        )
    up = StateUpdate(
        name="x",
        entity_id="00000000-0000-0000-0000-000000000001",  # type: ignore[arg-type]
        variable="v",
        operation="add",
        value=eid,
    )
    with pytest.raises(ValidationError):
        StateTransition(source="a", target="b", updates=(up, up))


# -- compiler ----------------------------------------------------------------------------------
def test_unit_and_compartment_variables_need_initial_values_in_range() -> None:
    model = cycle_model(
        compartments=[CompartmentSpec("Core", "Unit")],
        variables=[
            VariableSpec("Unit", SIZE, Q(1, "1")),
            VariableSpec(
                "Core", StateVariableSpec(name="n", kind=StateKind.COUNT, unit="1"), Q(2, "1")
            ),
        ],
    )
    report, compiled = compile_unit_model(model, default_registry())
    assert compiled is not None, report.issues
    assert [v.label for v in compiled.variables] == ["Unit.size", "Core.n"]
    assert compiled.variables[0].upper_si == 2.0 and compiled.variables[0].lower_si == 0.0
    assert errors(cycle_model(variables=[VariableSpec("Unit", SIZE, Q(3, "1"))])) == {
        "initial.out_of_range"
    }
    count = StateVariableSpec(name="n", kind=StateKind.COUNT)
    assert "initial.kind" in errors(
        cycle_model(variables=[VariableSpec("Unit", count, Q(1.5, "1"))])
    )
    model = cycle_model()
    model.initial_conditions = [ic for ic in model.initial_conditions if ic.variable != "size"]
    assert "initial.missing" in errors(model)


def test_update_checks() -> None:
    def with_update(op: str, value: object, variable: str = "size") -> ModelDefinition:
        return cycle_model(
            transitions=[
                TransitionSpec(
                    "a_exit",
                    "a",
                    "b",
                    LOGNORMAL,
                    {"mean": Q(10, "day"), "sd": Q(3, "day")},
                    updates=(UpdateSpec("change", "Unit", variable, op, value),),  # type: ignore[arg-type]
                ),
                lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
            ]
        )

    assert errors(with_update("multiply", Q(0.5, "1"))) == set()
    assert errors(with_update("add", Q(1, "day"))) == {"transition.update_value"}
    assert errors(with_update("set", Q(1, "1"), variable="missing")) == {"transition.update_target"}
    # overrides address updates by '<binding>.<update name>'
    report, compiled = compile_unit_model(
        with_update("multiply", Q(0.5, "1")),
        default_registry(),
        parameter_overrides={"a_exit.change": Q(0.25, "1")},
    )
    assert compiled is not None, report.issues
    assert compiled.transitions[0].updates[0].value_si == 0.25


def test_bridge_checks() -> None:
    def bridged(version: str, *, shared: bool = False) -> ModelDefinition:
        return cycle_model(
            transitions=[
                TransitionSpec("a_exit", "a", "b", (LOGNORMAL[0], version), {"sd": Q(3, "day")}),
                lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
            ],
            bridges=[BridgeSpec("size_mean", ("Unit", "size"), ("a_exit", "mean"), LINEAR, shared)],
        )

    report, compiled = compile_unit_model(bridged("1.1.0"), default_registry())
    assert compiled is not None, report.issues
    assert compiled.transitions[0].mechanism.params["mean"] == pytest.approx(10 * 86400)
    assert "bridge.target_not_bridgeable" in errors(bridged("1.0.0"))
    assert "bridge.aggregation" in errors(bridged("1.1.0", shared=True))
    report, compiled = compile_unit_model(
        bridged("1.1.0"),
        default_registry(),
        parameter_overrides={"size_mean.slope": Q(20, "day")},
    )
    assert compiled is not None
    assert compiled.transitions[0].mechanism.params["mean"] == pytest.approx(20 * 86400)


def test_fixed_and_threshold_checks() -> None:
    competing = cycle_model(
        transitions=[
            fixed("a_exit", "a", "b", Q(1, "day")),
            lognormal("a_other", "a", "b", Q(5, "day"), Q(2, "day")),
            lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
        ]
    )
    assert "transition.exclusive" in errors(competing)

    def with_threshold(value: object, watch: tuple[str, str] = ("Unit", "size")) -> ModelDefinition:
        return cycle_model(
            transitions=[
                lognormal("a_exit", "a", "b", Q(10, "day"), Q(3, "day")),
                lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
                threshold("drop", "b", "a", watch, value),  # type: ignore[arg-type]
            ],
            variables=[
                VariableSpec("Unit", SIZE, Q(1, "1")),
                VariableSpec(ENVIRONMENT, StateVariableSpec(name="s", unit="1"), Q(1, "1")),
            ],
        )

    assert errors(with_threshold(Q(0.5, "1"))) == set()
    assert "units.incompatible" in errors(with_threshold(Q(0.5, "day")))
    assert "population.port_location" in errors(with_threshold(Q(0.5, "1"), (ENVIRONMENT, "s")))


def test_stationary_start_ignores_unmet_thresholds_only() -> None:
    def model(value: float) -> ModelDefinition:
        return cycle_model(
            transitions=[
                lognormal("a_exit", "a", "b", Q(10, "day"), Q(3, "day")),
                lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
                threshold("drop", "b", "a", ("Unit", "size"), Q(value, "1")),
            ],
            initial_state="stationary",
        )

    assert errors(model(0.5)) == set()
    assert "population.stationary_unsupported" in errors(model(1.5))


# -- hair anatomy ------------------------------------------------------------------------------
def test_anatomy_selection_and_containment() -> None:
    model = build_hair_cycle(follicles=10)
    added = add_anatomy(model, compartments=["Dermal papilla"], cell_populations=["Mast cells"])
    assert set(added) == {"Bulb", "Dermal papilla", "Perifollicular tissue", "Mast cells"}
    contains = {
        (
            model.graph.get_entity(r.source_entity_id).name,
            model.graph.get_entity(r.target_entity_id).name,
        )
        for r in model.graph.relationships
        if r.relationship_type == "contains"
    }
    assert ("Bulb", "Dermal papilla") in contains
    assert ("Follicle", "Bulb") in contains
    assert ("Perifollicular tissue", "Mast cells") in contains
    with pytest.raises(KeyError):
        add_anatomy(model, compartments=["Spleen"])
    assert len(COMPARTMENTS) == 11 and len(CELL_POPULATIONS) == 16


def test_structural_state_round_trips_through_the_model_document() -> None:
    model = build_hair_cycle(follicles=10)
    add_structural_state(model, diameter_factor=Q(0.9, "1"))
    again = ModelDefinition.from_document(model.to_document())
    assert again.content_hash() == model.content_hash()
    report, compiled = compile_unit_model(again, default_registry())
    assert compiled is not None, report.issues
    reentry = next(t for t in compiled.transitions if t.binding_ref == "latency_exit")
    assert [u.name for u in reentry.updates] == ["count_cycle", "diameter_change"]
    assert {b.parameter for b in compiled.bridges} == {"mean", "sd"}
    assert np.isclose(compiled.transitions[0].mechanism.params["mean"] / 86400, 16.91 * 365.25 / 12)
