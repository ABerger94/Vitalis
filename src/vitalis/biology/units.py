"""Builder for small unit-population models (named states and transitions).

Used by tests, examples and the zero-latency textbook check; the hair-cycle model in
:mod:`vitalis.biology.hair.cycle` is the sourced application.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from vitalis.domain.bridges import BridgeAggregation, BridgeMapping, ScaleBridge
from vitalis.domain.entities import (
    BiologicalEntity,
    EntityType,
    Property,
    StateKind,
    StateVariableSpec,
)
from vitalis.domain.model import (
    MechanismBinding,
    ModelDefinition,
    PortBinding,
    StateTransition,
    StateUpdate,
)
from vitalis.domain.units import Q, Quantity

LOGNORMAL = ("vitalis.state.lognormal_transition", "1.0.0")
CONSTANT = ("vitalis.state.constant_hazard_transition", "1.0.0")
LOGNORMAL_BRIDGEABLE = ("vitalis.state.lognormal_transition", "1.1.0")
CONSTANT_BRIDGEABLE = ("vitalis.state.constant_hazard_transition", "1.1.0")
FIXED = ("vitalis.state.fixed_duration_transition", "1.0.0")
BELOW = ("vitalis.state.below_threshold_transition", "1.0.0")
ABOVE = ("vitalis.state.above_threshold_transition", "1.0.0")
ENVIRONMENT = "Environment"


@dataclass(frozen=True)
class UpdateSpec:
    """``operation`` (set | add | multiply) ``entity.variable`` by ``value``."""

    name: str
    entity: str
    variable: str
    operation: str
    value: Quantity


@dataclass(frozen=True)
class TransitionSpec:
    label: str
    source: str
    target: str
    mechanism: tuple[str, str]
    parameters: dict[str, Quantity] = field(default_factory=dict)
    event: str | None = None
    updates: tuple[UpdateSpec, ...] = ()
    watch: tuple[str, str] | None = None  # (entity, variable) for threshold exits


@dataclass(frozen=True)
class VariableSpec:
    """A numeric variable on the unit, a compartment or the environment entity."""

    entity: str
    spec: StateVariableSpec
    initial: Quantity


@dataclass(frozen=True)
class CompartmentSpec:
    name: str
    parent: str  # the unit or another compartment
    entity_type: str = EntityType.STRUCTURE


@dataclass(frozen=True)
class BridgeSpec:
    label: str
    source: tuple[str, str]  # (entity, variable)
    target: tuple[str, str]  # (binding label, parameter)
    mapping: BridgeMapping
    shared: bool = False


def fixed(
    label: str, source: str, target: str, duration: Quantity, event: str | None = None
) -> TransitionSpec:
    return TransitionSpec(label, source, target, FIXED, {"duration": duration}, event)


def threshold(
    label: str,
    source: str,
    target: str,
    watch: tuple[str, str],
    value: Quantity,
    *,
    below: bool = True,
    event: str | None = None,
) -> TransitionSpec:
    return TransitionSpec(
        label, source, target, BELOW if below else ABOVE, {"threshold": value}, event, (), watch
    )


def lognormal(
    label: str, source: str, target: str, mean: Quantity, sd: Quantity, event: str | None = None
) -> TransitionSpec:
    return TransitionSpec(label, source, target, LOGNORMAL, {"mean": mean, "sd": sd}, event)


def constant(
    label: str, source: str, target: str, rate: Quantity, event: str | None = None
) -> TransitionSpec:
    return TransitionSpec(label, source, target, CONSTANT, {"rate": rate}, event)


def build_unit_model(
    name: str,
    states: Sequence[str],
    transitions: Sequence[TransitionSpec],
    *,
    units: int,
    initial_state: str = "stationary",
    population: str = "Units",
    unit: str = "Unit",
    variable: str = "phase",
    compartments: Sequence[CompartmentSpec] = (),
    variables: Sequence[VariableSpec] = (),
    bridges: Sequence[BridgeSpec] = (),
) -> ModelDefinition:
    """A population of ``units`` units cycling through ``states``.

    ``variables`` on an entity named :data:`ENVIRONMENT` create a shared environment
    entity; all other variables belong to the unit or one of ``compartments``."""
    model = ModelDefinition(name)
    g = model.graph
    pop = g.add_entity(
        BiologicalEntity(
            entity_type=EntityType.POPULATION,
            name=population,
            properties={"initial_state": Property(value=initial_state)},
            state_schema={"count": StateVariableSpec(name="count", unit="count")},
        )
    )
    u = g.add_entity(
        BiologicalEntity(
            entity_type=EntityType.STRUCTURE,
            name=unit,
            state_schema={
                variable: StateVariableSpec(
                    name=variable, kind=StateKind.CATEGORICAL, values=tuple(states)
                )
            },
        )
    )
    g.connect(pop, "contains", u)
    entities = {unit: u}
    for c in compartments:
        e = g.add_entity(
            BiologicalEntity(
                entity_type=c.entity_type,
                name=c.name,
                biological_scale=entities[c.parent].biological_scale,
            )
        )
        g.connect(entities[c.parent], "contains", e)
        entities[c.name] = e
    if any(v.entity == ENVIRONMENT for v in variables):
        entities[ENVIRONMENT] = g.add_entity(
            BiologicalEntity(entity_type=EntityType.ENVIRONMENT, name=ENVIRONMENT)
        )
    for v in variables:
        e = g.get_entity(entities[v.entity].id)
        g.update_entity(e.id, state_schema={**e.state_schema, v.spec.name: v.spec})
        model.set_initial(e.id, v.initial, v.spec.name)
    bindings: dict[str, MechanismBinding] = {}
    for tr in transitions:
        ports = {"unit": [PortBinding(entity_id=u.id, variable=variable)]}
        if tr.watch is not None:
            ports["watch"] = [PortBinding(entity_id=entities[tr.watch[0]].id, variable=tr.watch[1])]
        updates = tuple(
            StateUpdate(
                name=up.name,
                entity_id=entities[up.entity].id,
                variable=up.variable,
                operation=up.operation,
                value=up.value,
            )
            for up in tr.updates
        )
        bindings[tr.label] = model.add_binding(
            MechanismBinding(
                label=tr.label,
                mechanism_key=tr.mechanism[0],
                mechanism_version=tr.mechanism[1],
                ports=ports,
                parameters=dict(tr.parameters),
                transition=StateTransition(
                    source=tr.source, target=tr.target, event=tr.event, updates=updates
                ),
            )
        )
    for b in bridges:
        model.add_bridge(
            ScaleBridge(
                label=b.label,
                source=PortBinding(entity_id=entities[b.source[0]].id, variable=b.source[1]),
                target_binding_id=bindings[b.target[0]].id,
                target_parameter=b.target[1],
                mapping=b.mapping,
                aggregation=BridgeAggregation.SHARED
                if b.shared
                else BridgeAggregation.PER_INDIVIDUAL,
            )
        )
    model.set_initial(pop.id, Q(units, "count"), "count")
    return model
