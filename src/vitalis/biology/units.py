"""Builder for small unit-population models (named states and transitions).

Used by tests, examples and the zero-latency textbook check; the hair-cycle model in
:mod:`vitalis.biology.hair.cycle` is the sourced application.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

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
)
from vitalis.domain.units import Q, Quantity

LOGNORMAL = ("vitalis.state.lognormal_transition", "1.0.0")
CONSTANT = ("vitalis.state.constant_hazard_transition", "1.0.0")


@dataclass(frozen=True)
class TransitionSpec:
    label: str
    source: str
    target: str
    mechanism: tuple[str, str]
    parameters: dict[str, Quantity] = field(default_factory=dict)
    event: str | None = None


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
) -> ModelDefinition:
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
    for tr in transitions:
        model.add_binding(
            MechanismBinding(
                label=tr.label,
                mechanism_key=tr.mechanism[0],
                mechanism_version=tr.mechanism[1],
                ports={"unit": [PortBinding(entity_id=u.id, variable=variable)]},
                parameters=dict(tr.parameters),
                transition=StateTransition(source=tr.source, target=tr.target, event=tr.event),
            )
        )
    model.set_initial(pop.id, Q(units, "count"), "count")
    return model
