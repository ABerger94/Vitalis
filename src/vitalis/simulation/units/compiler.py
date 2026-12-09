"""Validation and compilation of unit-population models.

Model structure::

    Population ──contains──> Unit (e.g. hair follicle) with one categorical variable

* The population entity holds the initial number of units (initial condition
  ``count``, a non-negative integer count) and optionally a property
  ``initial_state``: ``"stationary"`` (default) or the name of one state.
* The unit entity declares exactly one categorical state variable (e.g. ``phase``)
  whose values are the states.
* Every mechanism binding is a state transition (execution type ``state_transition``)
  whose ``unit`` port binds that variable and whose ``transition`` names the source and
  target states.

``"stationary"`` starts the population in the equilibrium of the cycle: each unit's
state is drawn with probability proportional to the state's mean duration, and its age
in the state from the stationary age distribution of a renewal process (a uniform
fraction of a length-biased duration). It needs one closed cycle through every state,
each state with exactly one exit, and no hazard multiplier other than 1 at time zero.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

from vitalis.domain.entities import EntityType, StateKind
from vitalis.domain.mechanisms.base import BoundPort, MechanismSetup
from vitalis.domain.mechanisms.library.state_transition import (
    UNIT_ENTITY_TYPES,
    StateTransitionMechanism,
)
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity, parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.graph.validation import validate_graph
from vitalis.simulation.compiler import (
    MechanismVersion,
    _apply_overrides,
    _check_binding_structure,
    _key,
)

_COUNT = (0, 0, 0, 0, 1, 0)
STATIONARY = "stationary"

#: Assumptions every unit-population simulation makes, recorded with each result.
REPRESENTATION_ASSUMPTIONS: tuple[str, ...] = (
    "Units are individuals; each is in exactly one named state at a time.",
    "Units do not interact: one unit's transitions do not change another's hazards.",
    "Transition hazards depend on the time since the unit entered its current state "
    "(phase age) and on the current parameter values only.",
    "When several transitions leave a state they compete; the first to fire wins.",
)


@dataclass(frozen=True)
class CompiledTransition:
    binding_id: UUID
    binding_ref: str
    mechanism: StateTransitionMechanism
    source: int
    target: int
    event: str | None


@dataclass
class CompiledUnitPopulation:
    model_id: UUID
    model_version: int
    model_hash: str
    population_id: UUID
    population_name: str
    unit_id: UUID
    unit_name: str
    variable: str
    states: tuple[str, ...]
    initial_units: int
    initial_state: str  # STATIONARY or a state name
    transitions: tuple[CompiledTransition, ...]
    mechanism_versions: tuple[MechanismVersion, ...]
    overrides: dict[str, Any] = field(default_factory=dict)
    representation: Representation = Representation.UNIT_POPULATION

    @property
    def events(self) -> tuple[str, ...]:
        """Names of the countable events, in order of first appearance."""
        seen: list[str] = []
        for tr in self.transitions:
            if tr.event is not None and tr.event not in seen:
                seen.append(tr.event)
        return tuple(seen)

    def exits(self, state: int) -> tuple[int, ...]:
        """Indices of the transitions that leave ``state``."""
        return tuple(i for i, tr in enumerate(self.transitions) if tr.source == state)

    def resolve_parameter(self, ref: str) -> tuple[int, str]:
        """``"<binding label or id>.<parameter>"`` -> (transition index, parameter)."""
        binding_ref, _, name = ref.rpartition(".")
        for i, tr in enumerate(self.transitions):
            if binding_ref in (tr.binding_ref, str(tr.binding_id)):
                if tr.mechanism.contract.parameter(name) is None:
                    raise KeyError(f"'{tr.binding_ref}' has no parameter '{name}'")
                return i, name
        raise KeyError(f"no transition binding '{binding_ref}'")


def _contained_in(model: ModelDefinition, container_id: UUID) -> set[UUID]:
    return {
        r.target_entity_id
        for r in model.graph.relationships
        if r.source_entity_id == container_id and r.relationship_type == "contains"
    }


def compile_unit_model(
    model: ModelDefinition,
    registry: MechanismRegistry,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> tuple[ValidationReport, CompiledUnitPopulation | None]:
    """Validate and compile; returns the full report and the model when valid."""
    report = validate_graph(model.graph)
    params, initial = _apply_overrides(
        model, parameter_overrides or {}, initial_overrides or {}, report
    )
    structural_ok = all(
        [_check_binding_structure(model, b, registry, report) for b in model.bindings.values()]
    )
    g = model.graph

    # -- structure ---------------------------------------------------------------------------
    populations = [e for e in g.entities if e.entity_type == EntityType.POPULATION]
    if len(populations) != 1:
        report.error(
            "population.count",
            f"a unit-population model needs exactly one population entity, found "
            f"{len(populations)}",
        )
        return report, None
    population = populations[0]
    units = [
        g.get_entity(i)
        for i in _contained_in(model, population.id)
        if g.get_entity(i).entity_type in UNIT_ENTITY_TYPES
    ]
    if len(units) != 1:
        report.error(
            "population.unit",
            f"population '{population.name}' must contain exactly one unit entity "
            f"({', '.join(UNIT_ENTITY_TYPES)}), found {len(units)}",
            population.id,
        )
        return report, None
    unit = units[0]
    categorical = [
        name for name, spec in unit.state_schema.items() if spec.kind is StateKind.CATEGORICAL
    ]
    if len(categorical) != 1:
        report.error(
            "population.unit_state",
            f"unit '{unit.name}' must declare exactly one categorical state variable, found "
            f"{len(categorical)}",
            unit.id,
        )
        return report, None
    variable = categorical[0]
    states = tuple(unit.state_schema[variable].values or ())
    state_index = {s: i for i, s in enumerate(states)}

    # -- initial conditions -----------------------------------------------------------------
    initial_units = 0
    count_ic = initial.get(_key(population.id, "count"))
    if count_ic is None:
        report.error(
            "initial.missing", f"no initial unit count ('{population.name}:count')", population.id
        )
    elif (
        count_ic.value.parsed_unit.dimensions != _COUNT
        or count_ic.value.value < 0
        or not float(count_ic.value.value).is_integer()
    ):
        report.error(
            "initial.population_count",
            f"initial unit count must be a non-negative integer count, got {count_ic.value}",
            population.id,
        )
    else:
        initial_units = int(count_ic.value.value)
    for k, ic in initial.items():
        if ic.entity_id == population.id and ic.variable == "count":
            continue
        report.error(
            "initial.unit_population",
            f"unit populations take only the initial count ('{population.name}:count'); "
            f"the initial state of the units is set by the population's 'initial_state' "
            f"property, not by '{k}'",
            ic.entity_id,
        )
    prop = population.properties.get("initial_state")
    initial_state = STATIONARY
    if prop is not None:
        if not isinstance(prop.value, str) or (
            prop.value != STATIONARY and prop.value not in state_index
        ):
            report.error(
                "population.initial_state",
                f"'initial_state' must be '{STATIONARY}' or one of {', '.join(states)}; got "
                f"{prop.value!r}",
                population.id,
            )
        else:
            initial_state = prop.value

    # -- transitions -------------------------------------------------------------------------
    transitions: list[CompiledTransition] = []
    versions: list[MechanismVersion] = []
    for b in sorted(model.bindings.values(), key=lambda b: (b.ref, str(b.id))):
        if not registry.has(b.mechanism_key, b.mechanism_version):
            continue  # reported by the structure check
        cls = registry.get(b.mechanism_key, b.mechanism_version)
        contract = cls.contract
        if not issubclass(cls, StateTransitionMechanism):
            report.error(
                "mechanism.unsupported",
                f"'{b.ref}': {contract.key} cannot run in a unit population (only "
                "state-transition mechanisms can)",
                b.ref,
            )
            continue
        if b.transition is None:
            continue  # reported by the structure check
        ok = True
        bound = b.ports.get("unit", [])
        for pb in bound:
            if pb.entity_id != unit.id or pb.variable != variable:
                report.error(
                    "population.port_location",
                    f"'{b.ref}': port 'unit' must bind '{unit.name}:{variable}'",
                    b.ref,
                )
                ok = False
        for label, name in (("source", b.transition.source), ("target", b.transition.target)):
            if name not in state_index:
                report.error(
                    "transition.unknown_state",
                    f"'{b.ref}': {label} state '{name}' is not one of {', '.join(states)}",
                    b.ref,
                )
                ok = False
        if not ok:
            continue
        setup = MechanismSetup(
            binding_id=b.id,
            binding_ref=b.ref,
            contract=contract,
            representation=Representation.UNIT_POPULATION,
            ports={
                "unit": tuple(
                    BoundPort(
                        state_index=0,
                        stoichiometry=1,
                        unit=parse_unit("1"),
                        entity_type=unit.entity_type,
                        entity_name=unit.name,
                    )
                    for _ in bound
                )
            },
            parameters=dict(params[b.id]),
        )
        sub = cls.validate(setup)
        report.extend(sub)
        if not sub.is_valid:
            continue
        transitions.append(
            CompiledTransition(
                binding_id=b.id,
                binding_ref=b.ref,
                mechanism=cls(setup),
                source=state_index[b.transition.source],
                target=state_index[b.transition.target],
                event=b.transition.event,
            )
        )
        versions.append(
            MechanismVersion(
                binding_id=str(b.id),
                binding_ref=b.ref,
                key=contract.key,
                version=contract.version,
                contract_hash=contract.content_hash,
            )
        )
    if not structural_ok or not report.is_valid:
        return report, None

    for i, s in enumerate(states):
        if not any(tr.source == i for tr in transitions):
            report.info(
                "transition.absorbing_state",
                f"no transition leaves state '{s}': units that enter it stay there",
                unit.id,
            )
    if initial_state == STATIONARY:
        _check_stationary(transitions, states, report, population.id)
    if not report.is_valid:
        return report, None

    compiled = CompiledUnitPopulation(
        model_id=model.id,
        model_version=model.version,
        model_hash=model.content_hash(),
        population_id=population.id,
        population_name=population.name,
        unit_id=unit.id,
        unit_name=unit.name,
        variable=variable,
        states=states,
        initial_units=initial_units,
        initial_state=initial_state,
        transitions=tuple(transitions),
        mechanism_versions=tuple(versions),
        overrides={
            "parameters": {
                k: q.model_dump(mode="json") for k, q in (parameter_overrides or {}).items()
            },
            "initial": {k: q.model_dump(mode="json") for k, q in (initial_overrides or {}).items()},
        },
    )
    return report, compiled


def _check_stationary(
    transitions: list[CompiledTransition],
    states: tuple[str, ...],
    report: ValidationReport,
    where: UUID,
) -> None:
    """The stationary start needs one closed cycle through every state."""
    successor: dict[int, int] = {}
    for i in range(len(states)):
        exits = [tr for tr in transitions if tr.source == i]
        if len(exits) != 1:
            report.error(
                "population.stationary_unsupported",
                f"a stationary start needs exactly one transition out of every state; "
                f"'{states[i]}' has {len(exits)}. Set the population's 'initial_state' to a "
                "named state instead",
                where,
            )
            return
        tr = exits[0]
        mean = tr.mechanism.mean_duration(tr.mechanism.params)
        if not math.isfinite(mean) or mean <= 0:
            report.error(
                "population.stationary_unsupported",
                f"a stationary start needs a finite mean duration in every state; "
                f"'{tr.binding_ref}' has none at time zero (check its hazard multiplier)",
                where,
            )
            return
        successor[i] = tr.target
    seen, state = set(), 0
    while state not in seen:
        seen.add(state)
        state = successor[state]
    if len(seen) != len(states) or state != 0:
        report.error(
            "population.stationary_unsupported",
            "a stationary start needs the transitions to form one cycle through every state",
            where,
        )


def stationary_weights(model: CompiledUnitPopulation) -> list[float]:
    """Stationary probability of each state: mean duration over mean cycle length."""
    means = [0.0] * len(model.states)
    for tr in model.transitions:
        means[tr.source] = tr.mechanism.mean_duration(tr.mechanism.params)
    total = sum(means)
    return [m / total for m in means]
