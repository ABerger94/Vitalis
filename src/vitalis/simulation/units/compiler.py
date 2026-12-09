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
each state with exactly one hazard-driven exit, and no hazard multiplier other than 1
at time zero. Threshold exits that are not met by the initial values are ignored by it.

Typed state and compartments (milestone A3, decision D6)::

    Unit ──contains──> compartment ──contains──> compartment ...

* Every numeric state variable (continuous, count, boolean) of the unit and of the
  entities it contains, directly or through other compartments, is a *unit variable*:
  each unit carries its own value. Each needs an initial condition (``entity:variable``),
  which every unit starts from.
* Numeric variables of ``environment`` entities are *shared*: one value for the whole
  population, constant except when an intervention changes it.
* A transition's ``updates`` change the moving unit's variables when it fires (e.g.
  shrink a follicle at re-entry into anagen); results are clipped to the variable's
  ``valid_range``.
* Scale bridges supply transition parameters (of version 1.1.0 contracts) from a unit
  variable (``per_individual``: each unit its own value) or an environment variable
  (``shared``).
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

import numpy as np

from vitalis.domain.bridges import (
    BridgeAggregation,
    CompiledMapping,
    ScaleBridge,
    bridge_output_quantity,
    check_mapping_units,
)
from vitalis.domain.entities import BiologicalEntity, EntityType, StateKind, StateVariableSpec
from vitalis.domain.evidence import EVIDENCE_BACKED_STATUSES, EvidenceStatus
from vitalis.domain.mechanisms.base import BoundPort, MechanismSetup
from vitalis.domain.mechanisms.library.immune import EnvironmentRuleMechanism
from vitalis.domain.mechanisms.library.state_transition import (
    UNIT_ENTITY_TYPES,
    StateTransitionMechanism,
)
from vitalis.domain.mechanisms.library.transition_rule import TransitionRuleMechanism
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity, UnitError, parse_unit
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
class UnitVariable:
    """A numeric variable every unit carries (on the unit or one of its compartments)."""

    entity_id: UUID
    entity_name: str
    variable: str
    kind: StateKind
    unit: str  # display unit
    factor: float  # SI value = display value * factor
    initial_si: float
    lower_si: float | None = None
    upper_si: float | None = None
    #: Coefficient of variation of a log-normal spread of starting values (None: all
    #: units start at ``initial_si``).
    cv: float | None = None

    @property
    def label(self) -> str:
        return f"{self.entity_name}.{self.variable}"


@dataclass(frozen=True)
class EnvironmentVariable:
    """A numeric variable shared by the whole population."""

    entity_id: UUID
    entity_name: str
    variable: str
    unit: str
    factor: float
    initial_si: float
    non_negative: bool = True

    @property
    def label(self) -> str:
        return f"{self.entity_name}.{self.variable}"


@dataclass(frozen=True)
class CompiledUpdate:
    name: str
    variable: int  # index into CompiledUnitPopulation.variables
    operation: str  # set | add | multiply
    value_si: float


@dataclass(frozen=True)
class CompiledUnitBridge:
    bridge: ScaleBridge
    transition: int
    parameter: str
    shared: bool  # True: environment source; False: unit variable source
    source: int
    mapping: CompiledMapping
    lower_si: float | None
    upper_si: float | None
    non_negative: bool


@dataclass(frozen=True)
class CompiledTransition:
    binding_id: UUID
    binding_ref: str
    mechanism: StateTransitionMechanism
    source: int
    target: int
    event: str | None
    updates: tuple[CompiledUpdate, ...] = ()
    watch: int | None = None  # threshold transitions: index of the watched unit variable


@dataclass(frozen=True)
class CompiledRule:
    """A transition rule bound to unit / environment variables (decision D7)."""

    binding_id: UUID
    binding_ref: str
    mechanism: TransitionRuleMechanism
    source: int
    target: int
    #: (port, shared, index): ``shared`` reads an environment variable, else a unit one.
    inputs: tuple[tuple[str, bool, int], ...]
    #: (port, unit-variable index) written by the rule.
    outputs: tuple[tuple[str, int], ...]


@dataclass(frozen=True)
class CompiledEnvironmentRule:
    """An environment rule: derived environment variables from environment inputs
    (decision D8)."""

    binding_id: UUID
    binding_ref: str
    mechanism: EnvironmentRuleMechanism
    #: (port, environment index) read and written.
    inputs: tuple[tuple[str, int], ...]
    outputs: tuple[tuple[str, int], ...]


def evaluate_environment_rules(
    rules: tuple[CompiledEnvironmentRule, ...] | list[CompiledEnvironmentRule],
    env: list[float],
    non_negative: list[bool],
) -> list[float]:
    """Apply ``rules`` (in order) to environment values ``env`` (SI); returns new values.
    Raises ValueError on a non-finite output."""
    out = list(env)
    for r in rules:
        values = {port: np.array([out[i]]) for port, i in r.inputs}
        new = r.mechanism.apply(values, r.mechanism.params)
        for port, i in r.outputs:
            v = float(np.asarray(new[port], dtype=float).reshape(-1)[0])
            if not math.isfinite(v):
                raise ValueError(f"environment rule '{r.binding_ref}' gave a non-finite '{port}'")
            out[i] = max(v, 0.0) if non_negative[i] else v
    return out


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
    variables: tuple[UnitVariable, ...] = ()
    environment: tuple[EnvironmentVariable, ...] = ()
    bridges: tuple[CompiledUnitBridge, ...] = ()
    #: Transition rules in an order in which every rule runs after the rules whose
    #: outputs it reads.
    rules: tuple[CompiledRule, ...] = ()
    #: Environment rules in dependency order (decision D8); their outputs are derived.
    environment_rules: tuple[CompiledEnvironmentRule, ...] = ()
    #: For a stationary start: the transition each state leaves by at time zero, or -1
    #: for a state that is empty at equilibrium (reachable only through exits whose rate
    #: is zero at time zero). Empty means every state's single exit (models before D8).
    stationary_exits: tuple[int, ...] = ()

    @property
    def derived_environment(self) -> frozenset[int]:
        """Indices of environment variables computed by environment rules."""
        return frozenset(i for r in self.environment_rules for _p, i in r.outputs)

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

    def resolve_environment(self, ref: str) -> int:
        """``"<environment entity>:<variable>"`` (or the entity alone, when it has one
        variable) -> index into :attr:`environment`."""
        entity_ref, _, variable = ref.partition(":")
        matches = [
            i
            for i, v in enumerate(self.environment)
            if entity_ref in (v.entity_name, str(v.entity_id))
            and (not variable or v.variable == variable)
        ]
        if len(matches) != 1:
            names = ", ".join(f"{v.entity_name}:{v.variable}" for v in self.environment)
            raise KeyError(
                f"'{ref}' does not name one environment variable "
                + (f"(available: {names})" if names else "(the model has none)")
            )
        return matches[0]

    def bridged(self, transition: int) -> tuple[CompiledUnitBridge, ...]:
        return tuple(b for b in self.bridges if b.transition == transition)


def _contained_in(model: ModelDefinition, container_id: UUID) -> set[UUID]:
    return {
        r.target_entity_id
        for r in model.graph.relationships
        if r.source_entity_id == container_id and r.relationship_type == "contains"
    }


def _unit_tree(model: ModelDefinition, unit: BiologicalEntity) -> list[BiologicalEntity]:
    """The unit and every entity it contains, directly or through compartments, in a
    stable order (breadth first, children by name)."""
    g = model.graph
    order, frontier, seen = [unit], [unit], {unit.id}
    while frontier:
        nxt: list[BiologicalEntity] = []
        for e in frontier:
            children = sorted(
                (g.get_entity(i) for i in _contained_in(model, e.id) if i not in seen),
                key=lambda c: (c.name, str(c.id)),
            )
            for c in children:
                seen.add(c.id)
                nxt.append(c)
        order += nxt
        frontier = nxt
    return order


def _numeric_initial(
    entity: BiologicalEntity,
    name: str,
    spec: StateVariableSpec,
    ic_value: Quantity | None,
    report: ValidationReport,
) -> tuple[str, float, float, float | None, float | None] | None:
    """(display unit, SI factor, initial SI value, lower SI, upper SI), or None."""
    ref = f"{entity.name}:{name}"
    if ic_value is None:
        report.error("initial.missing", f"no initial value for '{ref}'", entity.id)
        return None
    integral = spec.kind in (StateKind.COUNT, StateKind.BOOLEAN)
    unit_text = spec.unit or ("1" if integral else ic_value.unit)
    try:
        unit = parse_unit(unit_text)
        value = ic_value.to(unit_text).value
    except UnitError as exc:
        report.error("initial.units", f"initial value of '{ref}': {exc}", entity.id)
        return None
    if integral and not unit.is_dimensionless:
        report.error("initial.units", f"'{ref}' is a {spec.kind.value}: no unit", entity.id)
        return None
    if spec.kind is StateKind.COUNT and (value < 0 or not float(value).is_integer()):
        report.error(
            "initial.kind", f"'{ref}' is a count: needs a non-negative whole number", entity.id
        )
        return None
    if spec.kind is StateKind.BOOLEAN and value not in (0, 1):
        report.error("initial.kind", f"'{ref}' is boolean: needs 0 or 1", entity.id)
        return None
    if spec.non_negative and value < 0:
        report.error("initial.negative", f"initial value of '{ref}' is negative", entity.id)
        return None
    lo, hi = spec.valid_range or (None, None)
    if (lo is not None and value < lo) or (hi is not None and value > hi):
        report.error(
            "initial.out_of_range",
            f"initial value of '{ref}' ({value:g} {unit_text}) is outside its valid range "
            f"[{lo}, {hi}]",
            entity.id,
        )
        return None
    f = unit.factor
    if spec.non_negative:
        lo = 0.0 if lo is None else max(lo, 0.0)
    return (
        unit_text,
        f,
        value * f,
        None if lo is None else lo * f,
        None if hi is None else hi * f,
    )


def _split_overrides(
    model: ModelDefinition, overrides: Mapping[str, Quantity]
) -> tuple[dict[str, Quantity], dict[tuple[UUID, str], Quantity], dict[tuple[UUID, str], Quantity]]:
    """Separate ``<bridge>.<mapping parameter>`` and ``<binding>.<update name>``
    overrides from ordinary parameter overrides."""
    bridges = {b.label: b for b in model.bridges.values()}
    rest: dict[str, Quantity] = {}
    bridge_params: dict[tuple[UUID, str], Quantity] = {}
    updates: dict[tuple[UUID, str], Quantity] = {}
    for ref, q in overrides.items():
        prefix, _, name = ref.rpartition(".")
        if prefix in bridges and name in bridges[prefix].mapping.parameters:
            bridge_params[(bridges[prefix].id, name)] = q
            continue
        try:
            binding = model.find_binding(prefix)
        except KeyError:
            rest[ref] = q
            continue
        if binding.transition is not None and any(
            u.name == name for u in binding.transition.updates
        ):
            updates[(binding.id, name)] = q
        else:
            rest[ref] = q
    return rest, bridge_params, updates


def compile_unit_model(
    model: ModelDefinition,
    registry: MechanismRegistry,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> tuple[ValidationReport, CompiledUnitPopulation | None]:
    """Validate and compile; returns the full report and the model when valid."""
    report = validate_graph(model.graph)
    plain, bridge_overrides, update_overrides = _split_overrides(model, parameter_overrides or {})
    params, initial = _apply_overrides(model, plain, initial_overrides or {}, report)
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

    # Unit variables: numeric variables of the unit and its compartments.
    unit_vars: list[UnitVariable] = []
    var_index: dict[str, int] = {}
    declared: set[str] = set()  # numeric unit and environment variables, valid or not
    for entity in _unit_tree(model, unit):
        for name, spec in entity.state_schema.items():
            if spec.kind is StateKind.CATEGORICAL:
                if entity.id != unit.id:
                    report.error(
                        "population.compartment_state",
                        f"compartment '{entity.name}' declares categorical variable '{name}'; "
                        f"only the unit ('{unit.name}') has a categorical state",
                        entity.id,
                    )
                continue
            declared.add(_key(entity.id, name))
            ic = initial.get(_key(entity.id, name))
            info = _numeric_initial(entity, name, spec, None if ic is None else ic.value, report)
            if info is None:
                continue
            unit_text, factor, value, lo, hi = info
            cv = None
            if ic is not None and ic.distribution is not None:
                if spec.kind is not StateKind.CONTINUOUS or value <= 0:
                    report.error(
                        "initial.distribution_target",
                        f"'{entity.name}:{name}': a log-normal spread needs a continuous "
                        "variable with a positive initial value",
                        entity.id,
                    )
                    continue
                cv = ic.distribution.cv
            var_index[_key(entity.id, name)] = len(unit_vars)
            unit_vars.append(
                UnitVariable(
                    entity.id, entity.name, name, spec.kind, unit_text, factor, value, lo, hi, cv
                )
            )
    # Shared environment variables.
    env_vars: list[EnvironmentVariable] = []
    env_index: dict[str, int] = {}
    for entity in sorted(
        (e for e in g.entities if e.entity_type == EntityType.ENVIRONMENT),
        key=lambda e: (e.name, str(e.id)),
    ):
        for name, spec in entity.state_schema.items():
            if not spec.is_numeric:
                report.error(
                    "environment.categorical",
                    f"environment variable '{entity.name}:{name}' must be numeric",
                    entity.id,
                )
                continue
            declared.add(_key(entity.id, name))
            ic = initial.get(_key(entity.id, name))
            info = _numeric_initial(entity, name, spec, None if ic is None else ic.value, report)
            if info is None:
                continue
            unit_text, factor, value, _lo, _hi = info
            if ic is not None and ic.distribution is not None:
                report.error(
                    "initial.distribution_target",
                    f"'{entity.name}:{name}' is shared by every unit; it cannot have a "
                    "per-unit spread",
                    entity.id,
                )
                continue
            env_index[_key(entity.id, name)] = len(env_vars)
            env_vars.append(
                EnvironmentVariable(
                    entity.id, entity.name, name, unit_text, factor, value, spec.non_negative
                )
            )
    for k, ic in initial.items():
        if (ic.entity_id == population.id and ic.variable == "count") or k in declared:
            continue
        report.error(
            "initial.unit_population",
            f"'{k}' is not a variable of this unit population: initial values are taken by "
            f"the unit count ('{population.name}:count'), the numeric variables of "
            f"'{unit.name}' and its compartments, and environment variables; the initial "
            "state of the units is set by the population's 'initial_state' property",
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

    # -- bridges ---------------------------------------------------------------------------
    transition_bindings = {b.id: b for b in model.bindings.values() if b.transition is not None}
    pending_bridges: list[tuple[ScaleBridge, UUID, Any, bool, int]] = []
    bridged: set[tuple[UUID, str]] = set()
    for br in sorted(model.bridges.values(), key=lambda b: b.label):
        ref = br.label
        if bridge_overrides:
            new_params = {
                name: bridge_overrides.get((br.id, name), q)
                for name, q in br.mapping.parameters.items()
            }
            br = br.model_copy(
                update={"mapping": br.mapping.model_copy(update={"parameters": new_params})}
            )
        binding = transition_bindings.get(br.target_binding_id)
        if binding is None:
            report.error(
                "bridge.missing_target",
                f"bridge '{ref}' must target a transition binding of this model",
                ref,
            )
            continue
        if not registry.has(binding.mechanism_key, binding.mechanism_version):
            continue
        contract = registry.get(binding.mechanism_key, binding.mechanism_version).contract
        pdef = contract.parameter(br.target_parameter)
        if pdef is None or not pdef.bridgeable:
            report.error(
                "bridge.target_not_bridgeable",
                f"parameter '{br.target_parameter}' of '{binding.ref}' "
                f"({contract.key}@{contract.version}) cannot be supplied by a bridge",
                ref,
            )
            continue
        if (binding.id, br.target_parameter) in bridged:
            report.error(
                "bridge.duplicate_target",
                f"two bridges supply '{binding.ref}.{br.target_parameter}'",
                ref,
            )
            continue
        if br.target_parameter in params[binding.id]:
            report.error(
                "bridge.parameter_conflict",
                f"'{binding.ref}.{br.target_parameter}' has a value and a bridge; remove one",
                ref,
            )
            continue
        skey = _key(br.source.entity_id, br.source.variable)
        if skey in var_index:
            shared, idx = False, var_index[skey]
            source_unit, source_si = unit_vars[idx].unit, unit_vars[idx].initial_si
            source_factor, expected = unit_vars[idx].factor, BridgeAggregation.PER_INDIVIDUAL
        elif skey in env_index:
            shared, idx = True, env_index[skey]
            source_unit, source_si = env_vars[idx].unit, env_vars[idx].initial_si
            source_factor, expected = env_vars[idx].factor, BridgeAggregation.SHARED
        else:
            report.error(
                "bridge.missing_source",
                f"bridge '{ref}' must read a numeric variable of the unit, its compartments "
                "or an environment entity",
                ref,
            )
            continue
        if br.aggregation is not expected:
            report.error(
                "bridge.aggregation",
                f"bridge '{ref}' reads a {'shared environment' if shared else 'unit'} "
                f"variable, so its aggregation must be '{expected.value}'",
                ref,
            )
            continue
        if check_mapping_units(br.mapping, parse_unit(source_unit), ref, report) is None:
            continue
        placeholder = bridge_output_quantity(
            br, Quantity(value=source_si / source_factor, unit=source_unit)
        )
        params[binding.id][br.target_parameter] = placeholder
        bridged.add((binding.id, br.target_parameter))
        pending_bridges.append((br, binding.id, pdef, shared, idx))
        for ev in br.evidence_ids:
            if not g.has_evidence(ev):
                report.error("evidence.missing", f"bridge '{ref}' cites missing evidence {ev}", ref)
        if not br.evidence_ids and br.validation_status in EVIDENCE_BACKED_STATUSES:
            report.warning(
                "evidence.status_without_evidence",
                f"bridge '{ref}' is marked '{br.validation_status.value}' but cites no evidence",
                ref,
            )
        if br.validation_status in (EvidenceStatus.UNVALIDATED, EvidenceStatus.EXPERIMENTAL):
            report.info(
                "bridge.experimental",
                f"bridge '{ref}' is {br.validation_status.value}: treat conclusions that "
                "depend on it as hypotheses",
                ref,
            )

    # -- transitions -------------------------------------------------------------------------
    transitions: list[CompiledTransition] = []
    rules: list[CompiledRule] = []
    env_rules: list[CompiledEnvironmentRule] = []
    versions: list[MechanismVersion] = []
    for b in sorted(model.bindings.values(), key=lambda b: (b.ref, str(b.id))):
        if not registry.has(b.mechanism_key, b.mechanism_version):
            continue  # reported by the structure check
        cls = registry.get(b.mechanism_key, b.mechanism_version)
        contract = cls.contract
        if issubclass(cls, EnvironmentRuleMechanism):
            env_rule = _compile_environment_rule(b, cls, env_vars, env_index, params[b.id], report)
            if env_rule is not None:
                env_rules.append(env_rule)
                versions.append(
                    MechanismVersion(
                        binding_id=str(b.id),
                        binding_ref=b.ref,
                        key=contract.key,
                        version=contract.version,
                        contract_hash=contract.content_hash,
                    )
                )
            continue
        if issubclass(cls, TransitionRuleMechanism):
            rule = _compile_rule(
                b,
                cls,
                unit,
                unit_vars,
                var_index,
                env_vars,
                env_index,
                state_index,
                params[b.id],
                report,
            )
            if rule is not None:
                rules.append(rule)
                versions.append(
                    MechanismVersion(
                        binding_id=str(b.id),
                        binding_ref=b.ref,
                        key=contract.key,
                        version=contract.version,
                        contract_hash=contract.content_hash,
                    )
                )
            continue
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
        watch: int | None = None
        watched = b.ports.get("watch", [])
        if cls.timing == "threshold":
            for pb in watched:
                wkey = _key(pb.entity_id, pb.variable)
                if wkey not in var_index:
                    report.error(
                        "population.port_location",
                        f"'{b.ref}': port 'watch' must bind a numeric variable of "
                        f"'{unit.name}' or its compartments",
                        b.ref,
                    )
                    ok = False
                    continue
                watch = var_index[wkey]
                threshold = params[b.id].get("threshold")
                if threshold is not None:
                    try:
                        threshold.to(unit_vars[watch].unit)
                    except UnitError as exc:
                        report.error(
                            "units.incompatible",
                            f"'{b.ref}': threshold and '{unit_vars[watch].label}' differ: {exc}",
                            b.ref,
                        )
                        ok = False
        updates = _compile_updates(b, unit_vars, var_index, update_overrides, report)
        if updates is None:
            ok = False
        if not ok:
            continue
        setup = MechanismSetup(
            binding_id=b.id,
            binding_ref=b.ref,
            contract=contract,
            representation=Representation.UNIT_POPULATION,
            ports={
                name: tuple(
                    BoundPort(
                        state_index=0,
                        stoichiometry=1,
                        unit=parse_unit("1"),
                        entity_type=unit.entity_type,
                        entity_name=unit.name,
                    )
                    for _ in pbs
                )
                for name, pbs in (("unit", bound), ("watch", watched))
                if pbs or name == "unit"
            },
            parameters=dict(params[b.id]),
        )
        sub = cls.validate(setup)
        report.extend(sub)
        if not sub.is_valid:
            continue
        assert updates is not None
        transitions.append(
            CompiledTransition(
                binding_id=b.id,
                binding_ref=b.ref,
                mechanism=cls(setup),
                source=state_index[b.transition.source],
                target=state_index[b.transition.target],
                event=b.transition.event,
                updates=updates,
                watch=watch,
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

    index_of = {tr.binding_id: i for i, tr in enumerate(transitions)}
    compiled_bridges: list[CompiledUnitBridge] = []
    for br, binding_id, pdef, shared, idx in pending_bridges:
        factor = parse_unit(pdef.unit).factor if pdef.unit is not None else 1.0
        compiled_bridges.append(
            CompiledUnitBridge(
                bridge=br,
                transition=index_of[binding_id],
                parameter=br.target_parameter,
                shared=shared,
                source=idx,
                mapping=CompiledMapping(br.mapping),
                lower_si=None if pdef.lower_bound is None else pdef.lower_bound * factor,
                upper_si=None if pdef.upper_bound is None else pdef.upper_bound * factor,
                non_negative=pdef.non_negative,
            )
        )

    for i, s in enumerate(states):
        exits = [tr for tr in transitions if tr.source == i]
        if not exits:
            report.info(
                "transition.absorbing_state",
                f"no transition leaves state '{s}': units that enter it stay there",
                unit.id,
            )
        for tr in exits:
            if tr.mechanism.exclusive and len(exits) > 1:
                report.error(
                    "transition.exclusive",
                    f"'{tr.binding_ref}' ({tr.mechanism.contract.key}) must be the only "
                    f"transition out of '{s}', which has {len(exits)}",
                    tr.binding_ref,
                )
    ordered_rules = _order_rules(rules, transitions, states, unit_vars, report)
    ordered_env_rules = _order_environment_rules(env_rules, env_vars, report)
    stationary_exits: tuple[int, ...] = ()
    if initial_state == STATIONARY:
        zero = (
            _zero_rate_exits(transitions, compiled_bridges, ordered_env_rules, env_vars, report)
            if report.is_valid
            else set()
        )
        stationary_exits = _check_stationary(
            transitions, states, unit_vars, report, population.id, zero
        )
        spread = {i for i, v in enumerate(unit_vars) if v.cv is not None}
        for cb in compiled_bridges:
            if not cb.shared and cb.source in spread:
                report.error(
                    "population.stationary_unsupported",
                    f"bridge '{cb.bridge.label}' reads '{unit_vars[cb.source].label}', whose "
                    "starting values differ between units; a stationary start assumes "
                    "identical units. Start from a named state instead",
                    population.id,
                )
        for tr in transitions:
            if tr.watch in spread:
                report.error(
                    "population.stationary_unsupported",
                    f"threshold exit '{tr.binding_ref}' watches a variable whose starting "
                    "values differ between units; start from a named state instead",
                    population.id,
                )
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
        variables=tuple(unit_vars),
        environment=tuple(env_vars),
        bridges=tuple(compiled_bridges),
        rules=tuple(ordered_rules),
        environment_rules=tuple(ordered_env_rules),
        stationary_exits=stationary_exits,
    )
    return report, compiled


def _compile_rule(
    b: Any,
    cls: type[TransitionRuleMechanism],
    unit: BiologicalEntity,
    unit_vars: list[UnitVariable],
    var_index: dict[str, int],
    env_vars: list[EnvironmentVariable],
    env_index: dict[str, int],
    state_index: dict[str, int],
    parameters: Mapping[str, Quantity],
    report: ValidationReport,
) -> CompiledRule | None:
    from vitalis.domain.mechanisms.contract import PortRole

    contract = cls.contract
    if b.transition is None:
        return None  # reported by the structure check
    ok = True
    for label, name in (("source", b.transition.source), ("target", b.transition.target)):
        if name not in state_index:
            report.error(
                "transition.unknown_state",
                f"'{b.ref}': {label} state '{name}' is not a state of '{unit.name}'",
                b.ref,
            )
            ok = False
    inputs: list[tuple[str, bool, int]] = []
    outputs: list[tuple[str, int]] = []
    for port in contract.ports:
        for pb in b.ports.get(port.name, []):
            k = _key(pb.entity_id, pb.variable)
            produced = port.role is PortRole.PRODUCED
            if k in var_index:
                var = unit_vars[var_index[k]]
                unit_text, shared, idx = var.unit, False, var_index[k]
                if produced and var.kind is not StateKind.CONTINUOUS:
                    report.error(
                        "rule.output_kind",
                        f"'{b.ref}': port '{port.name}' writes '{var.label}', which is not "
                        "continuous",
                        b.ref,
                    )
                    ok = False
            elif k in env_index and not produced:
                unit_text, shared, idx = env_vars[env_index[k]].unit, True, env_index[k]
            else:
                where = "a numeric variable of the unit or its compartments" + (
                    "" if produced else ", or an environment variable"
                )
                report.error(
                    "population.port_location",
                    f"'{b.ref}': port '{port.name}' must bind {where}",
                    b.ref,
                )
                ok = False
                continue
            if not parse_unit(unit_text).is_dimensionless:
                report.error(
                    "units.incompatible",
                    f"'{b.ref}': port '{port.name}' needs a dimensionless (relative) variable, "
                    f"got '{unit_text}'",
                    b.ref,
                )
                ok = False
            inputs.append((port.name, shared, idx))
            if produced:
                outputs.append((port.name, idx))
    if not ok:
        return None
    setup = MechanismSetup(
        binding_id=b.id,
        binding_ref=b.ref,
        contract=contract,
        representation=Representation.UNIT_POPULATION,
        ports={},
        parameters=dict(parameters),
    )
    sub = cls.validate(setup)
    report.extend(sub)
    if not sub.is_valid:
        return None
    return CompiledRule(
        binding_id=b.id,
        binding_ref=b.ref,
        mechanism=cls(setup),
        source=state_index[b.transition.source],
        target=state_index[b.transition.target],
        inputs=tuple(inputs),
        outputs=tuple(outputs),
    )


def _order_rules(
    rules: list[CompiledRule],
    transitions: list[CompiledTransition],
    states: tuple[str, ...],
    unit_vars: list[UnitVariable],
    report: ValidationReport,
) -> list[CompiledRule]:
    """Dependency order per trigger (a rule runs after those whose outputs it reads)."""
    for r in rules:
        if not any(t.source == r.source and t.target == r.target for t in transitions):
            report.error(
                "rule.no_transition",
                f"'{r.binding_ref}' acts on '{states[r.source]}' -> '{states[r.target]}', "
                "but no transition makes that change",
                r.binding_ref,
            )
    ordered: list[CompiledRule] = []
    for trigger in sorted({(r.source, r.target) for r in rules}):
        group = [r for r in rules if (r.source, r.target) == trigger]
        writers: dict[int, CompiledRule] = {}
        for r in group:
            for _port, idx in r.outputs:
                if idx in writers and writers[idx] is not r:
                    report.error(
                        "rule.conflict",
                        f"'{writers[idx].binding_ref}' and '{r.binding_ref}' both write "
                        f"'{unit_vars[idx].label}' on the same transition",
                        r.binding_ref,
                    )
                writers[idx] = r
        done: list[CompiledRule] = []
        pending = list(group)
        while pending:
            ready = [
                r
                for r in pending
                if all(
                    shared or idx not in writers or writers[idx] is r or writers[idx] in done
                    for _p, shared, idx in r.inputs
                )
            ]
            if not ready:
                report.error(
                    "rule.cycle",
                    "transition rules depend on each other in a cycle: "
                    + ", ".join(r.binding_ref for r in pending),
                    pending[0].binding_ref,
                )
                break
            done += ready
            pending = [r for r in pending if r not in ready]
        ordered += done
    return ordered


def _compile_updates(
    binding: Any,
    unit_vars: list[UnitVariable],
    var_index: dict[str, int],
    overrides: Mapping[tuple[UUID, str], Quantity],
    report: ValidationReport,
) -> tuple[CompiledUpdate, ...] | None:
    out: list[CompiledUpdate] = []
    ok = True
    for up in binding.transition.updates:
        ref = f"{binding.ref}.{up.name}"
        k = _key(up.entity_id, up.variable)
        if k not in var_index:
            report.error(
                "transition.update_target",
                f"update '{ref}' must change a numeric variable of the unit or its compartments",
                binding.ref,
            )
            ok = False
            continue
        var = unit_vars[var_index[k]]
        q = overrides.get((binding.id, up.name), up.value)
        try:
            if up.operation == "multiply":
                if var.kind in (StateKind.COUNT, StateKind.BOOLEAN):
                    raise UnitError(f"a {var.kind.value} variable cannot be multiplied")
                if not q.parsed_unit.is_dimensionless:
                    raise UnitError("a multiply update needs a dimensionless factor")
                value_si = q.to("1").value
            else:
                value = q.to(var.unit).value
                if var.kind is StateKind.BOOLEAN and (up.operation != "set" or value not in (0, 1)):
                    raise UnitError("a boolean variable can only be set to 0 or 1")
                if var.kind is StateKind.COUNT and not float(value).is_integer():
                    raise UnitError("a count variable changes by whole numbers")
                value_si = value * var.factor
        except UnitError as exc:
            report.error("transition.update_value", f"update '{ref}': {exc}", binding.ref)
            ok = False
            continue
        if not math.isfinite(value_si):
            report.error("transition.update_value", f"update '{ref}' is not finite", binding.ref)
            ok = False
            continue
        out.append(CompiledUpdate(up.name, var_index[k], up.operation, value_si))
    return tuple(out) if ok else None


def _zero_rate_exits(
    transitions: list[CompiledTransition],
    bridges: list[CompiledUnitBridge],
    env_rules: list[CompiledEnvironmentRule],
    env_vars: list[EnvironmentVariable],
    report: ValidationReport,
) -> set[int]:
    """Hazard exits whose rate is zero at time zero once shared bridges are evaluated on
    the starting environment (after environment rules). A competing exit that never
    fires at the start does not change the equilibrium of the others (decision D8)."""
    try:
        env0 = evaluate_environment_rules(
            env_rules, [v.initial_si for v in env_vars], [v.non_negative for v in env_vars]
        )
    except ValueError as exc:
        report.error("environment_rule.non_finite", str(exc), None)
        return set()
    zero: set[int] = set()
    for k, tr in enumerate(transitions):
        shared = [b for b in bridges if b.transition == k and b.shared]
        if not shared or tr.mechanism.timing != "hazard":
            continue
        p = dict(tr.mechanism.params)
        for b in shared:
            y = b.mapping(np.array([env0[b.source]]))
            lo = b.lower_si if b.lower_si is not None else (0.0 if b.non_negative else None)
            if lo is not None or b.upper_si is not None:
                y = np.clip(y, lo, b.upper_si)
            p[b.parameter] = float(y[0])
        if math.isinf(tr.mechanism.mean_duration(p)):
            zero.add(k)
    return zero


def _check_stationary(
    transitions: list[CompiledTransition],
    states: tuple[str, ...],
    unit_vars: list[UnitVariable],
    report: ValidationReport,
    where: UUID,
    zero: set[int] | None = None,
) -> tuple[int, ...]:
    """The stationary start needs one closed cycle through the occupied states: from the
    first state, every state reached has exactly one exit that can fire at time zero.
    States off that cycle are empty at equilibrium; they must be reachable only through
    exits that cannot fire at time zero (``zero``). Returns the exit per state (-1 for
    an empty state), or () when the start is not possible (errors reported)."""
    zero = zero or set()
    successor: dict[int, int] = {}
    chosen: dict[int, int] = {}
    for i in range(len(states)):
        exits = []
        for k, tr in enumerate(transitions):
            if tr.source != i or k in zero:
                continue
            if tr.mechanism.timing == "threshold":
                assert tr.watch is not None
                x = np.array([unit_vars[tr.watch].initial_si])
                if bool(tr.mechanism.met(x, tr.mechanism.params)[0]):
                    report.error(
                        "population.stationary_unsupported",
                        f"threshold exit '{tr.binding_ref}' is already met by the initial "
                        "values; a stationary start cannot include it",
                        where,
                    )
                    return ()
                continue
            exits.append((k, tr))
        if len(exits) == 1:
            successor[i] = exits[0][1].target
            chosen[i] = exits[0][0]
    on_cycle: list[int] = []
    state = 0
    while state not in on_cycle:
        on_cycle.append(state)
        if state not in successor:
            n = sum(
                1
                for k, tr in enumerate(transitions)
                if tr.source == state and k not in zero and tr.mechanism.timing != "threshold"
            )
            report.error(
                "population.stationary_unsupported",
                f"a stationary start needs exactly one transition out of every state; "
                f"'{states[state]}' has {n}. Set the population's 'initial_state' to a "
                "named state instead",
                where,
            )
            return ()
        tr = transitions[chosen[state]]
        mean = tr.mechanism.mean_duration(tr.mechanism.params)
        if not math.isfinite(mean) or mean <= 0:
            report.error(
                "population.stationary_unsupported",
                f"a stationary start needs a finite mean duration in every state; "
                f"'{tr.binding_ref}' has none at time zero (check its hazard multiplier)",
                where,
            )
            return ()
        state = successor[state]
    if state != 0:
        report.error(
            "population.stationary_unsupported",
            "a stationary start needs the transitions to form one cycle through every state",
            where,
        )
        return ()
    if len(on_cycle) != len(states):
        # States off the cycle must not be fed by an exit that can fire at time zero.
        for k, tr in enumerate(transitions):
            if tr.source in on_cycle and tr.target not in on_cycle and k not in zero:
                report.error(
                    "population.stationary_unsupported",
                    "a stationary start needs the transitions to form one cycle through "
                    "every state",
                    where,
                )
                return ()
        if not zero:
            report.error(
                "population.stationary_unsupported",
                "a stationary start needs the transitions to form one cycle through every state",
                where,
            )
            return ()
        return tuple(chosen[i] if i in on_cycle else -1 for i in range(len(states)))
    return ()


def stationary_weights(model: CompiledUnitPopulation) -> list[float]:
    """Stationary probability of each state: mean duration over mean cycle length.
    States that are empty at equilibrium (``stationary_exits`` -1) get zero."""
    means = [0.0] * len(model.states)
    if model.stationary_exits:
        for s, k in enumerate(model.stationary_exits):
            if k >= 0:
                tr = model.transitions[k]
                means[s] = tr.mechanism.mean_duration(tr.mechanism.params)
        total = sum(means)
        return [m / total for m in means]
    for tr in model.transitions:
        if tr.mechanism.timing == "hazard":
            means[tr.source] = tr.mechanism.mean_duration(tr.mechanism.params)
    total = sum(means)
    return [m / total for m in means]


def _compile_environment_rule(
    b: Any,
    cls: type[EnvironmentRuleMechanism],
    env_vars: list[EnvironmentVariable],
    env_index: dict[str, int],
    parameters: Mapping[str, Quantity],
    report: ValidationReport,
) -> CompiledEnvironmentRule | None:
    from vitalis.domain.mechanisms.contract import PortRole

    if b.transition is not None:
        return None  # reported by the structure check
    ok = True
    inputs: list[tuple[str, int]] = []
    outputs: list[tuple[str, int]] = []
    for port in cls.contract.ports:
        for pb in b.ports.get(port.name, []):
            k = _key(pb.entity_id, pb.variable)
            if k not in env_index:
                report.error(
                    "population.port_location",
                    f"'{b.ref}': port '{port.name}' must bind an environment variable",
                    b.ref,
                )
                ok = False
                continue
            var = env_vars[env_index[k]]
            if not parse_unit(var.unit).is_dimensionless:
                report.error(
                    "units.incompatible",
                    f"'{b.ref}': port '{port.name}' needs a dimensionless (relative) variable, "
                    f"got '{var.unit}'",
                    b.ref,
                )
                ok = False
            if port.role is PortRole.PRODUCED:
                outputs.append((port.name, env_index[k]))
            else:
                inputs.append((port.name, env_index[k]))
    if not ok:
        return None
    setup = MechanismSetup(
        binding_id=b.id,
        binding_ref=b.ref,
        contract=cls.contract,
        representation=Representation.UNIT_POPULATION,
        ports={},
        parameters=dict(parameters),
    )
    sub = cls.validate(setup)
    report.extend(sub)
    if not sub.is_valid:
        return None
    return CompiledEnvironmentRule(
        binding_id=b.id,
        binding_ref=b.ref,
        mechanism=cls(setup),
        inputs=tuple(inputs),
        outputs=tuple(outputs),
    )


def _order_environment_rules(
    rules: list[CompiledEnvironmentRule],
    env_vars: list[EnvironmentVariable],
    report: ValidationReport,
) -> list[CompiledEnvironmentRule]:
    """Dependency order: a rule runs after those whose outputs it reads."""
    writers: dict[int, CompiledEnvironmentRule] = {}
    for r in rules:
        for _p, idx in r.outputs:
            if idx in writers and writers[idx] is not r:
                report.error(
                    "environment_rule.conflict",
                    f"'{writers[idx].binding_ref}' and '{r.binding_ref}' both write "
                    f"'{env_vars[idx].label}'",
                    r.binding_ref,
                )
            writers[idx] = r
    done: list[CompiledEnvironmentRule] = []
    pending = list(rules)
    while pending:
        ready = [
            r
            for r in pending
            if all(
                idx not in writers or writers[idx] is r or writers[idx] in done
                for _p, idx in r.inputs
            )
        ]
        if not ready:
            report.error(
                "environment_rule.cycle",
                "environment rules depend on each other in a cycle: "
                + ", ".join(r.binding_ref for r in pending),
                pending[0].binding_ref,
            )
            break
        done += ready
        pending = [r for r in pending if r not in ready]
    return done
