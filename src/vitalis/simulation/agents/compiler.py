"""Validation and compilation of cell-population models.

Model structure (all relationships are ``contains``)::

    Population ──contains──> Cell type ──contains──> intracellular species
    Environment ──contains──> environmental species        (optional)

* The population entity holds the initial number of cells (variable ``count``).
* The cell type holds a ``volume`` state variable; every cell is an individual with
  its own volume and intracellular concentrations.
* The environment holds a ``volume`` *property* and well-mixed species shared by all
  cells.

Intracellular and environmental reactions reuse the molecular mechanisms (mass action,
Michaelis-Menten) as concentration rate laws inside their compartment; cellular
mechanisms (uptake, growth, division, death) connect the compartments. Scale bridges
supply cellular parameters from molecular state.
"""

from __future__ import annotations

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
from vitalis.domain.entities import MOLECULAR_SPECIES_TYPES, BiologicalEntity, EntityType
from vitalis.domain.evidence import EVIDENCE_BACKED_STATUSES, EvidenceStatus
from vitalis.domain.mechanisms.base import BoundPort, Mechanism, MechanismSetup
from vitalis.domain.mechanisms.contract import ExecutionType, ParameterDefinition
from vitalis.domain.mechanisms.library.cellular import (
    CELL,
    ENVIRONMENT,
    CellDeath,
    CellDivision,
    CellularMechanism,
    ContinuousCellRule,
)
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation, accepts_state_unit
from vitalis.domain.units import Quantity, UnitError, parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.graph.validation import validate_graph
from vitalis.simulation.compiler import (
    MechanismVersion,
    StateVariable,
    _apply_overrides,
    _check_binding_structure,
    _key,
    reject_distributions,
)
from vitalis.simulation.kernels import FluxKernel

_VOLUME = (0, 3, 0, 0, 0, 0)
_COUNT = (0, 0, 0, 0, 1, 0)

#: Assumptions every cell-population simulation makes, recorded with each result.
REPRESENTATION_ASSUMPTIONS: tuple[str, ...] = (
    "Cells are individuals; each has its own volume and intracellular concentrations.",
    "Each cell's interior and the environment are well mixed.",
    "Growth dilutes intracellular species; amounts are conserved as volume changes.",
    "At division daughters inherit concentrations, so amounts split in proportion to volume.",
    "Dead cells are removed with their contents.",
)


@dataclass(frozen=True)
class CompiledBridge:
    bridge: ScaleBridge
    target_binding_id: UUID
    target_parameter: str
    location: str  # CELL or ENVIRONMENT
    index: int
    mapping: CompiledMapping
    output_unit: str
    target_definition: ParameterDefinition
    lower_bound_si: float | None
    upper_bound_si: float | None


@dataclass
class CompiledPopulation:
    model_id: UUID
    model_version: int
    model_hash: str
    population_id: UUID
    population_name: str
    cell_type_id: UUID
    cell_type_name: str
    environment_id: UUID | None
    cell_variables: tuple[StateVariable, ...]
    env_variables: tuple[StateVariable, ...]
    volume_index: int
    env_volume: float  # SI (m^3); 1.0 when there is no environment
    initial_cells: int
    x0: np.ndarray  # SI, one cell
    env0: np.ndarray  # SI
    cell_reactions: tuple[Mechanism, ...]
    cell_stoichiometry: np.ndarray  # (n_cell_variables, n_cell_reactions)
    env_reactions: tuple[Mechanism, ...]
    env_stoichiometry: np.ndarray
    rules: tuple[ContinuousCellRule, ...]
    division: CellDivision | None
    deaths: tuple[CellDeath, ...]
    bridges: tuple[CompiledBridge, ...]
    mechanism_versions: tuple[MechanismVersion, ...]
    overrides: dict[str, Any] = field(default_factory=dict)
    representation: Representation = Representation.CELL_POPULATION
    cell_kernel: FluxKernel | None = field(default=None, repr=False)
    env_kernel: FluxKernel | None = field(default=None, repr=False)

    def __post_init__(self) -> None:
        self.cell_kernel = FluxKernel(self.cell_reactions, self.cell_stoichiometry)
        self.env_kernel = FluxKernel(self.env_reactions, self.env_stoichiometry)

    def resolve(self, ref: str | UUID) -> tuple[str, int, StateVariable]:
        """Find a cell or environment variable by key, entity id or name."""
        ref = str(ref)
        for location, variables in ((CELL, self.cell_variables), (ENVIRONMENT, self.env_variables)):
            for i, v in enumerate(variables):
                if ref in (v.key, str(v.entity_id), v.name):
                    return location, i, v
        raise KeyError(f"no cell or environment variable matches '{ref}'")


# ------------------------------------------------------------------------------------------
def _contained_in(model: ModelDefinition, container: BiologicalEntity) -> set[UUID]:
    return {
        r.target_entity_id
        for r in model.graph.relationships
        if r.source_entity_id == container.id and r.relationship_type == "contains"
    }


def _split_bridge_overrides(
    model: ModelDefinition, overrides: Mapping[str, Quantity]
) -> tuple[dict[str, Quantity], dict[tuple[UUID, str], Quantity]]:
    labels = {b.label: b for b in model.bridges.values()}
    rest: dict[str, Quantity] = {}
    bridge_params: dict[tuple[UUID, str], Quantity] = {}
    for ref, q in overrides.items():
        prefix, _, name = ref.rpartition(".")
        if prefix in labels and name in labels[prefix].mapping.parameters:
            bridge_params[(labels[prefix].id, name)] = q
        else:
            rest[ref] = q
    return rest, bridge_params


def compile_population_model(
    model: ModelDefinition,
    registry: MechanismRegistry,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> tuple[ValidationReport, CompiledPopulation | None]:
    """Validate and compile; returns the full report and the model when valid."""
    report = validate_graph(model.graph)
    plain_overrides, bridge_overrides = _split_bridge_overrides(model, parameter_overrides or {})
    params, initial = _apply_overrides(model, plain_overrides, initial_overrides or {}, report)
    reject_distributions(initial, report)
    structural_ok = all(
        [_check_binding_structure(model, b, registry, report) for b in model.bindings.values()]
    )
    g = model.graph

    # -- compartments ----------------------------------------------------------------------
    populations = [e for e in g.entities if e.entity_type == EntityType.POPULATION]
    if len(populations) != 1:
        report.error(
            "population.count",
            f"a cell-population model needs exactly one population entity, found "
            f"{len(populations)}",
        )
        return report, None
    population = populations[0]
    cell_types = [
        g.get_entity(i)
        for i in _contained_in(model, population)
        if g.get_entity(i).entity_type in (EntityType.CELL, EntityType.CELL_TYPE)
    ]
    if len(cell_types) != 1:
        report.error(
            "population.cell_type",
            f"population '{population.name}' must contain exactly one cell type, found "
            f"{len(cell_types)}",
            population.id,
        )
        return report, None
    cell = cell_types[0]
    if "volume" not in cell.state_schema:
        report.error(
            "population.cell_volume",
            f"cell type '{cell.name}' needs a 'volume' state variable",
            cell.id,
        )
        return report, None
    environments = [e for e in g.entities if e.entity_type == EntityType.ENVIRONMENT]
    if len(environments) > 1:
        report.error("population.environment", "at most one environment entity is supported")
        return report, None
    environment = environments[0] if environments else None
    env_volume = 1.0
    if environment is not None:
        prop = environment.properties.get("volume")
        try:
            if prop is None or prop.unit is None or not isinstance(prop.value, int | float):
                raise UnitError("missing")
            vq = Quantity(value=float(prop.value), unit=prop.unit)
            if vq.parsed_unit.dimensions != _VOLUME or vq.value <= 0:
                raise UnitError("not a positive volume")
            env_volume = vq.to_si()
        except UnitError:
            report.error(
                "population.environment_volume",
                f"environment '{environment.name}' "
                "needs a positive 'volume' property with volume units",
                environment.id,
            )

    inside = _contained_in(model, cell)
    outside = _contained_in(model, environment) if environment is not None else set()
    location: dict[UUID, str] = {}
    for e in g.entities:
        if e.entity_type not in MOLECULAR_SPECIES_TYPES:
            continue
        places = [loc for loc, ids in ((CELL, inside), (ENVIRONMENT, outside)) if e.id in ids]
        if len(places) == 1:
            location[e.id] = places[0]
    location[cell.id] = CELL

    # -- initial conditions ------------------------------------------------------------------
    count_ic = initial.get(_key(population.id, "count"))
    initial_cells = 0
    if count_ic is None:
        report.error(
            "initial.missing", f"no initial cell count ('{population.name}:count')", population.id
        )
    elif (
        count_ic.value.parsed_unit.dimensions != _COUNT
        or count_ic.value.value < 0
        or not float(count_ic.value.value).is_integer()
    ):
        report.error(
            "initial.population_count",
            "initial cell count must be a non-negative "
            f"integer number of cells, got {count_ic.value}",
            population.id,
        )
    else:
        initial_cells = int(count_ic.value.value)

    used: set[str] = {_key(cell.id, "volume")}
    for b in model.bindings.values():
        for bound in b.ports.values():
            used.update(_key(pb.entity_id, pb.variable) for pb in bound)
    for k, cond in initial.items():
        if cond.entity_id != population.id and g.has_entity(cond.entity_id):
            used.add(k)
    for br in model.bridges.values():
        used.add(_key(br.source.entity_id, br.source.variable))

    cell_vars: list[StateVariable] = []
    env_vars: list[StateVariable] = []
    x0: list[float] = []
    env0: list[float] = []

    def order(k: str) -> tuple[int, str, str]:
        e = g.get_entity(UUID(k.split(":")[0])) if g.has_entity(UUID(k.split(":")[0])) else None
        return (0 if e is not None and e.id == cell.id else 1, e.name if e else "", k)

    for k in sorted(used, key=order):
        entity_id = UUID(k.split(":")[0])
        variable = k.split(":", 1)[1]
        if not g.has_entity(entity_id):
            report.error("initial.missing_entity", f"reference to missing entity {k}", k)
            continue
        entity = g.get_entity(entity_id)
        where = location.get(entity.id)
        if where is None:
            report.error(
                "population.species_location",
                f"'{entity.name}' must be contained by exactly one of the cell type "
                f"'{cell.name}' or the environment",
                entity.id,
            )
            continue
        if variable not in entity.state_schema:
            report.error(
                "initial.unknown_variable",
                f"'{entity.name}' has no variable '{variable}'",
                entity.id,
            )
            continue
        ic = initial.get(k)
        if ic is None:
            report.error(
                "initial.missing", f"no initial value for '{entity.name}.{variable}'", entity.id
            )
            continue
        unit = ic.value.parsed_unit
        is_volume = entity.id == cell.id and variable == "volume"
        if is_volume:
            if unit.dimensions != _VOLUME or ic.value.value <= 0:
                report.error(
                    "initial.cell_volume",
                    f"initial cell volume must be a positive volume, got {ic.value}",
                    entity.id,
                )
                continue
        elif not accepts_state_unit(Representation.CELL_POPULATION, unit):
            report.error(
                "units.representation_mismatch",
                f"'{entity.name}' initial value {ic.value} must be a concentration",
                entity.id,
            )
            continue
        if ic.value.value < 0:
            report.error("initial.negative", f"'{entity.name}' must be non-negative", entity.id)
        name = entity.name if variable == "amount" else f"{entity.name}.{variable}"
        sv = StateVariable(
            key=k,
            entity_id=entity.id,
            variable=variable,
            name=name,
            unit=ic.value.unit,
            si_factor=unit.factor,
        )
        if where == CELL:
            cell_vars.append(sv)
            x0.append(ic.value.to_si())
        else:
            env_vars.append(sv)
            env0.append(ic.value.to_si())
    if not structural_ok or not report.is_valid:
        return report, None
    cell_index = {v.key: i for i, v in enumerate(cell_vars)}
    env_index = {v.key: i for i, v in enumerate(env_vars)}
    volume_key = _key(cell.id, "volume")

    # -- bridges ------------------------------------------------------------------------------
    compiled_bridges: list[CompiledBridge] = []
    bridged: dict[tuple[UUID, str], Quantity] = {}
    for br in sorted(model.bridges.values(), key=lambda b: b.label):
        ref = br.label
        if br.mapping and bridge_overrides:
            new_params = {
                name: bridge_overrides.get((br.id, name), q)
                for name, q in br.mapping.parameters.items()
            }
            br = br.model_copy(
                update={"mapping": br.mapping.model_copy(update={"parameters": new_params})}
            )
        binding = model.bindings.get(br.target_binding_id)
        if binding is None:
            report.error("bridge.missing_target", f"bridge '{ref}' targets a missing binding", ref)
            continue
        contract = registry.get(binding.mechanism_key, binding.mechanism_version).contract
        pdef = contract.parameter(br.target_parameter)
        if pdef is None or not pdef.bridgeable:
            report.error(
                "bridge.target_not_bridgeable",
                f"parameter '{br.target_parameter}' of '{binding.ref}' cannot be supplied by "
                "a bridge",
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
        if skey in cell_index:
            where, idx, var = CELL, cell_index[skey], cell_vars[cell_index[skey]]
            expected = BridgeAggregation.PER_INDIVIDUAL
        elif skey in env_index:
            where, idx, var = ENVIRONMENT, env_index[skey], env_vars[env_index[skey]]
            expected = BridgeAggregation.SHARED
        else:
            report.error("bridge.missing_source", f"bridge '{ref}' reads an unknown variable", ref)
            continue
        if br.aggregation is not expected:
            report.error(
                "bridge.aggregation",
                f"bridge '{ref}' reads a {where} variable, so its aggregation must be "
                f"'{expected.value}'",
                ref,
            )
            continue
        output = check_mapping_units(br.mapping, parse_unit(var.unit), ref, report)
        if output is None:
            continue
        initial_source = initial[skey].value
        placeholder = bridge_output_quantity(br, initial_source)
        bridged[(binding.id, br.target_parameter)] = placeholder
        unit_factor = parse_unit(pdef.unit).factor if pdef.unit is not None else 1.0
        compiled_bridges.append(
            CompiledBridge(
                br,
                binding.id,
                br.target_parameter,
                where,
                idx,
                CompiledMapping(br.mapping),
                placeholder.unit,
                pdef,
                None if pdef.lower_bound is None else pdef.lower_bound * unit_factor,
                None if pdef.upper_bound is None else pdef.upper_bound * unit_factor,
            )
        )
        for ev in br.evidence_ids:
            if not model.graph.has_evidence(ev):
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

    # -- mechanisms ---------------------------------------------------------------------------
    cell_reactions: list[Mechanism] = []
    env_reactions: list[Mechanism] = []
    rules: list[ContinuousCellRule] = []
    division: list[CellDivision] = []
    deaths: list[CellDeath] = []
    versions: list[MechanismVersion] = []
    for b in sorted(model.bindings.values(), key=lambda b: (b.ref, str(b.id))):
        cls = registry.get(b.mechanism_key, b.mechanism_version)
        contract = cls.contract
        cellular = issubclass(cls, CellularMechanism)
        if contract.execution_type is not ExecutionType.REACTION_FLUX and not cellular:
            report.error(
                "mechanism.unsupported",
                f"'{b.ref}': {contract.key} cannot run in a cell population",
                b.ref,
            )
            continue
        ports: dict[str, tuple[BoundPort, ...]] = {}
        compartments: set[str] = set()
        ok = True
        for pname, bound in b.ports.items():
            bps = []
            for pb in bound:
                k = _key(pb.entity_id, pb.variable)
                where = CELL if k in cell_index else ENVIRONMENT if k in env_index else None
                if where is None:
                    ok = False
                    continue
                compartments.add(where)
                if cellular:
                    expected_loc = cls.port_locations.get(pname)  # type: ignore[attr-defined]
                    if expected_loc != where:
                        report.error(
                            "population.port_location",
                            f"'{b.ref}': port '{pname}' must bind a {expected_loc} variable",
                            b.ref,
                        )
                        ok = False
                    if pname in cls.volume_ports and k != volume_key:  # type: ignore[attr-defined]
                        report.error(
                            "population.port_location",
                            f"'{b.ref}': port '{pname}' must bind '{cell.name}.volume'",
                            b.ref,
                        )
                        ok = False
                space = cell_vars if where == CELL else env_vars
                idx = (cell_index if where == CELL else env_index)[k]
                bps.append(
                    BoundPort(
                        state_index=idx,
                        stoichiometry=pb.stoichiometry,
                        unit=parse_unit(space[idx].unit),
                        entity_type=g.get_entity(pb.entity_id).entity_type,
                        entity_name=g.get_entity(pb.entity_id).name,
                    )
                )
            ports[pname] = tuple(bps)
        for port in contract.ports:
            ports.setdefault(port.name, ())
        if not cellular:
            if volume_key in {
                _key(pb.entity_id, pb.variable) for bnd in b.ports.values() for pb in bnd
            }:
                report.error(
                    "population.port_location",
                    f"'{b.ref}': reactions cannot change cell volume",
                    b.ref,
                )
                ok = False
            if len(compartments) > 1:
                report.error(
                    "population.cross_compartment_reaction",
                    f"'{b.ref}' mixes intracellular and environmental species; use a "
                    "transport mechanism (vitalis.cellular.uptake) to move species between "
                    "compartments",
                    b.ref,
                )
                ok = False
        if not ok:
            continue
        values = dict(params[b.id])
        values.update({p: q for (bid, p), q in bridged.items() if bid == b.id})
        setup = MechanismSetup(
            binding_id=b.id,
            binding_ref=b.ref,
            contract=contract,
            representation=Representation.CELL_POPULATION
            if cellular
            else Representation.CONCENTRATION,
            ports=ports,
            parameters=values,
        )
        sub = cls.validate(setup)
        report.extend(sub)
        if not sub.is_valid:
            continue
        mech = cls(setup)
        versions.append(
            MechanismVersion(
                binding_id=str(b.id),
                binding_ref=b.ref,
                key=contract.key,
                version=contract.version,
                contract_hash=contract.content_hash,
            )
        )
        if isinstance(mech, CellDivision):
            division.append(mech)
        elif isinstance(mech, CellDeath):
            deaths.append(mech)
        elif isinstance(mech, ContinuousCellRule):
            rules.append(mech)
        elif ENVIRONMENT in compartments:
            env_reactions.append(mech)
        else:
            cell_reactions.append(mech)
    if len(division) > 1:
        report.error("population.division", "at most one division mechanism is supported")
    if not report.is_valid:
        return report, None

    def stoich(mechs: list[Mechanism], n: int) -> np.ndarray:
        if not mechs:
            return np.zeros((n, 0))
        return np.column_stack([m.stoichiometry_column(n) for m in mechs])

    compiled = CompiledPopulation(
        model_id=model.id,
        model_version=model.version,
        model_hash=model.content_hash(),
        population_id=population.id,
        population_name=population.name,
        cell_type_id=cell.id,
        cell_type_name=cell.name,
        environment_id=environment.id if environment is not None else None,
        cell_variables=tuple(cell_vars),
        env_variables=tuple(env_vars),
        volume_index=cell_index[volume_key],
        env_volume=env_volume,
        initial_cells=initial_cells,
        x0=np.array(x0, dtype=float),
        env0=np.array(env0, dtype=float),
        cell_reactions=tuple(cell_reactions),
        cell_stoichiometry=stoich(cell_reactions, len(cell_vars)),
        env_reactions=tuple(env_reactions),
        env_stoichiometry=stoich(env_reactions, len(env_vars)),
        rules=tuple(rules),
        division=division[0] if division else None,
        deaths=tuple(deaths),
        bridges=tuple(compiled_bridges),
        mechanism_versions=tuple(versions),
        overrides={
            "parameters": {
                k: q.model_dump(mode="json") for k, q in (parameter_overrides or {}).items()
            },
            "initial": {k: q.model_dump(mode="json") for k, q in (initial_overrides or {}).items()},
        },
    )
    return report, compiled
