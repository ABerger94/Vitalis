"""Model validation and compilation: ModelDefinition -> executable CompiledModel.

Compilation resolves every mechanism binding against an exact, registered contract
version, checks ports, entity types, parameters and units (including rate-law
dimensional analysis), assigns state-vector indices, and derives the stoichiometry
matrix and its linear conservation laws.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any
from uuid import UUID

import numpy as np
from scipy.linalg import null_space

from vitalis.domain.evidence import EVIDENCE_BACKED_STATUSES
from vitalis.domain.mechanisms.base import BoundPort, Mechanism, MechanismSetup
from vitalis.domain.mechanisms.contract import ExecutionType
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import InitialCondition, MechanismBinding, ModelDefinition
from vitalis.domain.representation import Representation, accepts_state_unit
from vitalis.domain.units import Quantity, UnitError, describe_dimensions, parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.graph.registry import GraphError
from vitalis.graph.validation import validate_graph


@dataclass(frozen=True)
class StateVariable:
    key: str  # "<entity_id>:<variable>"
    entity_id: UUID
    variable: str
    name: str
    unit: str  # display unit (from the initial condition)
    si_factor: float  # SI value = display value * si_factor


@dataclass(frozen=True)
class MechanismVersion:
    binding_id: str
    binding_ref: str
    key: str
    version: str
    contract_hash: str


@dataclass
class CompiledModel:
    model_id: UUID
    model_version: int
    model_hash: str
    representation: Representation
    variables: tuple[StateVariable, ...]
    y0: np.ndarray  # SI
    mechanisms: tuple[Mechanism, ...]
    stoichiometry: np.ndarray  # (n_variables, n_mechanisms)
    conservation_laws: np.ndarray  # (n_laws, n_variables)
    mechanism_versions: tuple[MechanismVersion, ...]
    overrides: dict[str, Any] = field(default_factory=dict)
    kernel: Any = field(default=None, repr=False)

    def __post_init__(self) -> None:
        from vitalis.simulation.kernels import FluxKernel

        if self.kernel is None:
            self.kernel = FluxKernel(self.mechanisms, self.stoichiometry)

    def index(self, ref: str | UUID) -> int:
        ref = str(ref)
        for i, v in enumerate(self.variables):
            if ref in (v.key, str(v.entity_id), v.name):
                return i
        raise KeyError(f"no state variable matches '{ref}'")

    def fluxes(self, y: np.ndarray) -> np.ndarray:
        return np.asarray(self.kernel.fluxes(y), dtype=float)

    def reference_fluxes(self, y: np.ndarray) -> np.ndarray:
        """Per-mechanism evaluation (the definition the kernel must match exactly)."""
        return np.array([m.flux(y) for m in self.mechanisms], dtype=float)

    def propensities(self, y: np.ndarray) -> np.ndarray:
        return np.asarray(self.kernel.propensities(y), dtype=float)

    def rhs(self, _t: float, y: np.ndarray) -> np.ndarray:
        return np.asarray(self.kernel.rhs(y), dtype=float)


def _key(entity_id: UUID, variable: str) -> str:
    return f"{entity_id}:{variable}"


def _apply_overrides(
    model: ModelDefinition,
    parameter_overrides: Mapping[str, Quantity],
    initial_overrides: Mapping[str, Quantity],
    report: ValidationReport,
) -> tuple[dict[UUID, dict[str, Quantity]], dict[str, InitialCondition]]:
    params = {bid: dict(b.parameters) for bid, b in model.bindings.items()}
    for ref, q in parameter_overrides.items():
        binding_ref, _, pname = ref.rpartition(".")
        try:
            binding = model.find_binding(binding_ref)
        except KeyError as exc:
            report.error("override.unknown_binding", str(exc), ref)
            continue
        params[binding.id][pname] = q

    initial: dict[str, InitialCondition] = {}
    for ic in model.initial_conditions:
        k = _key(ic.entity_id, ic.variable)
        if k in initial:
            report.error("initial.duplicate", f"duplicate initial condition for {k}", ic.entity_id)
        initial[k] = ic
    for ref, q in initial_overrides.items():
        entity_ref, _, variable = ref.partition(":")
        try:
            entity = model.graph.resolve_entity(entity_ref)
        except GraphError as exc:
            report.error("override.unknown_entity", str(exc), ref)
            continue
        var = variable or "amount"
        if var not in entity.state_schema:
            available = ", ".join(f"'{entity.name}:{v}'" for v in entity.state_schema) or "none"
            report.error(
                "override.unknown_variable",
                f"initial override '{ref}': '{entity.name}' has no state variable '{var}' "
                f"(available: {available})",
                ref,
            )
            continue
        existing = initial.get(_key(entity.id, var))
        initial[_key(entity.id, var)] = (
            existing.model_copy(update={"value": q})
            if existing is not None and existing.distribution is not None
            else InitialCondition(entity_id=entity.id, variable=var, value=q)
        )
    return params, initial


def reject_distributions(initial: Mapping[str, InitialCondition], report: ValidationReport) -> None:
    """Initial distributions are a unit-population feature."""
    for k, ic in initial.items():
        if ic.distribution is not None:
            report.error(
                "initial.distribution_unsupported",
                f"'{k}' has a per-unit initial distribution; only unit populations take one",
                ic.entity_id,
            )


def _check_binding_structure(
    model: ModelDefinition,
    binding: MechanismBinding,
    registry: MechanismRegistry,
    report: ValidationReport,
) -> bool:
    ref = binding.ref
    if not registry.has(binding.mechanism_key, binding.mechanism_version):
        report.error(
            "mechanism.not_registered",
            f"mechanism {binding.mechanism_key}@{binding.mechanism_version} is not registered",
            ref,
        )
        return False
    contract = registry.get(binding.mechanism_key, binding.mechanism_version).contract
    ok = True
    is_transition = contract.execution_type in (
        ExecutionType.STATE_TRANSITION,
        ExecutionType.TRANSITION_RULE,
    )
    if is_transition and binding.transition is None:
        report.error(
            "mechanism.transition_missing",
            f"'{ref}': a state-transition mechanism needs a transition (source and target state)",
            ref,
        )
        ok = False
    elif not is_transition and binding.transition is not None:
        report.error(
            "mechanism.transition_unexpected",
            f"'{ref}': {contract.key} is not a state transition; remove its transition",
            ref,
        )
        ok = False
    for pname in binding.ports:
        if contract.port(pname) is None:
            report.error("mechanism.port_unknown", f"contract has no port '{pname}'", ref)
            ok = False
    for port in contract.ports:
        bound = binding.ports.get(port.name, [])
        if len(bound) < port.min_bindings or (
            port.max_bindings is not None and len(bound) > port.max_bindings
        ):
            report.error(
                "mechanism.port_cardinality",
                f"port '{port.name}' has {len(bound)} bindings; expected "
                f"{port.min_bindings}..{'n' if port.max_bindings is None else port.max_bindings}",
                ref,
            )
            ok = False
        for pb in bound:
            if not model.graph.has_entity(pb.entity_id):
                report.error(
                    "mechanism.port_missing_entity",
                    f"port '{port.name}' references missing entity {pb.entity_id}",
                    ref,
                )
                ok = False
                continue
            entity = model.graph.get_entity(pb.entity_id)
            if port.accepted_entity_types and entity.entity_type not in port.accepted_entity_types:
                report.error(
                    "mechanism.port_entity_type",
                    f"port '{port.name}' does not accept '{entity.name}' ({entity.entity_type})",
                    ref,
                )
                ok = False
            if pb.variable not in entity.state_schema:
                report.error(
                    "mechanism.port_unknown_variable",
                    f"entity '{entity.name}' has no state variable '{pb.variable}'",
                    ref,
                )
                ok = False
    for ev in binding.evidence_ids:
        if not model.graph.has_evidence(ev):
            report.error("evidence.missing", f"binding cites missing evidence {ev}", ref)
    if not binding.evidence_ids and binding.evidence_status in EVIDENCE_BACKED_STATUSES:
        report.warning(
            "evidence.status_without_evidence",
            f"binding '{ref}' is marked '{binding.evidence_status.value}' but cites no evidence",
            ref,
        )
    if not binding.evidence_ids:
        report.info(
            "mechanism.unsupported_by_evidence",
            f"binding '{ref}' cites no evidence; status '{binding.evidence_status.value}'",
            ref,
        )
    return ok


def _compile(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation | None,
    parameter_overrides: Mapping[str, Quantity],
    initial_overrides: Mapping[str, Quantity],
) -> tuple[ValidationReport, CompiledModel | None]:
    report = validate_graph(model.graph)
    params, initial = _apply_overrides(model, parameter_overrides, initial_overrides, report)
    reject_distributions(initial, report)

    for k, ic in initial.items():
        if not model.graph.has_entity(ic.entity_id):
            report.error("initial.missing_entity", f"initial condition for missing entity {k}", k)
        elif ic.variable not in model.graph.get_entity(ic.entity_id).state_schema:
            report.error("initial.unknown_variable", f"no state variable for {k}", k)

    binding_ids = set(model.bindings)
    for r in model.graph.relationships:
        if r.mechanism_id is not None and r.mechanism_id not in binding_ids:
            report.error(
                "relationship.missing_mechanism",
                f"relationship references missing mechanism binding {r.mechanism_id}",
                r.id,
            )

    structural_ok = all(
        [_check_binding_structure(model, b, registry, report) for b in model.bindings.values()]
    )
    if representation is None or not structural_ok or not report.is_valid:
        return report, None

    # -- state variables -----------------------------------------------------------------
    used: set[str] = set()
    for b in model.bindings.values():
        for bound in b.ports.values():
            used.update(_key(pb.entity_id, pb.variable) for pb in bound)
    used.update(k for k in initial if model.graph.has_entity(initial[k].entity_id))

    variables: list[StateVariable] = []
    y0: list[float] = []
    for k in sorted(
        used,
        key=lambda k: (model.graph.get_entity(UUID(k.split(":")[0])).name, k),
    ):
        entity_id_str, variable = k.split(":", 1)
        entity = model.graph.get_entity(UUID(entity_id_str))
        found = initial.get(k)
        if found is None:
            report.error(
                "initial.missing", f"no initial condition for '{entity.name}.{variable}'", entity.id
            )
            continue
        ic = found
        unit = ic.value.parsed_unit
        if not accepts_state_unit(representation, unit):
            report.error(
                "units.representation_mismatch",
                f"'{entity.name}' initial value {ic.value} {describe_dimensions(unit.dimensions)} "
                f"is not valid for representation '{representation.value}'",
                entity.id,
            )
            continue
        spec = entity.state_schema[variable]
        if spec.unit is not None:
            try:
                parse_unit(spec.unit).conversion_factor_to(unit)
            except UnitError as exc:
                report.error("units.state_schema_mismatch", f"'{entity.name}': {exc}", entity.id)
                continue
        if spec.non_negative and ic.value.value < 0:
            report.error("initial.negative", f"'{entity.name}' must be non-negative", entity.id)
        if representation is Representation.COUNT and not float(ic.value.value).is_integer():
            report.error(
                "initial.non_integer_count", f"'{entity.name}' count must be integer", entity.id
            )
        name = entity.name if variable == "amount" else f"{entity.name}.{variable}"
        variables.append(
            StateVariable(
                key=k,
                entity_id=entity.id,
                variable=variable,
                name=name,
                unit=ic.value.unit,
                si_factor=unit.factor,
            )
        )
        y0.append(ic.value.to_si())
    if not report.is_valid:
        return report, None
    index = {v.key: i for i, v in enumerate(variables)}

    # -- mechanisms ----------------------------------------------------------------------
    setups: list[tuple[type[Mechanism], MechanismSetup]] = []
    for b in sorted(model.bindings.values(), key=lambda b: (b.ref, str(b.id))):
        cls = registry.get(b.mechanism_key, b.mechanism_version)
        ports: dict[str, tuple[BoundPort, ...]] = {}
        for pname, bound in b.ports.items():
            ports[pname] = tuple(
                BoundPort(
                    state_index=index[_key(pb.entity_id, pb.variable)],
                    stoichiometry=pb.stoichiometry,
                    unit=parse_unit(variables[index[_key(pb.entity_id, pb.variable)]].unit),
                    entity_type=model.graph.get_entity(pb.entity_id).entity_type,
                    entity_name=model.graph.get_entity(pb.entity_id).name,
                )
                for pb in bound
            )
        for port in cls.contract.ports:
            ports.setdefault(port.name, ())
        setup = MechanismSetup(
            binding_id=b.id,
            binding_ref=b.ref,
            contract=cls.contract,
            representation=representation,
            ports=ports,
            parameters=params[b.id],
        )
        report.extend(cls.validate(setup))
        setups.append((cls, setup))
    if not report.is_valid:
        return report, None

    mechanisms = tuple(cls(setup) for cls, setup in setups)
    n = len(variables)
    stoich = (
        np.column_stack([m.stoichiometry_column(n) for m in mechanisms])
        if mechanisms
        else np.zeros((n, 0))
    )
    laws = null_space(stoich.T).T if n else np.zeros((0, 0))
    # Clean numerical noise so laws read naturally (e.g. [1, 1, 0]).
    laws[np.abs(laws) < 1e-12] = 0.0

    compiled = CompiledModel(
        model_id=model.id,
        model_version=model.version,
        model_hash=model.content_hash(),
        representation=representation,
        variables=tuple(variables),
        y0=np.array(y0, dtype=float),
        mechanisms=mechanisms,
        stoichiometry=stoich,
        conservation_laws=laws,
        mechanism_versions=tuple(
            MechanismVersion(
                binding_id=str(s.binding_id),
                binding_ref=s.binding_ref,
                key=s.contract.key,
                version=s.contract.version,
                contract_hash=s.contract.content_hash,
            )
            for _, s in setups
        ),
        overrides={
            "parameters": {k: q.model_dump(mode="json") for k, q in parameter_overrides.items()},
            "initial": {k: q.model_dump(mode="json") for k, q in initial_overrides.items()},
        },
    )
    return report, compiled


def validate_model(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation | None = None,
) -> ValidationReport:
    """Validate structure; with a representation, also units and rate laws."""
    if representation is Representation.CELL_POPULATION:
        from vitalis.simulation.agents.compiler import compile_population_model

        report, _ = compile_population_model(model, registry)
        return report
    if representation is Representation.UNIT_POPULATION:
        from vitalis.simulation.units.compiler import compile_unit_model

        report, _ = compile_unit_model(model, registry)
        return report
    report, _ = _compile(model, registry, representation, {}, {})
    if model.bridges:
        report.error(
            "bridge.unsupported_representation",
            "scale bridges couple molecular state to cells; they need the cell-population "
            "representation",
        )
    return report


def compile_model(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> CompiledModel:
    """Compile or raise :class:`ModelValidationError` with the complete report.

    ``parameter_overrides`` keys are ``"<binding label or id>.<parameter>"``;
    ``initial_overrides`` keys are ``"<entity name or id>[:<variable>]"``.
    """
    if representation in (Representation.CELL_POPULATION, Representation.UNIT_POPULATION):
        raise ValueError("use vitalis.simulation.factory.compile_for for cell and unit populations")
    report, compiled = _compile(
        model, registry, representation, parameter_overrides or {}, initial_overrides or {}
    )
    report.raise_if_invalid(f"model '{model.name}' v{model.version}")
    assert compiled is not None
    return compiled
