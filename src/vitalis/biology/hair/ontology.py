"""Follicle anatomy as a compartment graph, and per-follicle structural state.

The anatomy is the ontology of the alopecia technical specification (§4): follicular
epithelial, mesenchymal, supporting and immune entities in named compartments. It is
anatomical labelling, not a mechanism: each compartment is an entity that the follicle
``contains`` (directly or through another compartment), and none of them carries
dynamics until a mechanism needs it (decision D6). No follicle has to contain every
entity: callers choose the compartments and cell populations they need.

The structural state (the hook for androgenetic alopecia, milestone A4) is a set of
per-follicle numeric variables expressed *relative to the follicle's own starting
value* (so no absolute size is asserted here): follicle diameter, hair-shaft diameter
and an anagen-duration modifier, plus a count of completed cycles. They change only
when the follicle re-enters anagen (the ``latency_exit`` transition), by factors the
caller supplies; the anagen-duration modifier scales anagen's mean and SD through a
scale bridge. Absolute calibration and the factors themselves belong to A4.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from vitalis.biology.hair.cycle import R2_ANAGEN, halloy_2000
from vitalis.domain.bridges import (
    BridgeAggregation,
    BridgeMapping,
    MappingKind,
    ScaleBridge,
)
from vitalis.domain.entities import (
    BiologicalEntity,
    EntityType,
    StateKind,
    StateVariableSpec,
)
from vitalis.domain.evidence import EvidenceStatus
from vitalis.domain.identifiers import stable_id
from vitalis.domain.model import ModelDefinition, PortBinding, StateTransition, StateUpdate
from vitalis.domain.units import Q, Quantity

FOLLICLE = "Follicle"


@dataclass(frozen=True)
class Compartment:
    name: str
    parent: str  # FOLLICLE or another compartment
    entity_type: str
    description: str


#: Spec §4 compartments of a follicle, outermost first.
COMPARTMENTS: tuple[Compartment, ...] = (
    Compartment("Bulge", FOLLICLE, EntityType.STRUCTURE, "Stem-cell niche of the upper follicle"),
    Compartment("Hair germ", FOLLICLE, EntityType.STRUCTURE, "Progenitor cluster below the bulge"),
    Compartment("Bulb", FOLLICLE, EntityType.STRUCTURE, "Lower follicle: matrix and papilla"),
    Compartment("Matrix", "Bulb", EntityType.STRUCTURE, "Proliferative epithelium of the bulb"),
    Compartment("Dermal papilla", "Bulb", EntityType.STRUCTURE, "Mesenchymal cluster at the base"),
    Compartment("Outer root sheath", FOLLICLE, EntityType.STRUCTURE, "Outer epithelial layer"),
    Compartment("Inner root sheath", FOLLICLE, EntityType.STRUCTURE, "Inner epithelial layer"),
    Compartment("Hair shaft", FOLLICLE, EntityType.STRUCTURE, "The keratinized fibre"),
    Compartment(
        "Dermal sheath", FOLLICLE, EntityType.STRUCTURE, "Mesenchymal sheath of the follicle"
    ),
    Compartment(
        "Sebaceous gland", FOLLICLE, EntityType.STRUCTURE, "Gland of the pilosebaceous unit"
    ),
    Compartment(
        "Perifollicular tissue",
        FOLLICLE,
        EntityType.TISSUE,
        "Dermis around the follicle: fibroblasts, vessels, nerves and immune cells",
    ),
)


@dataclass(frozen=True)
class CellPopulation:
    name: str
    compartment: str
    group: str  # spec §4 group: epithelial, mesenchymal, supporting, immune


#: Spec §4 cell populations, by compartment.
CELL_POPULATIONS: tuple[CellPopulation, ...] = (
    CellPopulation("Follicular epithelial stem cells", "Bulge", "epithelial"),
    CellPopulation("Hair germ progenitors", "Hair germ", "epithelial"),
    CellPopulation("Transit-amplifying matrix cells", "Matrix", "epithelial"),
    CellPopulation("Outer root sheath keratinocytes", "Outer root sheath", "epithelial"),
    CellPopulation("Inner root sheath cells", "Inner root sheath", "epithelial"),
    CellPopulation("Dermal papilla cells", "Dermal papilla", "mesenchymal"),
    CellPopulation("Dermal sheath cells", "Dermal sheath", "mesenchymal"),
    CellPopulation("Perifollicular fibroblasts", "Perifollicular tissue", "mesenchymal"),
    CellPopulation("Sebocytes", "Sebaceous gland", "supporting"),
    CellPopulation("CD4+ T cells", "Perifollicular tissue", "immune"),
    CellPopulation("CD8+ T cells", "Perifollicular tissue", "immune"),
    CellPopulation("Regulatory T cells", "Perifollicular tissue", "immune"),
    CellPopulation("Dendritic cells", "Perifollicular tissue", "immune"),
    CellPopulation("Macrophages", "Perifollicular tissue", "immune"),
    CellPopulation("Mast cells", "Perifollicular tissue", "immune"),
    CellPopulation("Neutrophils", "Perifollicular tissue", "immune"),
)


def _follicle(model: ModelDefinition) -> BiologicalEntity:
    return model.graph.resolve_entity(FOLLICLE)


def add_anatomy(
    model: ModelDefinition,
    *,
    compartments: Iterable[str] | None = None,
    cell_populations: Iterable[str] | None = None,
) -> dict[str, BiologicalEntity]:
    """Add follicle compartments (default: all) and cell populations (default: none).

    A compartment's parents are added with it; a cell population brings its
    compartment. Returns the added entities by name. Entities carry no state variables:
    they are structure for mechanisms added later."""
    g = model.graph
    follicle = _follicle(model)
    by_name = {c.name: c for c in COMPARTMENTS}
    cells = {c.name: c for c in CELL_POPULATIONS}
    wanted = list(by_name) if compartments is None else list(compartments)
    chosen_cells = [] if cell_populations is None else list(cell_populations)
    for name in [*wanted, *chosen_cells]:
        if name not in by_name and name not in cells:
            raise KeyError(f"unknown compartment or cell population '{name}'")
    wanted += [cells[c].compartment for c in chosen_cells]
    needed: list[str] = []
    for name in wanted:
        chain = []
        while name != FOLLICLE:
            chain.append(name)
            name = by_name[name].parent
        for n in reversed(chain):
            if n not in needed:
                needed.append(n)
    added: dict[str, BiologicalEntity] = {}
    existing = {e.name: e for e in g.entities}
    for c in COMPARTMENTS:
        if c.name not in needed or c.name in existing:
            continue
        entity = g.add_entity(
            BiologicalEntity(
                id=stable_id(f"entity:hair:compartment:{c.name}"),
                entity_type=c.entity_type,
                name=c.name,
                description=c.description,
                biological_scale="tissue",
            )
        )
        parent = follicle if c.parent == FOLLICLE else (added.get(c.parent) or existing[c.parent])
        g.connect(parent, "contains", entity)
        added[c.name] = entity
    for cp in CELL_POPULATIONS:
        if cp.name not in chosen_cells or cp.name in existing:
            continue
        entity = g.add_entity(
            BiologicalEntity(
                id=stable_id(f"entity:hair:cells:{cp.name}"),
                entity_type=EntityType.CELL_TYPE,
                name=cp.name,
                description=f"{cp.group.capitalize()} cell population",
            )
        )
        g.connect(added.get(cp.compartment) or existing[cp.compartment], "contains", entity)
        added[cp.name] = entity
    return added


#: Relative structural variables: name -> (entity, kind, description).
STRUCTURAL_VARIABLES: dict[str, tuple[str, StateKind, str]] = {
    "diameter": (
        FOLLICLE,
        StateKind.CONTINUOUS,
        "Follicle diameter relative to its starting value",
    ),
    "anagen_modifier": (
        FOLLICLE,
        StateKind.CONTINUOUS,
        "Multiplies the follicle's anagen mean and SD (1: the healthy R2 durations)",
    ),
    "cycles": (FOLLICLE, StateKind.COUNT, "Re-entries into anagen since the start"),
    "shaft_diameter": (
        "Hair shaft",
        StateKind.CONTINUOUS,
        "Hair-shaft diameter relative to its starting value",
    ),
}

ANAGEN_SCALING_ASSUMPTION = (
    "ASSUMPTION: a follicle's anagen-duration modifier scales the mean and SD of its "
    "anagen duration together (constant coefficient of variation)."
)


def add_structural_state(
    model: ModelDefinition,
    *,
    diameter_factor: Quantity | None = None,
    shaft_factor: Quantity | None = None,
    anagen_factor: Quantity | None = None,
) -> ModelDefinition:
    """Give every follicle relative structural state, updated at re-entry into anagen.

    Each factor (dimensionless) multiplies its variable whenever the follicle re-enters
    anagen; ``None`` leaves it unchanged (no update). ``cycles`` always counts the
    re-entries. The anagen binding moves to the bridgeable contract (1.1.0) and takes
    its mean and SD from ``anagen_modifier`` through a scale bridge; with the modifier
    at 1 these are R2's values. Values are clipped at zero (variables are non-negative).
    """
    g = model.graph
    follicle = _follicle(model)
    if not any(e.name == "Hair shaft" for e in g.entities):
        add_anatomy(model, compartments=["Hair shaft"])
    for name, (entity_name, kind, description) in STRUCTURAL_VARIABLES.items():
        entity = g.resolve_entity(entity_name)
        spec = StateVariableSpec(
            name=name,
            unit="1",
            kind=kind,
            description=description,
            valid_range=(0.0, None),
            uncertainty=None
            if kind is StateKind.COUNT
            else "Relative scale; absolute calibration is milestone A4.",
        )
        g.update_entity(entity.id, state_schema={**entity.state_schema, name: spec})
        model.set_initial(entity.id, Q(0 if kind is StateKind.COUNT else 1, "1"), name)
    shaft = g.resolve_entity("Hair shaft")
    updates = [
        StateUpdate(
            name="count_cycle",
            entity_id=follicle.id,
            variable="cycles",
            operation="add",
            value=Q(1, "1"),
        )
    ]
    for name, entity, variable, factor in (
        ("diameter_change", follicle, "diameter", diameter_factor),
        ("shaft_change", shaft, "shaft_diameter", shaft_factor),
        ("anagen_change", follicle, "anagen_modifier", anagen_factor),
    ):
        if factor is not None:
            updates.append(
                StateUpdate(
                    name=name,
                    entity_id=entity.id,
                    variable=variable,
                    operation="multiply",
                    value=factor,
                )
            )
    reentry = model.find_binding("latency_exit")
    assert reentry.transition is not None
    model.bindings[reentry.id] = reentry.model_copy(
        update={"transition": reentry.transition.model_copy(update={"updates": tuple(updates)})}
    )
    anagen = model.find_binding("anagen_exit")
    sources = {k: v for k, v in anagen.parameter_sources.items() if k not in ("mean", "sd")}
    model.bindings[anagen.id] = anagen.model_copy(
        update={
            "mechanism_version": "1.1.0",
            "parameters": {k: v for k, v in anagen.parameters.items() if k not in ("mean", "sd")},
            "parameter_sources": sources,
            "assumptions": [*anagen.assumptions, ANAGEN_SCALING_ASSUMPTION],
        }
    )
    r2 = halloy_2000()
    for param, value in (("mean", R2_ANAGEN[0]), ("sd", R2_ANAGEN[1])):
        model.add_bridge(
            ScaleBridge(
                id=stable_id(f"bridge:hair:anagen_{param}"),
                label=f"anagen_{param}",
                source=PortBinding(entity_id=follicle.id, variable="anagen_modifier"),
                target_binding_id=anagen.id,
                target_parameter=param,
                mapping=BridgeMapping(
                    kind=MappingKind.LINEAR,
                    parameters={"intercept": Q(0, "month"), "slope": Q(value, "month")},
                ),
                aggregation=BridgeAggregation.PER_INDIVIDUAL,
                assumptions=(ANAGEN_SCALING_ASSUMPTION,),
                approximations=(
                    "The anagen duration responds to the modifier set at the start of the "
                    "phase; there is no within-phase change.",
                ),
                evidence_ids=(r2.id,),
                validation_status=EvidenceStatus.UNVALIDATED,
            )
        )
    return model


def structural_transition(model: ModelDefinition) -> StateTransition:
    """The re-entry transition carrying the structural updates."""
    tr = model.find_binding("latency_exit").transition
    assert tr is not None
    return tr
