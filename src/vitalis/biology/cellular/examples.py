"""Reference cell-population models used by the demo, examples and tests.

Parameter values are illustrative, chosen so that the full molecular -> cellular ->
population chain is visible within two simulated days. They are not fitted to a
particular organism.
"""

from __future__ import annotations

from vitalis.domain.bridges import BridgeMapping, MappingKind, ScaleBridge
from vitalis.domain.entities import BiologicalEntity, EntityType, Property, StateVariableSpec
from vitalis.domain.evidence import EvidenceStatus
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.units import Q, Quantity

MASS_ACTION = ("vitalis.kinetics.mass_action", "1.0.0")
UPTAKE = ("vitalis.cellular.uptake", "1.0.0")
GROWTH = ("vitalis.cellular.growth", "1.0.0")
DIVISION = ("vitalis.cellular.division", "1.0.0")
DEATH = ("vitalis.cellular.death", "1.0.0")
PASSIVE = ("vitalis.cellular.passive_transport", "1.0.0")
HILL_ACTIVATION = ("vitalis.regulation.hill_activation", "1.0.0")
HILL_REPRESSION = ("vitalis.regulation.hill_repression", "1.0.0")


def population_scaffold(
    name: str,
    *,
    population: str = "Cells",
    cell_type: str = "Cell",
    environment: str | None = "Medium",
    environment_volume: Quantity | None = None,
) -> tuple[ModelDefinition, BiologicalEntity, BiologicalEntity, BiologicalEntity | None]:
    """A model with Population -> Cell type (and an optional Environment)."""
    model = ModelDefinition(name)
    g = model.graph
    pop = g.add_entity(
        BiologicalEntity(
            entity_type=EntityType.POPULATION,
            name=population,
            state_schema={
                "count": StateVariableSpec(
                    name="count", unit="cells", description="Number of living cells"
                )
            },
        )
    )
    cell = g.add_entity(
        BiologicalEntity(
            entity_type=EntityType.CELL_TYPE,
            name=cell_type,
            state_schema={
                "volume": StateVariableSpec(name="volume", unit="fL", description="Cell volume")
            },
        )
    )
    g.connect(pop, "contains", cell)
    env = None
    if environment is not None:
        vol = environment_volume or Q(1, "uL")
        env = g.add_entity(
            BiologicalEntity(
                entity_type=EntityType.ENVIRONMENT,
                name=environment,
                properties={"volume": Property(value=vol.value, unit=vol.unit)},
            )
        )
    return model, pop, cell, env


def species(
    model: ModelDefinition,
    container: BiologicalEntity,
    name: str,
    entity_type: str = EntityType.METABOLITE,
) -> BiologicalEntity:
    e = model.graph.add_entity(BiologicalEntity(entity_type=entity_type, name=name))
    model.graph.connect(container, "contains", e)
    return e


def mass_action(
    label: str,
    reactants: list[tuple[BiologicalEntity, int]],
    products: list[tuple[BiologicalEntity, int]],
    k: Quantity,
) -> MechanismBinding:
    return MechanismBinding(
        label=label,
        mechanism_key=MASS_ACTION[0],
        mechanism_version=MASS_ACTION[1],
        ports={
            "reactants": [PortBinding(entity_id=e.id, stoichiometry=s) for e, s in reactants],
            "products": [PortBinding(entity_id=e.id, stoichiometry=s) for e, s in products],
        },
        parameters={"k": k},
    )


def hill_synthesis(
    label: str,
    mode: str,
    *,
    product: BiologicalEntity,
    regulator: BiologicalEntity,
    basal: Quantity,
    vmax: Quantity,
    K: Quantity,
    n: Quantity,
) -> MechanismBinding:
    """Gene expression regulated by ``regulator`` (``mode``: activation or repression)."""
    key = {"activation": HILL_ACTIVATION, "repression": HILL_REPRESSION}[mode]
    return MechanismBinding(
        label=label,
        mechanism_key=key[0],
        mechanism_version=key[1],
        ports={
            "product": [PortBinding(entity_id=product.id)],
            "regulator": [PortBinding(entity_id=regulator.id)],
        },
        parameters={"basal": basal, "vmax": vmax, "K": K, "n": n},
    )


def cellular(
    label: str, key: tuple[str, str], ports: dict[str, list[PortBinding]], **parameters: Quantity
) -> MechanismBinding:
    return MechanismBinding(
        label=label,
        mechanism_key=key[0],
        mechanism_version=key[1],
        ports=ports,
        parameters=parameters,
    )


def build_resource_limited_population() -> ModelDefinition:
    """Cells take up glucose, make ATP, grow, divide - and starve when glucose runs out.

    Molecular layer:  Glucose_in -> 2 ATP (glycolysis), ATP -> (maintenance)
    Cellular layer:   uptake, growth (consumes Glucose_in), size-threshold division,
                      hazard-based death
    Scale bridges:    ATP -> growth rate (Hill activation),
                      ATP -> death hazard (Hill repression: starvation)
    Population layer: count, biomass and mean cell state, competing for medium glucose
    """
    model, pop, cell, env = population_scaffold(
        "Resource-limited cell population", environment_volume=Q(0.15, "nL")
    )
    assert env is not None
    model.description = (
        "Molecular energy metabolism drives cell growth, division and "
        "survival; cells compete for a finite pool of glucose."
    )
    model.assumptions = ["Parameter values are illustrative, not fitted to an organism."]
    glc_out = species(model, env, "Glucose")
    glc_in = species(model, cell, "Glucose_in")
    atp = species(model, cell, "ATP")
    g = model.graph
    g.connect(cell, "consumes", glc_out)

    model.add_binding(mass_action("glycolysis", [(glc_in, 1)], [(atp, 2)], Q(2, "1/h")))
    model.add_binding(mass_action("ATP use", [(atp, 1)], [], Q(1, "1/h")))
    model.add_binding(
        cellular(
            "uptake",
            UPTAKE,
            {
                "external": [PortBinding(entity_id=glc_out.id)],
                "internal": [PortBinding(entity_id=glc_in.id)],
            },
            vmax=Q(4, "mM/h"),
            km=Q(0.5, "mM"),
        )
    )
    growth = model.add_binding(
        cellular(
            "growth",
            GROWTH,
            {
                "cell": [PortBinding(entity_id=cell.id, variable="volume")],
                "substrate": [PortBinding(entity_id=glc_in.id)],
            },
            ks=Q(0.2, "mM"),
            cost=Q(1, "mM"),
        )
    )
    model.add_binding(
        cellular(
            "division",
            DIVISION,
            {"cell": [PortBinding(entity_id=cell.id, variable="volume")]},
            volume_threshold=Q(100, "fL"),
            partition_cv=Q(0.1, "1"),
        )
    )
    death = model.add_binding(
        cellular(
            "death",
            DEATH,
            {"cell": [PortBinding(entity_id=cell.id, variable="volume")]},
        )
    )
    model.add_bridge(
        ScaleBridge(
            label="ATP -> growth rate",
            source=PortBinding(entity_id=atp.id),
            target_binding_id=growth.id,
            target_parameter="mu_max",
            mapping=BridgeMapping(
                kind=MappingKind.HILL,
                parameters={
                    "baseline": Q(0, "1/h"),
                    "amplitude": Q(0.4, "1/h"),
                    "K": Q(1, "mM"),
                    "n": Q(2, "1"),
                },
            ),
            assumptions=("Growth capacity saturates with the cell's energy charge.",),
            approximations=("ATP stands in for the whole energy charge (ATP/ADP/AMP).",),
            validation_status=EvidenceStatus.ARTIFICIAL,
        )
    )
    model.add_bridge(
        ScaleBridge(
            label="ATP -> death hazard",
            source=PortBinding(entity_id=atp.id),
            target_binding_id=death.id,
            target_parameter="hazard",
            mapping=BridgeMapping(
                kind=MappingKind.HILL_REPRESSION,
                parameters={
                    "baseline": Q(0.005, "1/h"),
                    "amplitude": Q(0.3, "1/h"),
                    "K": Q(0.2, "mM"),
                    "n": Q(4, "1"),
                },
            ),
            assumptions=("Energy depletion, not damage, dominates cell death.",),
            approximations=("A single threshold-like response replaces the apoptosis pathway.",),
            validation_status=EvidenceStatus.ARTIFICIAL,
        )
    )

    model.set_initial(pop.id, Q(20, "cells"), "count")
    model.set_initial(cell.id, Q(60, "fL"), "volume")
    model.set_initial(glc_out.id, Q(2, "mM"))
    model.set_initial(glc_in.id, Q(0.5, "mM"))
    model.set_initial(atp.id, Q(1.5, "mM"))
    return model


def build_stress_response_population() -> ModelDefinition:
    """The resource-limited population, challenged by a toxin it can learn to resist.

    Signalling and gene regulation: a toxin added to the medium diffuses into cells;
    intracellular toxin induces a protective enzyme (Hill activation, a simplified stress
    response). The enzyme destroys toxin and spends ATP doing so, so resistance competes
    with growth for energy.

    Cell fate: a second death mechanism, "toxicity", whose hazard is bridged from the
    intracellular toxin, competes with starvation (bridged from ATP).

    Population: cells also clear toxin from the shared medium, so a dense population
    protects its members.
    """
    model = build_resource_limited_population()
    model.name = "Stress-responsive cell population"
    model.description = (
        "Energy metabolism, growth and division (as in the resource-limited population), "
        "plus a toxin stress response: toxin entry, induced detoxification that costs ATP, "
        "and toxin-dependent death competing with starvation."
    )
    g = model.graph
    cell = next(e for e in g.entities if e.entity_type == EntityType.CELL_TYPE)
    env = next(e for e in g.entities if e.entity_type == EntityType.ENVIRONMENT)
    atp = g.resolve_entity("ATP")
    starvation = next(b for b in model.bindings.values() if b.label == "death")
    starvation.label = "starvation"
    for bridge in list(model.bridges.values()):
        if bridge.label == "ATP -> death hazard":
            del model.bridges[bridge.id]
            model.add_bridge(bridge.model_copy(update={"label": "ATP -> starvation hazard"}))

    toxin = species(model, env, "Toxin", EntityType.MOLECULE)
    toxin_in = species(model, cell, "Toxin_in", EntityType.MOLECULE)
    detox = species(model, cell, "Detox", EntityType.PROTEIN)
    model.add_binding(
        cellular(
            "toxin entry",
            PASSIVE,
            {
                "external": [PortBinding(entity_id=toxin.id)],
                "internal": [PortBinding(entity_id=toxin_in.id)],
            },
            rate=Q(2, "1/h"),
        )
    )
    model.add_binding(
        hill_synthesis(
            "stress response",
            "activation",
            product=detox,
            regulator=toxin_in,
            basal=Q(0.01, "mM/h"),
            vmax=Q(1.5, "mM/h"),
            K=Q(0.2, "mM"),
            n=Q(2, "1"),
        )
    )
    model.add_binding(mass_action("Detox turnover", [(detox, 1)], [], Q(0.3, "1/h")))
    model.add_binding(
        mass_action(
            "detoxification",
            [(toxin_in, 1), (detox, 1), (atp, 1)],
            [(detox, 1)],
            Q(4, "1/(mM^2*h)"),
        )
    )
    toxicity = model.add_binding(
        cellular("toxicity", DEATH, {"cell": [PortBinding(entity_id=cell.id, variable="volume")]})
    )
    model.add_bridge(
        ScaleBridge(
            label="toxin -> toxicity hazard",
            source=PortBinding(entity_id=toxin_in.id),
            target_binding_id=toxicity.id,
            target_parameter="hazard",
            mapping=BridgeMapping(
                kind=MappingKind.HILL,
                parameters={
                    "baseline": Q(0, "1/h"),
                    "amplitude": Q(0.6, "1/h"),
                    "K": Q(0.5, "mM"),
                    "n": Q(3, "1"),
                },
            ),
            assumptions=("Toxin damage is the only toxin-dependent cause of death.",),
            approximations=("Damage is instantaneous: no accumulated-damage memory.",),
            validation_status=EvidenceStatus.ARTIFICIAL,
        )
    )
    model.set_initial(toxin.id, Q(0, "mM"))
    model.set_initial(toxin_in.id, Q(0, "mM"))
    model.set_initial(detox.id, Q(0, "mM"))
    return model
