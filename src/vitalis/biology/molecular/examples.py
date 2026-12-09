"""Reference molecular models used by the demo, examples and benchmark tests.

Parameter values are illustrative and documented as such; they are not fitted to a
specific enzyme or gene.
"""

from __future__ import annotations

from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.evidence import EvidenceRecord, EvidenceStatus, EvidenceType
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.units import Q

MASS_ACTION = ("vitalis.kinetics.mass_action", "1.0.0")


def _mass_action(
    label: str,
    reactants: list[BiologicalEntity],
    products: list[BiologicalEntity],
    k: str | float,
    unit: str,
    **fields: object,
) -> MechanismBinding:
    return MechanismBinding(
        label=label,
        mechanism_key=MASS_ACTION[0],
        mechanism_version=MASS_ACTION[1],
        ports={
            "reactants": [PortBinding(entity_id=e.id) for e in reactants],
            "products": [PortBinding(entity_id=e.id) for e in products],
        },
        parameters={"k": Q(float(k), unit)},
        **fields,
    )


def build_enzyme_kinetics_model() -> ModelDefinition:
    """E + S <-> ES -> E + P with elementary mass-action steps.

    Conservation laws: [E] + [ES] (total enzyme) and [S] + [ES] + [P] (total substrate).
    With the defaults, Km = (k_off + k_cat) / k_on = 11 uM and Vmax = 10 uM/s.
    """
    model = ModelDefinition(
        "Enzyme kinetics (mass action)",
        description="Elementary-step enzyme mechanism: reversible binding then catalysis.",
        assumptions=[
            "Single well-mixed compartment of constant volume.",
            "Illustrative parameter values, not fitted to a specific enzyme.",
        ],
    )
    g = model.graph
    scheme = g.add_evidence(
        EvidenceRecord(
            evidence_type=EvidenceType.ESTABLISHED_MODEL,
            title="Elementary enzyme mechanism E + S <-> ES -> E + P",
            authors=["L. Michaelis", "M. L. Menten", "G. E. Briggs", "J. B. S. Haldane"],
            supported_claims=["Reaction scheme structure"],
            limitations=["Parameter values in this model are illustrative"],
        )
    )
    enzyme = g.add_entity(
        BiologicalEntity(entity_type=EntityType.PROTEIN, name="E", description="Free enzyme")
    )
    substrate = g.add_entity(BiologicalEntity(entity_type=EntityType.METABOLITE, name="S"))
    complex_ = g.add_entity(
        BiologicalEntity(
            entity_type=EntityType.PROTEIN, name="ES", description="Enzyme-substrate complex"
        )
    )
    product = g.add_entity(BiologicalEntity(entity_type=EntityType.METABOLITE, name="P"))
    conversion = g.add_entity(BiologicalEntity(entity_type=EntityType.REACTION, name="S -> P"))

    common = {"evidence_ids": [scheme.id], "evidence_status": EvidenceStatus.PARTIALLY_SUPPORTED}
    bind = model.add_binding(
        _mass_action("binding", [enzyme, substrate], [complex_], 1e6, "1/(M*s)", **common)
    )
    model.add_binding(
        _mass_action("unbinding", [complex_], [enzyme, substrate], 1.0, "1/s", **common)
    )
    cat = model.add_binding(
        _mass_action("catalysis", [complex_], [enzyme, product], 10.0, "1/s", **common)
    )

    g.connect(enzyme, "binds", substrate, mechanism_id=bind.id, evidence_ids=[scheme.id])
    g.connect(enzyme, "catalyzes", conversion, mechanism_id=cat.id, evidence_ids=[scheme.id])
    g.connect(conversion, "consumes", substrate)
    g.connect(conversion, "produces", product)

    model.set_initial(enzyme.id, Q(1.0, "uM"))
    model.set_initial(substrate.id, Q(100.0, "uM"))
    model.set_initial(complex_.id, Q(0.0, "uM"))
    model.set_initial(product.id, Q(0.0, "uM"))
    return model


def build_birth_death_model(
    k_production: float = 1.0, k_degradation: float = 0.1
) -> ModelDefinition:
    """Constitutive mRNA production and first-order decay (discrete counts).

    Stationary distribution: Poisson with mean k_production / k_degradation.
    """
    model = ModelDefinition(
        "mRNA birth-death",
        description="Constitutive transcription and first-order mRNA degradation.",
        assumptions=["Constant gene copy number and transcription rate."],
    )
    g = model.graph
    gene = g.add_entity(BiologicalEntity(entity_type=EntityType.GENE, name="gene", state_schema={}))
    mrna = g.add_entity(BiologicalEntity(entity_type=EntityType.RNA, name="mRNA"))
    g.connect(gene, "encodes", mrna)
    model.add_binding(_mass_action("transcription", [], [mrna], k_production, "1/s"))
    model.add_binding(_mass_action("degradation", [mrna], [], k_degradation, "1/s"))
    model.set_initial(mrna.id, Q(0, "molecules"))
    return model
