"""Healthy human scalp hair follicle cycle (Alopecia campaign, Sprint A2).

Each follicle cycles anagen -> catagen -> telogen -> latency -> anagen (decision D1).
The telogen club hair is shed at the telogen -> latency transition (the ``shedding``
event); latency (kenogen) is the empty follicle before the next anagen. Phase durations
are log-normal (decision D2) and follicles are independent (decision D4).

Parameter sources (docs/research/alopecia/follicle-cycle-spec.md, section 3.2):

* anagen, catagen + telogen and latency durations: R2 (Halloy et al. 2000, PNAS
  97:8328), subject 1 (non-balding), log-normal fits printed in the paper. One subject
  only: calibration data, not population values.
* the split of R2's catagen + telogen interval into catagen and telogen: ASSUMPTION.
  Catagen is given a mean of 0.5 month (about two weeks, the textbook value) and an SD
  of 0.15 month; telogen gets the rest of the mean (1.29 months) and of the variance
  (SD 0.806 month), so the mean and variance of catagen + telogen match R2. The shape
  of their sum is only approximately log-normal.
"""

from __future__ import annotations

import math
from datetime import UTC, datetime

from vitalis.domain.component_provenance import ParameterSource, ReferenceContext
from vitalis.domain.entities import (
    BiologicalEntity,
    EntityType,
    Property,
    StateKind,
    StateVariableSpec,
)
from vitalis.domain.evidence import (
    BibliographicVerification,
    EvidenceContext,
    EvidenceRecord,
    EvidenceStatus,
    EvidenceType,
    ExperimentalSystem,
    PublicationKind,
)
from vitalis.domain.identifiers import stable_id
from vitalis.domain.model import (
    MechanismBinding,
    ModelDefinition,
    PortBinding,
    StateTransition,
)
from vitalis.domain.units import Q, Quantity

LOGNORMAL = ("vitalis.state.lognormal_transition", "1.0.0")
PHASES = ("anagen", "catagen", "telogen", "latency")
SCALP = ReferenceContext(species="Homo sapiens", anatomical_site="scalp")

#: R2 subject 1 (months): log-normal mean and SD.
R2_ANAGEN = (16.91, 19.49)
R2_CATAGEN_TELOGEN = (1.79, 0.82)
R2_LATENCY = (5.23, 5.18)
#: ASSUMPTION: catagen mean and SD (months); telogen takes the remainder of R2's C+T.
CATAGEN_ASSUMED = (0.5, 0.15)

CATAGEN_ASSUMPTION = (
    "Catagen lasts 0.5 +/- 0.15 month (about two weeks); no human scalp data at monthly "
    "resolution separate catagen from telogen (R2 lumps them)."
)
TELOGEN_ASSUMPTION = (
    "Telogen takes the rest of R2's catagen + telogen interval: mean 1.79 - 0.5 = 1.29 "
    "months and SD sqrt(0.82^2 - 0.15^2) = 0.806 month, so the mean and variance of "
    "catagen + telogen equal R2's (the sum is only approximately log-normal)."
)


def telogen_moments() -> tuple[float, float]:
    """Telogen mean and SD (months) implied by R2's C+T and the catagen assumption."""
    mean = R2_CATAGEN_TELOGEN[0] - CATAGEN_ASSUMED[0]
    sd = math.sqrt(R2_CATAGEN_TELOGEN[1] ** 2 - CATAGEN_ASSUMED[1] ** 2)
    return mean, sd


def halloy_2000() -> EvidenceRecord:
    """R2, with its bibliographic verification (identity only, not claim review)."""
    return EvidenceRecord(
        id=stable_id("evidence:halloy2000"),
        evidence_type=EvidenceType.PUBLISHED_RESEARCH,
        title="Modeling the dynamics of human hair cycles by a follicular automaton",
        authors=["J. Halloy", "B. A. Bernard", "G. Loussouarn", "A. Goldbeter"],
        publication_year=2000,
        source_identifier="doi:10.1073/pnas.97.15.8328",
        source_url="https://doi.org/10.1073/pnas.97.15.8328",
        supported_claims=[
            "Log-normal fits of anagen, telogen (including catagen) and latency durations "
            "in the scalp of one non-balding man (subject 1), from phototrichogram "
            "follow-up at monthly intervals",
        ],
        limitations=[
            "One healthy subject; monthly sampling with a one-month floor on durations",
            "Catagen is not separated from telogen",
        ],
        imported_at=datetime(2026, 12, 9, tzinfo=UTC),
        context=EvidenceContext(
            species="Homo sapiens",
            anatomical_site="scalp",
            experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
            measurement_method="phototrichogram follow-up of individual follicles",
            sample_size=1,
        ),
        publication_kind=PublicationKind.PRIMARY,
        verification=BibliographicVerification(
            database="europe_pmc",
            verified_by="AI assistant (bibliographic identity only)",
            verified_at=datetime(2026, 12, 9, tzinfo=UTC),
            doi="10.1073/pnas.97.15.8328",
            pmid="10899998",
            pmcid="PMC26947",
        ),
    )


def _phase_exit(
    label: str,
    follicle: BiologicalEntity,
    source: str,
    target: str,
    mean: Quantity,
    sd: Quantity,
    *,
    event: str | None = None,
    evidence: EvidenceRecord | None = None,
    assumption: str | None = None,
) -> MechanismBinding:
    if evidence is not None:
        src = ParameterSource(evidence_ids=(evidence.id,))
        status = EvidenceStatus.PARTIALLY_SUPPORTED
    else:
        src = ParameterSource(assumption=assumption)
        status = EvidenceStatus.UNVALIDATED
    return MechanismBinding(
        id=stable_id(f"binding:hair:{label}"),
        label=label,
        mechanism_key=LOGNORMAL[0],
        mechanism_version=LOGNORMAL[1],
        ports={"unit": [PortBinding(entity_id=follicle.id, variable="phase")]},
        parameters={"mean": mean, "sd": sd},
        transition=StateTransition(source=source, target=target, event=event),
        evidence_ids=[evidence.id] if evidence is not None else [],
        evidence_status=status,
        assumptions=[] if assumption is None else [assumption],
        parameter_sources={"mean": src, "sd": src},
    )


def build_hair_cycle(
    *,
    follicles: int = 10_000,
    initial_state: str = "stationary",
    name: str = "Human scalp hair cycle",
) -> ModelDefinition:
    """The healthy scalp follicle cycle (R2 subject 1 durations)."""
    model = ModelDefinition(
        name,
        id=stable_id(f"model:hair_cycle:{name}"),
        description="Independent scalp follicles cycling anagen -> catagen -> telogen "
        "-> (shedding) -> latency -> anagen with log-normal phase durations.",
        assumptions=[
            "Follicles are independent (D4); R2 makes the same assumption.",
            "Phase durations are log-normal (D2), fitted by R2 to one non-balding subject.",
            CATAGEN_ASSUMPTION,
            TELOGEN_ASSUMPTION,
            "A month is a twelfth of a Julian year (30.44 days).",
            f"{follicles} follicles represent the scalp (about 1e5 in reality); fractions "
            "and per-follicle rates do not depend on the number simulated.",
        ],
    )
    model.reference_context = SCALP
    g = model.graph
    r2 = halloy_2000()
    g.add_evidence(r2)
    scalp = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:scalp_follicles"),
            entity_type=EntityType.POPULATION,
            name="Scalp follicles",
            properties={"initial_state": Property(value=initial_state)},
            state_schema={
                "count": StateVariableSpec(
                    name="count", unit="count", description="Number of follicles"
                )
            },
        )
    )
    follicle = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:follicle"),
            entity_type=EntityType.STRUCTURE,
            name="Follicle",
            description="A scalp hair follicle",
            # A multicellular mini-organ of the skin, so it can contain compartments
            # and cell populations (A3); the structure type's default is subcellular.
            biological_scale="tissue",
            state_schema={
                "phase": StateVariableSpec(
                    name="phase",
                    description="Hair cycle phase",
                    kind=StateKind.CATEGORICAL,
                    values=PHASES,
                )
            },
        )
    )
    g.connect(scalp, "contains", follicle)
    t_mean, t_sd = telogen_moments()
    month = "month"
    model.add_binding(
        _phase_exit(
            "anagen_exit",
            follicle,
            "anagen",
            "catagen",
            Q(R2_ANAGEN[0], month),
            Q(R2_ANAGEN[1], month),
            evidence=r2,
        )
    )
    model.add_binding(
        _phase_exit(
            "catagen_exit",
            follicle,
            "catagen",
            "telogen",
            Q(CATAGEN_ASSUMED[0], month),
            Q(CATAGEN_ASSUMED[1], month),
            assumption=CATAGEN_ASSUMPTION,
        )
    )
    model.add_binding(
        _phase_exit(
            "telogen_exit",
            follicle,
            "telogen",
            "latency",
            Q(round(t_mean, 6), month),
            Q(round(t_sd, 6), month),
            event="shedding",
            assumption=TELOGEN_ASSUMPTION,
        )
    )
    model.add_binding(
        _phase_exit(
            "latency_exit",
            follicle,
            "latency",
            "anagen",
            Q(R2_LATENCY[0], month),
            Q(R2_LATENCY[1], month),
            evidence=r2,
        )
    )
    model.set_initial(scalp.id, Q(follicles, "count"), "count")
    return model
