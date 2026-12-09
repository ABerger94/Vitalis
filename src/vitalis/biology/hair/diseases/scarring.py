"""Scarring (cicatricial) alopecias (milestone A6): inflammation, niche injury, fibrosis.

A scarring alopecia destroys the follicle: chronic peri-follicular inflammation injures
the stem-cell niche (the bulge), and fibrotic remodeling replaces the follicle, so loss
is permanent (R28). The model adds three states to the healthy cycle, with increasing,
and finally irreversible, commitment::

    anagen --inflammatory injury--> inflamed --niche injury--> niche_damaged
                                      |  ^                        |   ^
                        inflammation  |  | (recover)   niche      |   | (repair)
                        resolves      v  |             injury     v   |
                                    telogen <----------------- telogen
                                                                     |  fibrotic
                                                                     v  scarring
                                                                  scarred   (absorbing)

* ``inflamed`` and ``niche_damaged`` are *reversible* (the follicle is structurally
  viable and can return to the cycle); ``scarred`` is an **absorbing** state - no
  transition leaves it, so destroyed follicles never return (decision D9). This is how
  "temporary inflammatory change" and "persistent fibrotic remodeling" differ in
  reversibility: they are different follicle states, reached by different signals from
  the fibrosis library (``domain/mechanisms/library/fibrosis.py``).

The rates of each transition are read, through scale bridges, from shared environment
signals the fibrosis library derives from the inputs ``inflammation``, ``tgf_beta`` (and
the intervention levers ``tgf_beta_availability``, ``mmp``, ``niche_protection``).

Two subtypes are provided as **distinct configurations** (:data:`SUBTYPES`), after the
cicatricial-alopecia classification (R28): a *lymphocytic* pattern (slower, stem-cell /
niche targeted, as in lichen planopilaris - R28, R29) and a *neutrophilic* pattern
(faster and more destructive, as in folliculitis decalvans). They differ only in rate
parameters; the neutrophilic configuration is the less evidenced of the two and is
labelled as such.

The four research outcomes of the specification are reported **separately, never merged**
(:class:`OutcomeClasses`): preventing damage, preserving survivors, restoring viable
follicles, and regenerating lost ones - the last is structurally **0** here, because the
model has no mechanism to leave the absorbing scarred state. Every rate and functional
form is an ASSUMPTION; directions come from the cited studies; nothing is reviewed or
calibrated. See ``docs/research/alopecia/models/scarring.md``.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from datetime import UTC, datetime

import numpy as np

from vitalis.biology.hair.cycle import PHASES, build_hair_cycle
from vitalis.biology.units import CONSTANT_BRIDGEABLE
from vitalis.domain.bridges import BridgeAggregation, BridgeMapping, MappingKind, ScaleBridge
from vitalis.domain.component_provenance import ParameterSource, SpeciesTransfer
from vitalis.domain.entities import BiologicalEntity, EntityType, StateVariableSpec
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
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding, StateTransition
from vitalis.domain.units import Q
from vitalis.simulation.events import Intervention, InterventionOperation
from vitalis.simulation.results import SimulationResult

MILIEU = "Peri-follicular stroma"
INFLAMED, NICHE_DAMAGED, SCARRED = "inflamed", "niche_damaged", "scarred"
SCARRING_PHASES = (*PHASES, INFLAMED, NICHE_DAMAGED, SCARRED)
#: Follicles carrying a hair (same definition as A2/A5; inflamed and damaged follicles
#: have lost their hair, scarred follicles are destroyed).
HAIR_BEARING = ("anagen", "catagen", "telogen")
CYCLING = PHASES  # the four healthy-cycle phases
AFFECTED_VIABLE = (INFLAMED, NICHE_DAMAGED)  # structurally viable but out of the cycle
_VERIFIED = datetime(2026, 12, 9, tzinfo=UTC)

#: Environment inputs (relative) and their healthy values.
INPUTS: dict[str, tuple[float, str]] = {
    "inflammation": (0.0, "Peri-follicular inflammatory drive (1 = reference active disease)"),
    "tgf_beta": (0.0, "Pro-fibrotic TGF-beta drive (1 = reference)"),
    "tgf_beta_availability": (1.0, "Fraction of TGF-beta not blocked (1 = none blocked)"),
    "mmp": (1.0, "MMP degradation capacity (1 = reference; higher is anti-fibrotic)"),
    "niche_protection": (1.0, "Stem-cell niche protection (1 = reference; higher protects)"),
}
#: Derived environment variables (computed by the fibrosis library).
DERIVED: dict[str, str] = {
    "tgf_signal": "TGF-beta / SMAD signalling (relative)",
    "activated_fibroblasts": "Activated myofibroblasts (relative)",
    "fibrotic_drive": "Net ECM accumulation driving irreversible scarring (relative)",
    "niche_injury": "Stem-cell niche injury drive (relative)",
}
#: Fibrosis-library parameters (dimensionless). ASSUMPTION: unit values on the relative
#: scale normalized to the fibrotic reference.
LIBRARY_PARAMETERS: dict[str, dict[str, float]] = {
    "tgf_beta_signalling": {"K": 1.0, "n": 1.0},
    "fibroblast_activation": {"K_tgf": 1.0, "gamma": 1.0},
    "ecm_remodelling": {"floor": 0.05},
    "niche_injury_signal": {"delta": 1.0},
}

#: Base rates per month at the reference (signal = 1). ASSUMPTIONS, see RATE_NOTES.
RATES: dict[str, float] = {
    "inflammatory_injury": 1.0,  # bridged from inflammation (anagen -> inflamed)
    "inflammation_resolves": 0.5,  # constant (inflamed -> telogen, reversible)
    "niche_injury_progress": 0.5,  # bridged from niche_injury (inflamed -> niche_damaged)
    "niche_repair": 0.2,  # constant (niche_damaged -> telogen, slow restoration)
    "fibrotic_scarring": 0.5,  # bridged from fibrotic_drive (niche_damaged -> scarred)
}
RATE_NOTES: dict[str, str] = {
    "inflammatory_injury": "ASSUMPTION: in active disease an anagen follicle develops "
    "peri-follicular inflammation over about a month (rate 1/month per unit inflammation). "
    "Primary cicatricial alopecias are defined by lympho/neutrophilic peri-follicular "
    "inflammation of active follicles (R28); no in vivo rate is known.",
    "inflammation_resolves": "ASSUMPTION: an inflamed but undamaged follicle resolves back "
    "to telogen at 0.5/month once not progressing (reversible inflammatory change, R28).",
    "niche_injury_progress": "ASSUMPTION: inflammation injures the bulge stem-cell niche "
    "at 0.5/month per unit niche-injury signal; niche/stem-cell targeting is the step that "
    "distinguishes scarring from non-scarring alopecia (R28, R29).",
    "niche_repair": "ASSUMPTION: a niche-injured follicle whose stem cells survive repairs "
    "to telogen slowly (0.2/month); restoration of structurally viable follicles.",
    "fibrotic_scarring": "ASSUMPTION: a niche-injured follicle is replaced by fibrosis at "
    "0.5/month per unit fibrotic drive; myofibroblast ECM deposition is irreversible "
    "(R30, R31).",
}
#: Subtype configurations: rate overrides on :data:`RATES` (R28 classification).
SUBTYPES: dict[str, dict[str, float]] = {
    "lymphocytic": {
        "inflammatory_injury": 0.7,
        "niche_injury_progress": 0.6,
        "fibrotic_scarring": 0.5,
        "inflammation_resolves": 0.4,
        "niche_repair": 0.2,
    },
    "neutrophilic": {
        "inflammatory_injury": 1.5,
        "niche_injury_progress": 0.8,
        "fibrotic_scarring": 0.7,
        "inflammation_resolves": 0.3,
        "niche_repair": 0.1,
    },
}
SUBTYPE_NOTES: dict[str, str] = {
    "lymphocytic": "Lymphocytic pattern (e.g. lichen planopilaris): slower, stem-cell / "
    "niche targeted (R28, R29). The better-evidenced configuration.",
    "neutrophilic": "Neutrophilic pattern (e.g. folliculitis decalvans): faster and more "
    "destructive (R28). ASSUMPTION: the rate contrast with the lymphocytic pattern is "
    "illustrative; no quantitative source separates the two.",
}


# -- evidence ------------------------------------------------------------------------------------
def _record(
    key: str,
    title: str,
    authors: list[str],
    year: int,
    doi: str,
    pmid: str,
    claim: str,
    context: EvidenceContext,
    limitations: list[str],
    *,
    pmcid: str | None = None,
    kind: PublicationKind = PublicationKind.PRIMARY,
) -> EvidenceRecord:
    return EvidenceRecord(
        id=stable_id(f"evidence:{key}"),
        evidence_type=EvidenceType.PUBLISHED_RESEARCH,
        title=title,
        authors=authors,
        publication_year=year,
        source_identifier=f"doi:{doi}",
        source_url=f"https://doi.org/{doi}",
        supported_claims=[claim],
        limitations=["Abstract read only; full text not assessed", *limitations],
        imported_at=_VERIFIED,
        context=context,
        publication_kind=kind,
        verification=BibliographicVerification(
            database="europe_pmc",
            verified_by="AI assistant (bibliographic identity only)",
            verified_at=_VERIFIED,
            doi=doi,
            pmid=pmid,
            pmcid=pmcid,
        ),
    )


def evidence() -> dict[str, EvidenceRecord]:
    """Mechanism evidence for A6 scarring (registry R28-R31)."""
    return {
        "harries2010": _record(
            "harries2010",
            "The pathogenesis of primary cicatricial alopecias",
            ["M. J. Harries", "R. Paus"],
            2010,
            "10.2353/ajpath.2010.100454",
            "20889564",
            "Primary cicatricial alopecias share a final pathway: inflammation targeting "
            "the follicular stem-cell niche (bulge) leads to irreversible follicle loss "
            "and fibrous replacement; subtypes are classified by the predominant "
            "inflammatory infiltrate (lymphocytic vs neutrophilic)",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp",
                disease_context="primary cicatricial alopecia",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
                effect_direction="increase",
            ),
            ["Review; framing and classification, not quantitative rates"],
            pmcid="PMC2966773",
            kind=PublicationKind.REVIEW,
        ),
        "karnik2009": _record(
            "karnik2009",
            "Hair follicle stem cell-specific PPARgamma deletion causes scarring alopecia",
            [
                "P. Karnik",
                "Z. Tekeste",
                "T. S. McCormick",
                "A. C. Gilliam",
                "V. H. Price",
                "K. D. Cooper",
                "P. Mirmirani",
            ],
            2009,
            "10.1038/jid.2008.369",
            "19052558",
            "Deleting PPAR-gamma in follicular stem cells is sufficient to cause a scarring "
            "alopecia in mice with destruction of the bulge, implicating stem-cell injury "
            "upstream of the fibrosis",
            EvidenceContext(
                species="Mus musculus",
                anatomical_site="skin",
                disease_context="scarring alopecia",
                experimental_system=ExperimentalSystem.IN_VIVO,
                effect_direction="increase",
            ),
            ["Mouse genetic model; a sufficiency result, not a rate"],
            pmcid="PMC3130601",
        ),
        "meng2016": _record(
            "meng2016",
            "TGF-beta: the master regulator of fibrosis",
            ["X. M. Meng", "D. J. Nikolic-Paterson", "H. Y. Lan"],
            2016,
            "10.1038/nrneph.2016.48",
            "27108839",
            "TGF-beta drives fibroblast-to-myofibroblast activation and extracellular-matrix "
            "production across organs; its signalling is the central pro-fibrotic pathway",
            EvidenceContext(
                species="Homo sapiens",
                disease_context="fibrosis",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
                effect_direction="increase",
            ),
            ["Review centred on kidney fibrosis; generalized to skin here"],
            kind=PublicationKind.REVIEW,
        ),
        "hinz2007": _record(
            "hinz2007",
            "The myofibroblast: one function, multiple origins",
            [
                "B. Hinz",
                "S. H. Phan",
                "V. J. Thannickal",
                "A. Galli",
                "M. L. Bochaton-Piallat",
                "G. Gabbiani",
            ],
            2007,
            "10.2353/ajpath.2007.070112",
            "17525249",
            "Activated myofibroblasts are the effector cells of fibrosis: they produce and "
            "contract extracellular matrix; persistence of myofibroblasts drives "
            "progressive, poorly reversible tissue remodeling",
            EvidenceContext(
                species="Homo sapiens",
                disease_context="fibrosis",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
                cell_or_tissue_type="myofibroblasts",
                effect_direction="increase",
            ),
            ["Review across species and organs; cell-biology mechanism, not a scalp rate"],
            pmcid="PMC1899462",
            kind=PublicationKind.REVIEW,
        ),
    }


def _mouse(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what} acts in human scalp as in the mouse model.",
        uncertainty="Shown by a mouse genetic model; human relevance is by analogy.",
        model_treatment="Direction only; the strength is an assumption parameter.",
    )


def _organ(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what}, established in other organs, holds in scalp skin.",
        uncertainty="The core TGF-beta / myofibroblast pathway is shared across organs; "
        "scalp-specific rates are unknown.",
        model_treatment="Direction only; rates are assumption parameters.",
    )


# -- model ---------------------------------------------------------------------------------------
def build_scarring(
    *,
    subtype: str = "lymphocytic",
    follicles: int = 4000,
    initial_state: str = "stationary",
    library: Mapping[str, Mapping[str, float]] | None = None,
    rates: Mapping[str, float] | None = None,
) -> ModelDefinition:
    """Healthy scalp follicles with the scarring states and the fibrosis library.

    ``subtype`` selects a configuration from :data:`SUBTYPES` (``lymphocytic`` or
    ``neutrophilic``); ``rates`` overrides individual rates on top of it; ``library``
    overrides fibrosis-library parameters by binding label. The model starts healthy
    (no inflammation, every follicle cycling); disease is an intervention
    (see :func:`onset`)."""
    if subtype not in SUBTYPES:
        raise ValueError(f"unknown subtype {subtype!r}; expected one of {sorted(SUBTYPES)}")
    lib = {k: {**v, **(library or {}).get(k, {})} for k, v in LIBRARY_PARAMETERS.items()}
    rate = {**RATES, **SUBTYPES[subtype], **(rates or {})}
    model = build_hair_cycle(
        follicles=follicles, initial_state=initial_state, name=f"Scarring alopecia ({subtype})"
    )
    model.description = (
        "Scalp follicle cycle (R2) with reversible peri-follicular inflammation and "
        "niche injury and an irreversible fibrotic (scarred) state, driven by shared "
        "TGF-beta / fibroblast / ECM signalling."
    )
    model.assumptions = [
        *model.assumptions,
        "Fibrosis signals are shared by every follicle and follow their inputs at once "
        "(decisions D4, D8); ECM is not integrated.",
        "Only anagen (active) follicles develop inflammation (R28: active follicles are targeted).",
        "The scarred state is absorbing: a destroyed follicle never returns (decision D9). "
        "The model has no regeneration mechanism.",
        "Inflamed and niche-injured follicles are structurally viable and can return to "
        "the cycle; only fibrotic scarring is irreversible.",
        f"Subtype configuration: {SUBTYPE_NOTES[subtype]}",
    ]
    refs = evidence()
    for rec in refs.values():
        model.graph.add_evidence(rec)
    g = model.graph
    follicle = g.resolve_entity("Follicle")
    phase = follicle.state_schema["phase"].model_copy(update={"values": SCARRING_PHASES})
    g.update_entity(follicle.id, state_schema={**follicle.state_schema, "phase": phase})

    schema = {
        name: StateVariableSpec(name=name, unit="1", description=desc)
        for name, (_v, desc) in INPUTS.items()
    } | {name: StateVariableSpec(name=name, unit="1", description=d) for name, d in DERIVED.items()}
    milieu = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:perifollicular_stroma"),
            entity_type=EntityType.ENVIRONMENT,
            name=MILIEU,
            description="Fibrosis signals shared by the follicles of the affected area",
            state_schema=schema,
        )
    )
    for name, (value, _d) in INPUTS.items():
        model.set_initial(milieu.id, Q(value, "1"), name)
    for name in DERIVED:
        model.set_initial(milieu.id, Q(0, "1"), name)

    def port(name: str) -> list[PortBinding]:
        return [PortBinding(entity_id=milieu.id, variable=name)]

    assumption = (
        "ASSUMPTION: unit value on the relative scale (outputs are 1 at the fibrotic "
        "reference); varied in the sensitivity analysis."
    )

    def env_rule(
        label: str,
        key: str,
        ports: dict[str, str],
        cites: list[str],
        transfers: dict[str, SpeciesTransfer],
    ) -> None:
        model.add_binding(
            MechanismBinding(
                id=stable_id(f"binding:hair:scarring:{label}"),
                label=label,
                mechanism_key=key,
                mechanism_version="1.0.0",
                ports={p: port(v) for p, v in ports.items()},
                parameters={n: Q(v, "1") for n, v in lib[label].items()},
                evidence_ids=[refs[c].id for c in cites],
                evidence_status=EvidenceStatus.UNVALIDATED,
                parameter_sources={n: ParameterSource(assumption=assumption) for n in lib[label]},
                species_transfers={refs[c].id: t for c, t in transfers.items()},
            )
        )

    env_rule(
        "tgf_beta_signalling",
        "vitalis.fibrosis.tgf_beta_signalling",
        {"tgf_beta": "tgf_beta", "availability": "tgf_beta_availability", "signal": "tgf_signal"},
        ["meng2016"],
        {"meng2016": _organ("TGF-beta/SMAD signalling")},
    )
    env_rule(
        "fibroblast_activation",
        "vitalis.fibrosis.fibroblast_activation",
        {
            "tgf_signal": "tgf_signal",
            "inflammation": "inflammation",
            "activated": "activated_fibroblasts",
        },
        ["meng2016", "hinz2007"],
        {
            "meng2016": _organ("TGF-beta-driven fibroblast activation"),
            "hinz2007": _organ("Myofibroblast differentiation"),
        },
    )
    env_rule(
        "ecm_remodelling",
        "vitalis.fibrosis.ecm_remodelling",
        {
            "activated": "activated_fibroblasts",
            "degradation": "mmp",
            "fibrotic_drive": "fibrotic_drive",
        },
        ["hinz2007"],
        {"hinz2007": _organ("Myofibroblast ECM production against degradation")},
    )
    env_rule(
        "niche_injury_signal",
        "vitalis.fibrosis.niche_injury",
        {
            "inflammation": "inflammation",
            "protection": "niche_protection",
            "injury": "niche_injury",
        },
        ["harries2010", "karnik2009"],
        {"karnik2009": _mouse("Stem-cell niche injury")},
    )

    def transition(
        label: str,
        source: str,
        target: str,
        cites: list[str],
        transfers: dict[str, SpeciesTransfer],
        signal: str | None,
        event: str | None = None,
    ) -> None:
        b = model.add_binding(
            MechanismBinding(
                id=stable_id(f"binding:hair:scarring:{label}"),
                label=label,
                mechanism_key=CONSTANT_BRIDGEABLE[0],
                mechanism_version=CONSTANT_BRIDGEABLE[1],
                ports={"unit": [PortBinding(entity_id=follicle.id, variable="phase")]},
                parameters={} if signal else {"rate": Q(rate[label], "1/month")},
                transition=StateTransition(source=source, target=target, event=event),
                evidence_ids=[refs[c].id for c in cites],
                evidence_status=EvidenceStatus.UNVALIDATED,
                parameter_sources={}
                if signal
                else {"rate": ParameterSource(assumption=RATE_NOTES[label])},
                species_transfers={refs[c].id: t for c, t in transfers.items()},
            )
        )
        if signal is None:
            return
        model.add_bridge(
            ScaleBridge(
                id=stable_id(f"bridge:hair:scarring:{label}"),
                label=f"{label}_rate",
                source=PortBinding(entity_id=milieu.id, variable=signal),
                target_binding_id=b.id,
                target_parameter="rate",
                mapping=BridgeMapping(
                    kind=MappingKind.LINEAR,
                    parameters={
                        "intercept": Q(0, "1/month"),
                        "slope": Q(rate[label], "1/month"),
                    },
                ),
                aggregation=BridgeAggregation.SHARED,
                assumptions=(
                    f"The rate is proportional to '{signal}' (zero without it); "
                    + RATE_NOTES[label],
                ),
                approximations=("Every follicle sees the same signal (decision D4).",),
                evidence_ids=tuple(refs[c].id for c in cites),
                validation_status=EvidenceStatus.UNVALIDATED,
                parameter_sources={
                    "intercept": ParameterSource(
                        assumption="ASSUMPTION: no inflammation, progression or scarring "
                        "without the signal."
                    ),
                    "slope": ParameterSource(assumption=RATE_NOTES[label]),
                },
            )
        )

    transition(
        "inflammatory_injury",
        "anagen",
        INFLAMED,
        ["harries2010"],
        {},
        "inflammation",
        event="inflammatory_injury",
    )
    transition(
        "inflammation_resolves",
        INFLAMED,
        "telogen",
        ["harries2010"],
        {},
        None,
        event="inflammation_resolved",
    )
    transition(
        "niche_injury_progress",
        INFLAMED,
        NICHE_DAMAGED,
        ["harries2010", "karnik2009"],
        {"karnik2009": _mouse("Progression to stem-cell niche injury")},
        "niche_injury",
    )
    transition(
        "niche_repair",
        NICHE_DAMAGED,
        "telogen",
        ["harries2010"],
        {},
        None,
        event="niche_repaired",
    )
    transition(
        "fibrotic_scarring",
        NICHE_DAMAGED,
        SCARRED,
        ["meng2016", "hinz2007"],
        {
            "meng2016": _organ("TGF-beta-driven fibrotic replacement"),
            "hinz2007": _organ("Irreversible myofibroblast remodeling"),
        },
        "fibrotic_drive",
        event="scarring",
    )
    return model


# -- scenarios -----------------------------------------------------------------------------------
def _target(name: str) -> str:
    return f"{MILIEU}:{name}"


def onset(
    at_days: float, *, inflammation: float = 1.0, tgf_beta: float = 1.0
) -> list[Intervention]:
    """Disease onset: inflammation and the TGF-beta drive are switched on and stay on."""
    return [
        Intervention(
            time=Q(at_days, "day"),
            target=_target("inflammation"),
            operation=InterventionOperation.SET,
            value=Q(inflammation, "1"),
            label="Peri-follicular inflammation on (disease onset)",
        ),
        Intervention(
            time=Q(at_days, "day"),
            target=_target("tgf_beta"),
            operation=InterventionOperation.SET,
            value=Q(tgf_beta, "1"),
            label="TGF-beta drive on (disease onset)",
        ),
    ]


def anti_inflammatory(start_days: float, end_days: float, factor: float = 0.1) -> Intervention:
    """Suppress inflammation over a window (e.g. corticosteroid-like)."""
    return Intervention(
        time=Q(start_days, "day"),
        until=Q(end_days, "day"),
        target=_target("inflammation"),
        operation=InterventionOperation.MULTIPLY,
        value=Q(factor, "1"),
        label="Inflammation reduced",
    )


def anti_tgf_beta(start_days: float, end_days: float, factor: float = 0.1) -> Intervention:
    """Block TGF-beta over a window (anti-fibrotic)."""
    return Intervention(
        time=Q(start_days, "day"),
        until=Q(end_days, "day"),
        target=_target("tgf_beta_availability"),
        operation=InterventionOperation.MULTIPLY,
        value=Q(factor, "1"),
        label="TGF-beta blocked (anti-fibrotic)",
    )


def protect_niche(start_days: float, end_days: float, level: float = 5.0) -> Intervention:
    """Raise stem-cell niche protection over a window."""
    return Intervention(
        time=Q(start_days, "day"),
        until=Q(end_days, "day"),
        target=_target("niche_protection"),
        operation=InterventionOperation.SET,
        value=Q(level, "1"),
        label="Niche protection raised",
    )


# -- observables ---------------------------------------------------------------------------------
@dataclass(frozen=True)
class ScarringCourse:
    """Per-observation time course (time in the result's unit)."""

    time: np.ndarray
    hair_loss: np.ndarray  # L(t) = 1 - H(t)/H(0), hair-bearing = anagen/catagen/telogen
    cycling_fraction: np.ndarray  # the four healthy-cycle phases
    inflamed_fraction: np.ndarray
    niche_damaged_fraction: np.ndarray
    scarred_fraction: np.ndarray  # irreversibly lost
    viable_fraction: np.ndarray  # 1 - scarred (structurally viable)
    fibrotic_drive: np.ndarray  # shared ECM signal
    inflammation: np.ndarray  # input


def _column(result: SimulationResult, label: str) -> np.ndarray:
    i = next(i for i, v in enumerate(result.variables) if v.name == label)
    return np.asarray(result.values[:, i], dtype=float)


def course_of(result: SimulationResult) -> ScarringCourse:
    pop = "Scalp follicles"
    counts = {s: _column(result, f"{pop}.{s}") for s in SCARRING_PHASES}

    def total(states: tuple[str, ...]) -> np.ndarray:
        return np.asarray(np.sum([counts[s] for s in states], axis=0), dtype=float)

    n = total(SCARRING_PHASES)
    hair = total(HAIR_BEARING)
    scarred = counts[SCARRED] / n
    return ScarringCourse(
        time=np.asarray(result.times, dtype=float),
        hair_loss=1.0 - hair / hair[0],
        cycling_fraction=total(CYCLING) / n,
        inflamed_fraction=counts[INFLAMED] / n,
        niche_damaged_fraction=counts[NICHE_DAMAGED] / n,
        scarred_fraction=scarred,
        viable_fraction=1.0 - scarred,
        fibrotic_drive=_column(result, f"{MILIEU}.fibrotic_drive"),
        inflammation=_column(result, f"{MILIEU}.inflammation"),
    )


def first_time(t: np.ndarray, condition: np.ndarray) -> float:
    """First time at which ``condition`` holds (nan if never)."""
    idx = np.flatnonzero(condition)
    return float(t[idx[0]]) if idx.size else float("nan")


# -- the four research outcomes (specification section 1; never merged) --------------------------
WEEK = 7.0  # days


@dataclass(frozen=True)
class OutcomeClasses:
    """The specification's four distinct research outcomes, reported separately.

    Each is a fraction in [0, 1] (or nan if a precondition is unmet). They are **not**
    combined into a single score: preventing damage, preserving survivors, restoring
    viable follicles and regenerating lost ones are different problems."""

    prevent_damage: float  # scarred fraction averted by the intervention vs untreated
    preserve_survivors: float  # structurally viable fraction at the horizon (treated)
    restore_viable: float  # affected-but-viable follicles returned to the cycle (treated)
    regenerate_lost: float  # scarred follicles recovered: structurally 0 (no mechanism)
    detail: Mapping[str, float]
    note: str = (
        "Regeneration is 0 by construction: the scarred state is absorbing (decision D9); "
        "the model has no mechanism to rebuild a destroyed follicle. The four outcomes are "
        "distinct and are never merged into one score."
    )


def _run(
    model: ModelDefinition, days: float, interventions: tuple[Intervention, ...], seed: int
) -> SimulationResult:
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.factory import compile_for, create_simulation
    from vitalis.simulation.lifecycle import SimulationStatus
    from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=days, observation_interval=WEEK, time_unit="day"
    )
    result = create_simulation(compiled, cfg, seed=seed, interventions=interventions).run()
    if result.status is not SimulationStatus.COMPLETED:
        raise RuntimeError(f"scarring run failed: {result.validation}")
    return result


def compare_outcomes(
    model: ModelDefinition | None = None,
    *,
    subtype: str = "lymphocytic",
    seed: int = 1,
    horizon_weeks: float = 104.0,
    treat_from_weeks: float = 8.0,
    factor: float = 0.1,
) -> tuple[OutcomeClasses, dict[str, ScarringCourse]]:
    """Run an untreated arm (onset only) and a treated arm (onset + sustained
    anti-inflammatory from ``treat_from_weeks`` to the horizon) and report the four
    outcome classes. ``restore_viable`` is the rise in cycling fraction in the treated
    arm after treatment starts; ``prevent_damage`` is the scarred fraction averted."""
    model = model or build_scarring(subtype=subtype)
    days = horizon_weeks * WEEK
    untreated = course_of(_run(model, days, tuple(onset(0.0)), seed))
    treated = course_of(
        _run(
            model,
            days,
            (*onset(0.0), anti_inflammatory(treat_from_weeks * WEEK, days, factor)),
            seed,
        )
    )
    weeks = treated.time / WEEK
    i_treat = int(np.argmin(np.abs(weeks - treat_from_weeks)))
    scar_u = float(untreated.scarred_fraction[-1])
    scar_t = float(treated.scarred_fraction[-1])
    prevent = (scar_u - scar_t) / scar_u if scar_u > 0 else float("nan")
    cycling_gain = float(treated.cycling_fraction[-1] - treated.cycling_fraction[i_treat])
    affected_at_treat = float(
        treated.inflamed_fraction[i_treat] + treated.niche_damaged_fraction[i_treat]
    )
    restore = cycling_gain / affected_at_treat if affected_at_treat > 0 else float("nan")
    return (
        OutcomeClasses(
            prevent_damage=prevent,
            preserve_survivors=float(treated.viable_fraction[-1]),
            restore_viable=min(restore, 1.0) if np.isfinite(restore) else restore,
            regenerate_lost=0.0,
            detail={
                "scarred_untreated": scar_u,
                "scarred_treated": scar_t,
                "cycling_at_treatment": float(treated.cycling_fraction[i_treat]),
                "cycling_at_horizon": float(treated.cycling_fraction[-1]),
                "affected_viable_at_treatment": affected_at_treat,
            },
        ),
        {"untreated": untreated, "treated": treated},
    )
