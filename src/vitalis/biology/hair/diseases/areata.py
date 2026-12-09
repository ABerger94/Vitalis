"""Alopecia areata (milestone A5): immune privilege, cytotoxic attack, remission, relapse.

Each follicle carries its immune-privilege status as part of its cycle state. Anagen is
split into three states::

    anagen (privileged) --collapse--> anagen_collapsed --attack--> anagen_dystrophic
          ^                                   |                            |
          +-----------restoration-------------+                 premature catagen
                                                                           v
    latency <--shedding-- telogen <------------------------------------ catagen

Healthy follicles cycle as in A2 (R2, subject 1). The rates of collapse, attack and
restoration are read, through scale bridges, from shared immune signals that the
immune library (``domain/mechanisms/library/immune.py``) derives from environment
inputs:

* ``IFN-gamma drive`` - autoreactive activity (0 in a healthy scalp; 1 at the disease
  reference);
* ``JAK activity`` - JAK signalling capacity (1 = uninhibited; lowering it is immune
  *suppression*);
* ``regulation`` - immune regulatory tone (1 = reference; raising it is *restoration of
  normal immune regulation*, a different mechanism);
* ``IL-15 availability`` - the fraction of IL-15 not neutralized.

Disease onset, suppression and its withdrawal are interventions on these inputs, so
remission and relapse are both simulatable. Nothing about the time course is scripted.
The model is a research model: the directions come from the cited studies; every rate
and every functional form is an ASSUMPTION; nothing has been reviewed or calibrated. See
``docs/research/alopecia/models/areata.md``.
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

MILIEU = "Perifollicular milieu"
COLLAPSED, DYSTROPHIC = "anagen_collapsed", "anagen_dystrophic"
AREATA_PHASES = (*PHASES, COLLAPSED, DYSTROPHIC)
ANAGEN_STATES = ("anagen", COLLAPSED, DYSTROPHIC)
#: Follicles holding a hair (validation-targets.md, A5 observable definitions).
HAIR_BEARING = (*ANAGEN_STATES, "catagen", "telogen")
_VERIFIED = datetime(2026, 12, 9, tzinfo=UTC)

#: Environment inputs (relative) and their values in a healthy scalp.
INPUTS: dict[str, tuple[float, str]] = {
    "ifn_gamma": (0.0, "IFN-gamma drive from autoreactive T cells (1 = disease reference)"),
    "jak": (1.0, "JAK signalling capacity (1 = uninhibited)"),
    "regulation": (1.0, "Immune regulatory tone (1 = reference)"),
    "il15_availability": (1.0, "Fraction of IL-15 not neutralized"),
}
#: Derived environment variables (computed by the immune library).
DERIVED: dict[str, str] = {
    "ifn_signal": "IFN-gamma JAK-STAT signalling (relative)",
    "chemokine": "CXCL9/10/11 (relative)",
    "il15": "IL-15 (relative)",
    "cytotoxic_activity": "CD8+ NKG2D+ effector activity (relative)",
    "restoration_drive": "Privilege restoration drive (relative)",
}

#: Immune-library parameters (dimensionless). ASSUMPTION: unit values on the relative
#: scale normalized to the disease reference.
LIBRARY_PARAMETERS: dict[str, dict[str, float]] = {
    "jak_stat_signalling": {"K": 1.0, "n": 1.0},
    "interferon_response": {"k_chemokine": 1.0, "k_il15": 1.0},
    "cytotoxic_activity": {"K_chemokine": 1.0, "K_il15": 1.0, "rho": 1.0},
    "restoration_signal": {"kappa": 1.0},
}
#: Rates per month at the disease reference (signal = 1). ASSUMPTIONS, see RATE_NOTES.
RATES: dict[str, float] = {
    "privilege_collapse": 2.0,
    "privilege_restoration": 1.0,
    "cytotoxic_attack": 4.0,
    "dystrophic_catagen": 4.0,
}
RATE_NOTES: dict[str, str] = {
    "privilege_collapse": "ASSUMPTION: in active disease a privileged anagen follicle "
    "loses privilege after about two weeks on average (rate 2/month per unit IFN-gamma "
    "signal). IFN-gamma induces MHC class I in human anagen bulbs in organ culture (R25); "
    "no in vivo timing is known.",
    "privilege_restoration": "ASSUMPTION: rate 1/month per unit restoration drive (2/month "
    "with regulation at 1 and no effector activity). Local immunomodulators restore MHC "
    "class I down-regulation in organ culture (R25); no in vivo timing is known.",
    "cytotoxic_attack": "ASSUMPTION: at the disease reference a collapsed follicle is "
    "attacked after about a week (rate 4/month per unit effector activity). CD8+ NKG2D+ "
    "cells are necessary and sufficient in mouse models (R9); no human timing is known.",
    "dystrophic_catagen": "ASSUMPTION: a dystrophic follicle enters catagen after about "
    "a week (rate 4/month); IFN-gamma induces catagen-like changes in cultured human "
    "anagen follicles within 4 days (R27).",
}
#: ASSUMPTION used by the scenarios: JAK inhibition leaves 10 % of signalling capacity.
JAK_INHIBITION_FACTOR = 0.1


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
    verified_by: str = "AI assistant (bibliographic identity only)",
    database: str = "europe_pmc",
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
            database=database,
            verified_by=verified_by,
            verified_at=_VERIFIED,
            doi=doi,
            pmid=pmid,
            pmcid=pmcid,
        ),
    )


def evidence() -> dict[str, EvidenceRecord]:
    """The A5 mechanism evidence (registry R8, R9, R25-R27). Targets R20-R24 are not
    parameter sources and are not attached to the model."""
    return {
        "xing2014": _record(
            "xing2014",
            "Alopecia areata is driven by cytotoxic T lymphocytes and is reversed by JAK "
            "inhibition",
            ["L. Xing", "Z. Dai", "A. Jabbari", "et al."],
            2014,
            "10.1038/nm.3645",
            "25129481",
            "CD8+ NKG2D+ T cells are necessary and sufficient for AA in mouse models; mouse "
            "and human AA skin show cytotoxic infiltration, an IFN-gamma response and "
            "gamma-chain cytokines (IL-15); blocking IFN-gamma, IL-2 or IL-15R-beta, or JAK, "
            "prevents disease in mice, and topical JAK inhibition reverses it",
            EvidenceContext(
                species="Mus musculus",
                disease_context="alopecia areata",
                experimental_system=ExperimentalSystem.IN_VIVO,
                measurement_method="mouse models, transcriptional profiling of mouse and "
                "human skin, antibody and JAK-inhibitor blockade",
                effect_direction="increase",
            ),
            [
                "Mechanism shown in mice (C3H/HeJ); human data are expression profiles and "
                "three treated patients",
            ],
            pmcid="PMC4362521",
            verified_by="project owner (PubMed)",
            database="pubmed",
        ),
        "dai2016": _record(
            "dai2016",
            "CXCR3 Blockade Inhibits T Cell Migration into the Skin and Prevents "
            "Development of Alopecia Areata",
            ["Z. Dai", "L. Xing", "J. Cerise", "et al."],
            2016,
            "10.4049/jimmunol.1501798",
            "27412416",
            "IFN-inducible chemokines CXCL9/10/11 are up-regulated in AA lesions; CXCR3 "
            "blockade prevents AA in the mouse graft model by inhibiting accumulation of "
            "NKG2D+ CD8+ T cells in skin",
            EvidenceContext(
                species="Mus musculus",
                disease_context="alopecia areata",
                experimental_system=ExperimentalSystem.IN_VIVO,
                measurement_method="graft model, blocking antibodies, profiling",
                effect_direction="increase",
            ),
            ["Mouse graft model"],
            pmcid="PMC5031416",
        ),
        "ito2004": _record(
            "ito2004",
            "Collapse and restoration of MHC class-I-dependent immune privilege: "
            "exploiting the human hair follicle as a model",
            ["T. Ito", "N. Ito", "A. Bettermann", "Y. Tokura", "M. Takigawa", "R. Paus"],
            2004,
            "10.1016/s0002-9440(10)63151-3",
            "14742267",
            "IFN-gamma induces ectopic MHC class I in the MHC-I-negative matrix epithelium "
            "of organ-cultured human anagen bulbs; alpha-MSH, IGF-1, TGF-beta1 and FK506 "
            "normalize it",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp",
                experimental_system=ExperimentalSystem.EX_VIVO_ORGAN_CULTURE,
                cell_or_tissue_type="anagen hair bulbs",
                measurement_method="immunohistochemistry in organ culture",
                effect_direction="increase",
            ),
            ["Organ culture of healthy follicles; not AA tissue"],
            pmcid="PMC1602279",
        ),
        "ito2005": _record(
            "ito2005",
            "Interferon-gamma is a potent inducer of catagen-like changes in cultured "
            "human anagen hair follicles",
            ["T. Ito", "N. Ito", "M. Saathoff", "A. Bettermann", "M. Takigawa", "R. Paus"],
            2005,
            "10.1111/j.1365-2133.2005.06453.x",
            "15840090",
            "IFN-gamma rapidly inhibits hair elongation and induces catagen-like changes in "
            "organ-cultured human anagen follicles after 4 days",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp",
                experimental_system=ExperimentalSystem.EX_VIVO_ORGAN_CULTURE,
                cell_or_tissue_type="anagen VI hair follicles",
                measurement_method="hair elongation, histomorphometry, Ki-67, TUNEL",
                effect_direction="decrease",
            ),
            ["Organ culture; IFN-gamma 50-1000 IU/mL"],
        ),
        "gilhar2012": _record(
            "gilhar2012",
            "Alopecia areata",
            ["A. Gilhar", "A. Etzioni", "R. Paus"],
            2012,
            "10.1056/NEJMra1103442",
            "22512484",
            "Review: AA as a T-cell-mediated disease of anagen follicles that have lost "
            "immune privilege; non-scarring (the stem-cell region is spared)",
            EvidenceContext(
                species="Homo sapiens",
                disease_context="alopecia areata",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
            ),
            ["Review, no abstract indexed; used for disease framing only"],
            kind=PublicationKind.REVIEW,
        ),
    }


def _mouse(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what} acts in human scalp AA as in the mouse models.",
        uncertainty="Human expression data agree in direction (R9); strength unknown.",
        model_treatment="Direction only; the strength is an assumption parameter.",
    )


def _organ_culture(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what}, seen in organ-cultured human follicles, holds in vivo.",
        uncertainty="Organ culture lacks circulating immune cells and lasts days.",
        model_treatment="Direction only; timing is an assumption parameter.",
    )


# -- model ---------------------------------------------------------------------------------------
def build_areata(
    *,
    follicles: int = 4000,
    initial_state: str = "stationary",
    library: Mapping[str, Mapping[str, float]] | None = None,
    rates: Mapping[str, float] | None = None,
) -> ModelDefinition:
    """Healthy scalp follicles with immune-privilege states and the immune library.

    The model starts healthy (IFN-gamma drive 0, every follicle privileged); disease is
    an intervention (see :func:`course`). ``library`` overrides immune-library
    parameters by binding label; ``rates`` overrides :data:`RATES`."""
    lib = {k: {**v, **(library or {}).get(k, {})} for k, v in LIBRARY_PARAMETERS.items()}
    rate = {**RATES, **(rates or {})}
    model = build_hair_cycle(
        follicles=follicles, initial_state=initial_state, name="Alopecia areata"
    )
    model.description = (
        "Scalp follicle cycle (R2) with follicular immune privilege as explicit anagen "
        "states, and shared IFN-gamma / JAK-STAT / CXCL9-11 / IL-15 / CD8+ NKG2D+ "
        "signalling driving privilege collapse, cytotoxic attack and restoration."
    )
    model.assumptions = [
        *model.assumptions,
        "Immune signals are shared by every follicle and follow their inputs at once "
        "(decision D8); there is no per-follicle immune memory or T-cell kinetics.",
        "Only anagen follicles lose privilege or are attacked; catagen, telogen and latency "
        "are unaffected (R8: AA attacks anagen follicles).",
        "Attack ends anagen through dystrophy and premature catagen; follicles are never "
        "destroyed (non-scarring, R8), so viability stays 1.",
        "A restored follicle restarts its anagen clock (its anagen age is reset).",
        "IFN-gamma drive is an input: the T-cell / IFN-gamma feedback loop is lumped into "
        "it, so persistence and relapse depend on the drive staying on.",
    ]
    refs = evidence()
    for rec in refs.values():
        model.graph.add_evidence(rec)
    g = model.graph
    follicle = g.resolve_entity("Follicle")
    phase = follicle.state_schema["phase"].model_copy(update={"values": AREATA_PHASES})
    g.update_entity(follicle.id, state_schema={**follicle.state_schema, "phase": phase})

    schema = {
        name: StateVariableSpec(name=name, unit="1", description=desc)
        for name, (_v, desc) in INPUTS.items()
    } | {name: StateVariableSpec(name=name, unit="1", description=d) for name, d in DERIVED.items()}
    milieu = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:perifollicular_milieu"),
            entity_type=EntityType.ENVIRONMENT,
            name=MILIEU,
            description="Immune signals shared by the follicles of the patch",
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
        "ASSUMPTION: unit value on the relative scale (outputs are 1 at the disease "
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
                id=stable_id(f"binding:hair:areata:{label}"),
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
        "jak_stat_signalling",
        "vitalis.immune.jak_stat_signalling",
        {"cytokine": "ifn_gamma", "jak": "jak", "signal": "ifn_signal"},
        ["xing2014"],
        {"xing2014": _mouse("IFN-gamma signalling through JAK")},
    )
    env_rule(
        "interferon_response",
        "vitalis.immune.interferon_response",
        {"signal": "ifn_signal", "chemokine": "chemokine", "il15": "il15"},
        ["dai2016", "xing2014"],
        {
            "dai2016": _mouse("IFN-inducible CXCL9/10/11"),
            "xing2014": _mouse("Follicular IL-15 up-regulation"),
        },
    )
    env_rule(
        "cytotoxic_activity",
        "vitalis.immune.cytotoxic_activity",
        {
            "chemokine": "chemokine",
            "il15": "il15",
            "jak": "jak",
            "regulation": "regulation",
            "il15_availability": "il15_availability",
            "activity": "cytotoxic_activity",
        },
        ["xing2014", "dai2016"],
        {
            "xing2014": _mouse("CD8+ NKG2D+ effector activation by IL-15 via JAK"),
            "dai2016": _mouse("CXCR3-guided recruitment"),
        },
    )
    env_rule(
        "restoration_signal",
        "vitalis.immune.privilege_restoration",
        {
            "regulation": "regulation",
            "activity": "cytotoxic_activity",
            "drive": "restoration_drive",
        },
        ["ito2004"],
        {"ito2004": _organ_culture("Restoration of MHC class I down-regulation")},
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
                id=stable_id(f"binding:hair:areata:{label}"),
                label=label,
                mechanism_key=CONSTANT_BRIDGEABLE[0],
                mechanism_version=CONSTANT_BRIDGEABLE[1],
                ports={"unit": [PortBinding(entity_id=follicle.id, variable="phase")]},
                # a bridged rate takes its value from the bridge only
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
                id=stable_id(f"bridge:hair:areata:{label}"),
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
                        assumption="ASSUMPTION: no collapse, attack or restoration without "
                        "the signal."
                    ),
                    "slope": ParameterSource(assumption=RATE_NOTES[label]),
                },
            )
        )

    transition(
        "privilege_collapse",
        "anagen",
        COLLAPSED,
        ["ito2004", "gilhar2012"],
        {"ito2004": _organ_culture("IFN-gamma-induced MHC class I expression")},
        "ifn_signal",
    )
    transition(
        "privilege_restoration",
        COLLAPSED,
        "anagen",
        ["ito2004"],
        {"ito2004": _organ_culture("Restoration of MHC class I down-regulation")},
        "restoration_drive",
    )
    transition(
        "cytotoxic_attack",
        COLLAPSED,
        DYSTROPHIC,
        ["xing2014"],
        {"xing2014": _mouse("Cytotoxic attack by CD8+ NKG2D+ T cells")},
        "cytotoxic_activity",
    )
    transition(
        "dystrophic_catagen",
        DYSTROPHIC,
        "catagen",
        ["ito2005"],
        {"ito2005": _organ_culture("IFN-gamma-induced catagen")},
        None,
        event="premature_catagen",
    )
    return model


# -- scenarios -----------------------------------------------------------------------------------
def _target(name: str) -> str:
    return f"{MILIEU}:{name}"


def onset(at_days: float, drive: float = 1.0) -> Intervention:
    """Disease onset: the IFN-gamma drive is switched on and stays on."""
    return Intervention(
        time=Q(at_days, "day"),
        target=_target("ifn_gamma"),
        operation=InterventionOperation.SET,
        value=Q(drive, "1"),
        label="IFN-gamma drive on (disease onset)",
    )


def jak_inhibition(
    start_days: float, end_days: float, factor: float = JAK_INHIBITION_FACTOR
) -> Intervention:
    """Suppression: JAK signalling capacity multiplied by ``factor`` over a window."""
    return Intervention(
        time=Q(start_days, "day"),
        until=Q(end_days, "day"),
        target=_target("jak"),
        operation=InterventionOperation.MULTIPLY,
        value=Q(factor, "1"),
        label="JAK signalling reduced (immune suppression)",
    )


def regulation_restored(start_days: float, end_days: float, level: float) -> Intervention:
    """Restoration of immune regulation: regulatory tone set to ``level`` over a window."""
    return Intervention(
        time=Q(start_days, "day"),
        until=Q(end_days, "day"),
        target=_target("regulation"),
        operation=InterventionOperation.SET,
        value=Q(level, "1"),
        label="Immune regulatory tone raised",
    )


# -- observables ---------------------------------------------------------------------------------
@dataclass(frozen=True)
class Course:
    """Per-observation time course (time in the result's unit)."""

    time: np.ndarray
    hair_loss: np.ndarray  # L(t) = 1 - H(t)/H(0)
    anagen_fraction: np.ndarray  # all anagen states
    catagen_telogen_fraction: np.ndarray
    collapsed_fraction: np.ndarray  # collapsed + dystrophic (privilege lost)
    immune_infiltration: np.ndarray  # collapsed fraction x effector activity
    inflammatory_signal: np.ndarray  # IFN-gamma JAK-STAT signal
    viability: np.ndarray  # fraction of follicles not destroyed (always 1 here)


def _column(result: SimulationResult, label: str) -> np.ndarray:
    i = next(i for i, v in enumerate(result.variables) if v.name == label)
    return np.asarray(result.values[:, i], dtype=float)


def course_of(result: SimulationResult) -> Course:
    pop = "Scalp follicles"
    counts = {s: _column(result, f"{pop}.{s}") for s in AREATA_PHASES}

    def total(states: tuple[str, ...]) -> np.ndarray:
        return np.asarray(np.sum([counts[s] for s in states], axis=0), dtype=float)

    n = total(AREATA_PHASES)
    hair = total(HAIR_BEARING)
    anagen = total(ANAGEN_STATES)
    collapsed = (counts[COLLAPSED] + counts[DYSTROPHIC]) / n
    activity = _column(result, f"{MILIEU}.cytotoxic_activity")
    return Course(
        time=np.asarray(result.times, dtype=float),
        hair_loss=1.0 - hair / hair[0],
        anagen_fraction=anagen / n,
        catagen_telogen_fraction=(counts["catagen"] + counts["telogen"]) / n,
        collapsed_fraction=collapsed,
        immune_infiltration=collapsed * activity,
        inflammatory_signal=_column(result, f"{MILIEU}.ifn_signal"),
        viability=np.ones_like(n),
    )


def first_time(t: np.ndarray, condition: np.ndarray) -> float:
    """First time at which ``condition`` holds (nan if never)."""
    idx = np.flatnonzero(condition)
    return float(t[idx[0]]) if idx.size else float("nan")


# -- comparison with the frozen A5 targets (validation-targets.md) -------------------------------
WEEK = 7.0  # days


@dataclass(frozen=True)
class TargetComparison:
    target: str
    value: str
    criterion: str
    passed: bool | None  # None: not evaluable (precondition not met)
    note: str = ""


@dataclass(frozen=True)
class Protocol:
    """The fixed protocol used for AA1-AA5 (weeks after the stated event)."""

    established_loss: float = 0.5  # L at which loss counts as established (AA4 needs >= 0.5)
    max_onset_weeks: float = 104.0
    suppression_weeks: float = 52.0  # R24: withdrawal after 52 weeks of JAK inhibition
    follow_up_weeks: float = 40.0
    persistence_weeks: float = 36.0  # R23: week 36
    regrowth_weeks: float = 26.0  # AA3: 6 months


def _simulate(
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
        raise RuntimeError(f"areata run failed: {result.validation}")
    return result


def compare_targets(
    model: ModelDefinition | None = None,
    *,
    seed: int = 1,
    protocol: Protocol | None = None,
    jak_factor: float = JAK_INHIBITION_FACTOR,
) -> tuple[list[TargetComparison], dict[str, Course]]:
    """Run the fixed A5 protocol and compare with AA1-AA5. Returns the comparisons and
    the courses (``untreated``: onset only; ``suppressed``: onset, JAK inhibition from
    established loss for ``suppression_weeks``, then withdrawal)."""
    pr = protocol or Protocol()
    model = model or build_areata()
    untreated = course_of(
        _simulate(model, (pr.max_onset_weeks + pr.persistence_weeks) * WEEK, (onset(0.0),), seed)
    )
    weeks = untreated.time / WEEK
    t_est = first_time(weeks, untreated.hair_loss >= pr.established_loss)
    out: list[TargetComparison] = []
    if not np.isfinite(t_est):
        note = f"hair loss never reached {pr.established_loss} within {pr.max_onset_weeks} weeks"
        for name in ("AA1", "AA2", "AA3", "AA4"):
            out.append(TargetComparison(name, "-", "established loss first", None, note))
        return out, {"untreated": untreated}

    # AA4: persistence without intervention
    window = (weeks >= t_est) & (weeks <= t_est + pr.persistence_weeks)
    min_loss = float(untreated.hair_loss[window].min())
    out.append(
        TargetComparison(
            "AA4",
            f"minimum L over {pr.persistence_weeks:g} weeks from established loss "
            f"(week {t_est:g}): {min_loss:.3f}",
            "L stays above 0.20",
            min_loss > 0.20,
        )
    )

    w_start, w_end = t_est * WEEK, (t_est + pr.suppression_weeks) * WEEK
    total = w_end + pr.follow_up_weeks * WEEK
    sup = course_of(
        _simulate(model, total, (onset(0.0), jak_inhibition(w_start, w_end, jak_factor)), seed)
    )
    sw = sup.time / WEEK
    i0 = int(np.argmin(np.abs(sw - t_est)))
    l0 = float(sup.hair_loss[i0])
    i26 = int(np.argmin(np.abs(sw - (t_est + pr.regrowth_weeks))))
    regrowth = (l0 - float(sup.hair_loss[i26])) / l0 if l0 > 0 else float("nan")
    out.append(
        TargetComparison(
            "AA3",
            f"regrowth fraction R at {pr.regrowth_weeks:g} weeks of suppression: "
            f"{regrowth:.3f} (L from {l0:.3f} to {float(sup.hair_loss[i26]):.3f})",
            "R >= 0.5 within 26 weeks",
            regrowth >= 0.5,
        )
    )

    iw = int(np.argmin(np.abs(sw - (t_est + pr.suppression_weeks))))
    lw = float(sup.hair_loss[iw])
    after = sw > sw[iw]
    lag = first_time(sw[after] - sw[iw], sup.hair_loss[after] - lw > 0.20)
    at4 = float(np.interp(sw[iw] + 4, sw, sup.hair_loss)) - lw
    responder = lw <= 0.20
    note = (
        ""
        if responder
        else f"precondition not met: L at withdrawal is {lw:.3f} (> 0.20, not a responder)"
    )
    out.append(
        TargetComparison(
            "AA1",
            f"time to loss of benefit after withdrawal: {lag:g} weeks; loss at 4 weeks "
            f"{at4:+.3f}; L at withdrawal {lw:.3f}",
            "no loss of benefit by 4 weeks; loss of benefit in (8, 24] weeks",
            (at4 <= 0.20 and 8 < lag <= 24) if responder else None,
            note,
        )
    )
    out.append(
        TargetComparison(
            "AA2",
            f"time to loss of benefit: {lag:g} weeks",
            "within a factor of 2 of 8.5 weeks (4.25-17)",
            (4.25 <= lag <= 17) if responder else None,
            note,
        )
    )

    # AA5: cycle-phase shift during attack and recovery (direction only)
    i_est = int(np.argmin(np.abs(weeks - t_est)))
    attack = (
        untreated.anagen_fraction[i_est] < untreated.anagen_fraction[0]
        and untreated.catagen_telogen_fraction[i_est] > untreated.catagen_telogen_fraction[0]
    )
    # "Before" values come from the untreated run at the same instant: both runs are
    # identical until suppression starts, and the suppressed run's observation at that
    # instant is taken after the intervention has been applied. (The first comparison,
    # committed before any run, read the suppressed run there and so compared the
    # suppressed signal with itself; corrected after that run, see the model card.)
    before_anagen = untreated.anagen_fraction[i_est]
    before_signal = untreated.inflammatory_signal[i_est]
    recovery = (
        sup.anagen_fraction[i26] > before_anagen and sup.inflammatory_signal[i26] < before_signal
    )
    out.append(
        TargetComparison(
            "AA5",
            f"anagen {untreated.anagen_fraction[0]:.3f} -> {untreated.anagen_fraction[i_est]:.3f}"
            f", catagen+telogen {untreated.catagen_telogen_fraction[0]:.3f} -> "
            f"{untreated.catagen_telogen_fraction[i_est]:.3f} during attack; under suppression "
            f"anagen {before_anagen:.3f} -> {sup.anagen_fraction[i26]:.3f}, "
            f"signal {before_signal:.3f} -> {sup.inflammatory_signal[i26]:.3f}",
            "attack: anagen down, catagen+telogen up; recovery: anagen up while the "
            "inflammatory signal falls",
            bool(attack and recovery),
        )
    )
    return out, {"untreated": untreated, "suppressed": sup}
