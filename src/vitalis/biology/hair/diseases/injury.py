"""Anagen effluvium and follicular injury (milestone A6).

Anagen effluvium is abrupt loss of *growing* hair after an insult to the rapidly
proliferating hair-matrix keratinocytes (chemotherapy, radiation, some toxins): the
shaft narrows or fractures and is shed within days to weeks, in contrast to the delayed,
synchronized telogen shedding of telogen effluvium (A2). When the insult is transient
the matrix recovers and the hair regrows; when injury is *persistent* (chronic
mechanical traction, repeated insult) it can progress to permanent, scarring loss
(R32, R33).

One state is added to the healthy cycle::

    anagen --matrix injury--> injured_matrix --recovery--> telogen  (reversible)
                                     |
                           persistent injury
                                     v
                                   lost      (absorbing: permanent loss / secondary
                                              fibrosis)

* ``injured_matrix`` is the dystrophic, shedding anagen follicle; it is **reversible**
  (the matrix recovers and the follicle re-enters the cycle through telogen);
* ``lost`` is **absorbing** (decision D9) - the same kind of irreversible endpoint as
  the scarred state of :mod:`vitalis.biology.hair.diseases.scarring`. Persistent injury
  routed here is "secondary fibrosis". A fully mechanistic coupling (driving ``lost``
  through the fibrosis library's ECM pathway) is obtained by composing with
  :func:`~vitalis.biology.hair.diseases.scarring.build_scarring`; here it is a single
  absorbing transition.

The insult is an environment input (``injury``), and the fraction that becomes permanent
is a second input (``persistence``); both drive transition rates through scale bridges,
so a transient pulse and a sustained injury are the *same model* under different
interventions. The injury-mechanism interface is extensible: a new insult is a new
scenario constructor over these two inputs. Every rate is an ASSUMPTION; directions come
from the cited reviews; nothing is reviewed or calibrated. See
``docs/research/alopecia/models/injury.md``.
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

MILIEU = "Injury milieu"
INJURED, LOST = "injured_matrix", "lost"
INJURY_PHASES = (*PHASES, INJURED, LOST)
#: Follicles carrying a hair. The injured (dystrophic) follicle is shedding, so it is
#: not counted as hair-bearing; the lost follicle is gone.
HAIR_BEARING = ("anagen", "catagen", "telogen")
_VERIFIED = datetime(2026, 12, 9, tzinfo=UTC)

#: Environment inputs (relative) and their uninjured values.
INPUTS: dict[str, tuple[float, str]] = {
    "injury": (0.0, "Insult intensity to the proliferating matrix (1 = reference strong insult)"),
    "persistence": (0.0, "Fraction of injury that becomes permanent (0 = fully reversible)"),
}

#: Rates per month at the reference (signal = 1). ASSUMPTIONS, see RATE_NOTES.
RATES: dict[str, float] = {
    "matrix_injury": 8.0,  # bridged from injury (anagen -> injured_matrix); ~ days
    "matrix_recovery": 4.0,  # constant (injured_matrix -> telogen); reversible
    "persistent_loss": 2.0,  # bridged from persistence (injured_matrix -> lost); absorbing
}
RATE_NOTES: dict[str, str] = {
    "matrix_injury": "ASSUMPTION: a strong insult injures a proliferating anagen matrix "
    "within days (rate 8/month per unit injury). Anagen effluvium appears days to a "
    "couple of weeks after the insult (R32); no per-follicle rate is known.",
    "matrix_recovery": "ASSUMPTION: an injured matrix sheds its dystrophic hair and resets "
    "to telogen at 4/month (about a week) when the insult has passed; regrowth then "
    "follows the normal latency -> anagen path (R32: regrowth after chemotherapy).",
    "persistent_loss": "ASSUMPTION: under persistent injury a fraction of follicles is lost "
    "permanently at 2/month per unit persistence; chronic traction can convert a "
    "non-scarring alopecia into a scarring one (R33).",
}

#: Scenario defaults (ASSUMPTION).
TOXIC_INJURY = 1.0  # strong acute insult (e.g. cytotoxic chemotherapy)
TRACTION_INJURY = 0.3  # sustained low-grade mechanical injury
TRACTION_PERSISTENCE = 0.5  # half of traction injury becomes permanent


# -- evidence ------------------------------------------------------------------------------------
def evidence() -> dict[str, EvidenceRecord]:
    """Mechanism evidence for A6 injury (registry R32-R33)."""

    def rec(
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
            publication_kind=PublicationKind.REVIEW,
            verification=BibliographicVerification(
                database="europe_pmc",
                verified_by="AI assistant (bibliographic identity only)",
                verified_at=_VERIFIED,
                doi=doi,
                pmid=pmid,
                pmcid=pmcid,
            ),
        )

    return {
        "paus2013": rec(
            "paus2013",
            "Pathobiology of chemotherapy-induced hair loss",
            ["R. Paus", "I. S. Haslam", "A. A. Sharov", "V. A. Botchkarev"],
            2013,
            "10.1016/s1470-2045(12)70553-3",
            "23369683",
            "Cytotoxic chemotherapy injures the rapidly proliferating anagen hair matrix, "
            "causing dystrophic anagen effluvium (abrupt shedding of growing hair) days to "
            "weeks after exposure; hair usually regrows once the insult ends, but severe or "
            "repeated injury can cause permanent alopecia",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp",
                disease_context="chemotherapy-induced alopecia (anagen effluvium)",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
                effect_direction="increase",
            ),
            ["Review; mechanism and timing in words, not per-follicle rates"],
        ),
        "billero2018": rec(
            "billero2018",
            "Traction alopecia: the root of the problem",
            ["V. Billero", "M. Miteva"],
            2018,
            "10.2147/ccid.s137296",
            "29670386",
            "Prolonged mechanical traction first causes a reversible, non-scarring hair loss; "
            "sustained traction can progress to permanent, scarring alopecia with follicular "
            "dropout",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp",
                disease_context="traction alopecia",
                experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL,
                effect_direction="increase",
            ),
            ["Review; the reversible-to-permanent transition is qualitative"],
            pmcid="PMC5896661",
        ),
    }


def _clinical(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what} (human clinical description) is represented at a per-follicle rate.",
        uncertainty="The reviews give timing and direction in words, not rates.",
        model_treatment="Direction and rough timescale only; the rate is an assumption.",
    )


# -- model ---------------------------------------------------------------------------------------
def build_injury(
    *,
    follicles: int = 4000,
    initial_state: str = "stationary",
    rates: Mapping[str, float] | None = None,
) -> ModelDefinition:
    """Healthy scalp follicles with a proliferating-matrix injury pathway.

    The model starts uninjured (``injury`` = 0); an insult is an intervention
    (see :func:`toxic_insult`, :func:`traction`)."""
    rate = {**RATES, **(rates or {})}
    model = build_hair_cycle(
        follicles=follicles, initial_state=initial_state, name="Anagen effluvium / injury"
    )
    model.description = (
        "Scalp follicle cycle (R2) with a proliferating-matrix injury state that recovers "
        "(reversible anagen effluvium) or, under persistent injury, is lost permanently."
    )
    model.assumptions = [
        *model.assumptions,
        "Only anagen follicles (proliferating matrix) are injured (R32).",
        "The injured matrix is reversible; the lost state is absorbing (decision D9).",
        "Injury signals are shared and act at once (decisions D4, D8).",
        "A recovered follicle re-enters the cycle through telogen and then its normal "
        "latency, so regrowth is delayed by the cycle, not scripted.",
    ]
    refs = evidence()
    for r in refs.values():
        model.graph.add_evidence(r)
    g = model.graph
    follicle = g.resolve_entity("Follicle")
    phase = follicle.state_schema["phase"].model_copy(update={"values": INJURY_PHASES})
    g.update_entity(follicle.id, state_schema={**follicle.state_schema, "phase": phase})

    schema = {
        name: StateVariableSpec(name=name, unit="1", description=desc)
        for name, (_v, desc) in INPUTS.items()
    }
    milieu = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:injury_milieu"),
            entity_type=EntityType.ENVIRONMENT,
            name=MILIEU,
            description="Injury signals shared by the follicles of the affected area",
            state_schema=schema,
        )
    )
    for name, (value, _d) in INPUTS.items():
        model.set_initial(milieu.id, Q(value, "1"), name)

    def transition(
        label: str,
        source: str,
        target: str,
        cites: list[str],
        signal: str | None,
        event: str | None = None,
    ) -> None:
        b = model.add_binding(
            MechanismBinding(
                id=stable_id(f"binding:hair:injury:{label}"),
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
                species_transfers={refs[c].id: _clinical(label.replace("_", " ")) for c in cites},
            )
        )
        if signal is None:
            return
        model.add_bridge(
            ScaleBridge(
                id=stable_id(f"bridge:hair:injury:{label}"),
                label=f"{label}_rate",
                source=PortBinding(entity_id=milieu.id, variable=signal),
                target_binding_id=b.id,
                target_parameter="rate",
                mapping=BridgeMapping(
                    kind=MappingKind.LINEAR,
                    parameters={"intercept": Q(0, "1/month"), "slope": Q(rate[label], "1/month")},
                ),
                aggregation=BridgeAggregation.SHARED,
                assumptions=(f"The rate is proportional to '{signal}'; " + RATE_NOTES[label],),
                approximations=("Every follicle sees the same signal (decision D4).",),
                evidence_ids=tuple(refs[c].id for c in cites),
                validation_status=EvidenceStatus.UNVALIDATED,
                parameter_sources={
                    "intercept": ParameterSource(
                        assumption="ASSUMPTION: no injury or permanent loss without the signal."
                    ),
                    "slope": ParameterSource(assumption=RATE_NOTES[label]),
                },
            )
        )

    transition("matrix_injury", "anagen", INJURED, ["paus2013"], "injury", event="anagen_effluvium")
    transition(
        "matrix_recovery", INJURED, "telogen", ["paus2013"], None, event="dystrophic_shedding"
    )
    transition(
        "persistent_loss", INJURED, LOST, ["billero2018"], "persistence", event="permanent_loss"
    )
    return model


# -- scenarios -----------------------------------------------------------------------------------
def _target(name: str) -> str:
    return f"{MILIEU}:{name}"


def toxic_insult(
    at_days: float, duration_days: float = 21.0, intensity: float = TOXIC_INJURY
) -> Intervention:
    """A transient cytotoxic insult (e.g. a chemotherapy cycle): a pulse of ``injury``
    with no persistence, so the matrix recovers fully."""
    return Intervention(
        time=Q(at_days, "day"),
        until=Q(at_days + duration_days, "day"),
        target=_target("injury"),
        operation=InterventionOperation.SET,
        value=Q(intensity, "1"),
        label="Cytotoxic insult (anagen effluvium)",
    )


def traction(
    start_days: float,
    end_days: float,
    intensity: float = TRACTION_INJURY,
    persistence: float = TRACTION_PERSISTENCE,
) -> list[Intervention]:
    """Sustained mechanical traction: a lower injury held over a long window, with a
    non-zero ``persistence`` so a fraction of follicles is lost permanently."""
    return [
        Intervention(
            time=Q(start_days, "day"),
            until=Q(end_days, "day"),
            target=_target("injury"),
            operation=InterventionOperation.SET,
            value=Q(intensity, "1"),
            label="Mechanical traction (injury)",
        ),
        Intervention(
            time=Q(start_days, "day"),
            until=Q(end_days, "day"),
            target=_target("persistence"),
            operation=InterventionOperation.SET,
            value=Q(persistence, "1"),
            label="Traction persistence (permanent fraction)",
        ),
    ]


# -- observables ---------------------------------------------------------------------------------
@dataclass(frozen=True)
class InjuryCourse:
    time: np.ndarray
    hair_loss: np.ndarray  # L(t) = 1 - H(t)/H(0)
    anagen_fraction: np.ndarray
    injured_fraction: np.ndarray  # dystrophic, shedding
    lost_fraction: np.ndarray  # permanent (absorbing)
    cycling_fraction: np.ndarray  # the four healthy-cycle phases


def _column(result: SimulationResult, label: str) -> np.ndarray:
    i = next(i for i, v in enumerate(result.variables) if v.name == label)
    return np.asarray(result.values[:, i], dtype=float)


def course_of(result: SimulationResult) -> InjuryCourse:
    pop = "Scalp follicles"
    counts = {s: _column(result, f"{pop}.{s}") for s in INJURY_PHASES}

    def total(states: tuple[str, ...]) -> np.ndarray:
        return np.asarray(np.sum([counts[s] for s in states], axis=0), dtype=float)

    n = total(INJURY_PHASES)
    hair = total(HAIR_BEARING)
    return InjuryCourse(
        time=np.asarray(result.times, dtype=float),
        hair_loss=1.0 - hair / hair[0],
        anagen_fraction=counts["anagen"] / n,
        injured_fraction=counts[INJURED] / n,
        lost_fraction=counts[LOST] / n,
        cycling_fraction=total(PHASES) / n,
    )


def first_time(t: np.ndarray, condition: np.ndarray) -> float:
    idx = np.flatnonzero(condition)
    return float(t[idx[0]]) if idx.size else float("nan")


def _run(
    model: ModelDefinition,
    days: float,
    interventions: tuple[Intervention, ...],
    seed: int,
    step: float,
) -> SimulationResult:
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.factory import compile_for, create_simulation
    from vitalis.simulation.lifecycle import SimulationStatus
    from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=days, observation_interval=step, time_unit="day"
    )
    result = create_simulation(compiled, cfg, seed=seed, interventions=interventions).run()
    if result.status is not SimulationStatus.COMPLETED:
        raise RuntimeError(f"injury run failed: {result.validation}")
    return result


@dataclass(frozen=True)
class EffluviumSummary:
    peak_loss: float
    peak_day: float
    final_loss: float
    permanent_loss: float
    recovered: bool  # final loss returned near baseline (< 0.1)


def simulate_effluvium(
    model: ModelDefinition | None = None,
    *,
    interventions: tuple[Intervention, ...],
    seed: int = 1,
    days: float = 540.0,
    step: float = 7.0,
) -> tuple[EffluviumSummary, InjuryCourse]:
    """Run an injury scenario and summarize the shedding peak and recovery."""
    model = model or build_injury()
    course = course_of(_run(model, days, interventions, seed, step))
    peak_i = int(np.argmax(course.hair_loss))
    return (
        EffluviumSummary(
            peak_loss=float(course.hair_loss[peak_i]),
            peak_day=float(course.time[peak_i]),
            final_loss=float(course.hair_loss[-1]),
            permanent_loss=float(course.lost_fraction[-1]),
            recovered=bool(course.hair_loss[-1] < 0.10),
        ),
        course,
    )
