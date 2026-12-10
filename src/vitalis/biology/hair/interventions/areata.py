"""Alopecia areata intervention worked example (A8).

Baseline is established disease (IFN-gamma drive on). The single perturbations are a timed
reduction of JAK signalling capacity and a timed rise in immune regulatory tone; the
combination is both. Primary observable: hair loss L at the horizon (lower is more
desirable). Off-target observables: the residual inflammatory signal and the catagen +
telogen phase shift.

Every magnitude is an ASSUMPTION of the research model; nothing here is a clinical finding
and no result is a treatment recommendation (explicit negation).
"""

from __future__ import annotations

from collections.abc import Callable

from vitalis.application.experiments import ExperimentCondition
from vitalis.biology.hair.diseases.areata import (
    JAK_INHIBITION_FACTOR as _JAK_FACTOR,
)
from vitalis.biology.hair.diseases.areata import (
    build_areata,
    course_of,
    jak_inhibition,
    onset,
    regulation_restored,
)
from vitalis.biology.hair.interventions.worked_example import WorkedExampleSpec
from vitalis.discovery.ranking import EvidenceQuality
from vitalis.domain.component_provenance import ParameterSource
from vitalis.domain.intervention import (
    InterventionContract,
    InterventionKind,
    OffTargetEffect,
    PerturbationType,
    SetpointReading,
)
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

WEEK = 7.0


def _final(attr: str) -> Callable[[SimulationResult], float]:
    def fn(result: SimulationResult) -> float:
        return float(getattr(course_of(result), attr)[-1])

    return fn


def build_areata_example(
    *, follicles: int = 600, horizon_weeks: float = 52.0, replicates: int = 2, base_seed: int = 11
) -> WorkedExampleSpec:
    model = build_areata(follicles=follicles)
    days = horizon_weeks * WEEK
    start = 12.0 * WEEK  # suppression begins once disease is established
    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=days, observation_interval=WEEK, time_unit="day"
    )
    baseline = ExperimentCondition(
        name="control",
        description="established disease, no perturbation",
        interventions=(onset(0.0),),
    )
    jak = InterventionContract(
        name="JAK signalling reduced",
        perturbation_type=PerturbationType.RECEPTOR_MODULATION,
        kind=InterventionKind.TIMED,
        target="Perifollicular milieu:jak",
        mechanism_of_action=(
            "JAK signalling capacity is multiplied down over the window, reducing the "
            "IFN-gamma/JAK-STAT signal that drives privilege collapse and cytotoxic attack"
        ),
        selectivity="acts on the shared JAK signal only; no direct effect on the cycle rates",
        setpoint_reading=SetpointReading.NOT_APPLICABLE,
        interventions=(jak_inhibition(start, days, _JAK_FACTOR),),
        primary_observable="hair_loss",
        off_target_effects=(
            OffTargetEffect(
                observable="inflammatory_signal",
                note="residual IFN-gamma JAK-STAT signal under the perturbation",
            ),
        ),
        evidence_refs=(
            ParameterSource(assumption="JAK inhibition leaves 10% of signalling (assumption)"),
        ),
    )
    regulation = InterventionContract(
        name="immune regulatory tone raised",
        perturbation_type=PerturbationType.ENVIRONMENTAL_CHANGE,
        kind=InterventionKind.TIMED,
        target="Perifollicular milieu:regulation",
        mechanism_of_action=(
            "regulatory tone is raised over the window, a different mechanism from JAK "
            "reduction: it restores the normal immune regulation that keeps privilege intact"
        ),
        selectivity="acts on the regulatory-tone input only",
        setpoint_reading=SetpointReading.NOT_APPLICABLE,
        interventions=(regulation_restored(start, days, level=3.0),),
        primary_observable="hair_loss",
        evidence_refs=(ParameterSource(assumption="regulatory-tone level is an assumption"),),
    )
    return WorkedExampleSpec(
        name="Areata intervention worked example",
        disease_family="alopecia areata",
        model=model,
        solver=solver,
        base_seed=base_seed,
        replicates=replicates,
        baseline=baseline,
        contracts={"jak_reduction": jak, "regulation_raised": regulation},
        combination=("jak+regulation", ["jak_reduction", "regulation_raised"]),
        observable_fns={
            "hair_loss": _final("hair_loss"),
            "inflammatory_signal": _final("inflammatory_signal"),
            "catagen_telogen": _final("catagen_telogen_fraction"),
        },
        primary_observable="hair_loss",
        off_target_observables=("inflammatory_signal", "catagen_telogen"),
        orientation={
            "hair_loss": "decrease",
            "inflammatory_signal": "decrease",
            "catagen_telogen": "decrease",
        },
        evidence_quality={
            "jak_reduction": EvidenceQuality.MODERATE,
            "regulation_raised": EvidenceQuality.WEAK,
            "jak+regulation": EvidenceQuality.WEAK,
        },
    )


__all__ = ["build_areata_example"]
