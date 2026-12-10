"""Effluvium / injury intervention worked example (A8).

Baseline is sustained traction injury (a window of elevated injury with a non-zero
permanent-loss persistence). The single perturbations act on two **distinct, non-bridged**
levers: accelerating matrix recovery (the matrix-recovery rate is doubled, so the injured
matrix resets to telogen sooner) and accelerating regrowth (faster latency exit back to
anagen). The combination is both.
Primary observable: hair loss L at the horizon (lower is more desirable). Off-target
observables: the permanent lost fraction and the shedding (injured) fraction.

This example reports the model's TE recovery observable but does **not** score it against
TD1/TD2 — that held-out comparison is a later milestone (validation-targets.md). Every
magnitude is an ASSUMPTION; nothing here is a clinical finding and no result is a treatment
recommendation (explicit negation).
"""

from __future__ import annotations

from collections.abc import Callable

from vitalis.application.experiments import ExperimentCondition
from vitalis.biology.hair.diseases.injury import build_injury, course_of, traction
from vitalis.biology.hair.interventions.worked_example import WorkedExampleSpec
from vitalis.discovery.ranking import EvidenceQuality
from vitalis.domain.component_provenance import ParameterSource
from vitalis.domain.intervention import (
    InterventionContract,
    InterventionKind,
    InterventionOperation,
    OffTargetEffect,
    PerturbationType,
    SetpointReading,
)
from vitalis.domain.units import Q
from vitalis.simulation.events import Intervention
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind


def _final(attr: str) -> Callable[[SimulationResult], float]:
    def fn(result: SimulationResult) -> float:
        return float(getattr(course_of(result), attr)[-1])

    return fn


def build_effluvium_example(
    *, follicles: int = 600, horizon_days: float = 365.0, replicates: int = 2, base_seed: int = 11
) -> WorkedExampleSpec:
    model = build_injury(follicles=follicles)
    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=horizon_days, observation_interval=14.0, time_unit="day"
    )
    baseline = ExperimentCondition(
        name="control",
        description="sustained traction injury with permanent loss",
        interventions=tuple(traction(0.0, 180.0)),
    )
    recovery = InterventionContract(
        name="matrix recovery accelerated (rate x2.0)",
        perturbation_type=PerturbationType.MATRIX_REMODELING,
        kind=InterventionKind.TIMED,
        target="matrix_recovery.rate",
        mechanism_of_action=(
            "the matrix-recovery rate is doubled, halving the mean time an injured matrix "
            "spends dystrophic before resetting to telogen, so follicles leave the shedding "
            "state (and its loss hazard) sooner"
        ),
        selectivity="acts on the matrix-recovery transition only; not bridged from an input",
        setpoint_reading=SetpointReading.NOT_APPLICABLE,
        interventions=(
            Intervention(
                time=Q(0.0, "day"),
                target="matrix_recovery.rate",
                operation=InterventionOperation.MULTIPLY,
                value=Q(2.0, "1"),
                label="matrix-recovery rate x2.0",
            ),
        ),
        primary_observable="hair_loss",
        off_target_effects=(
            OffTargetEffect(
                observable="injured_fraction",
                note="shedding (dystrophic) fraction over the window",
            ),
        ),
        evidence_refs=(
            ParameterSource(assumption="recovery-acceleration factor is an assumption"),
        ),
    )
    regrowth = InterventionContract(
        name="regrowth accelerated (latency exit x0.5)",
        perturbation_type=PerturbationType.ENVIRONMENTAL_CHANGE,
        kind=InterventionKind.TIMED,
        target="latency_exit.mean",
        mechanism_of_action=(
            "the mean latency (empty-follicle) duration is halved, so shed follicles "
            "re-enter anagen and refill the hair-bearing pool sooner"
        ),
        selectivity="acts on the latency-exit transition only",
        setpoint_reading=SetpointReading.NOT_APPLICABLE,
        interventions=(
            Intervention(
                time=Q(0.0, "day"),
                target="latency_exit.mean",
                operation=InterventionOperation.MULTIPLY,
                value=Q(0.5, "1"),
                label="latency-exit mean x0.5",
            ),
        ),
        primary_observable="hair_loss",
        evidence_refs=(
            ParameterSource(assumption="regrowth-acceleration factor is an assumption"),
        ),
    )
    return WorkedExampleSpec(
        name="Effluvium intervention worked example",
        disease_family="effluvium / injury",
        model=model,
        solver=solver,
        base_seed=base_seed,
        replicates=replicates,
        baseline=baseline,
        contracts={"matrix_recovery": recovery, "regrowth": regrowth},
        combination=("recovery+regrowth", ["matrix_recovery", "regrowth"]),
        observable_fns={
            "hair_loss": _final("hair_loss"),
            "lost_fraction": _final("lost_fraction"),
            "injured_fraction": _final("injured_fraction"),
        },
        primary_observable="hair_loss",
        off_target_observables=("lost_fraction", "injured_fraction"),
        orientation={
            "hair_loss": "decrease",
            "lost_fraction": "decrease",
            "injured_fraction": "decrease",
        },
        evidence_quality={
            "matrix_recovery": EvidenceQuality.ASSUMPTION,
            "regrowth": EvidenceQuality.ASSUMPTION,
            "recovery+regrowth": EvidenceQuality.ASSUMPTION,
        },
    )


__all__ = ["build_effluvium_example"]
