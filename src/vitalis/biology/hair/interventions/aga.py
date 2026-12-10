"""Androgenetic alopecia intervention worked example (A8).

Baseline is the untreated male-balding scalp. The single perturbations are a timed
reduction of systemic androgen exposure (x0.3 from month 0) and a timed slowing of
re-entry into cycling (the latency-exit mean x2.0, which lowers the number of
miniaturizing cycles over the horizon); the combination is both. Both are **timed**, so
under D11 they run under the **absolute** setpoint reading. Primary observable: functional
(terminal) fraction at the horizon (higher is more desirable). Off-target observables:
the mean number of cycles and the anagen fraction.

Every magnitude is an ASSUMPTION of the research model; nothing here is a clinical finding
and no result is a treatment recommendation (explicit negation). Per D11 the setpoint
*definition* is fixed (absolute) but its *value* is not anchored, so the report carries a
mandatory x0.85-1.15 band.
"""

from __future__ import annotations

from collections.abc import Callable

from vitalis.application.experiments import ExperimentCondition
from vitalis.biology.hair.diseases.aga import build_aga, summarize
from vitalis.biology.hair.interventions.worked_example import WorkedExampleSpec
from vitalis.discovery.ranking import EvidenceQuality
from vitalis.discovery.sensitivity import model_parameters
from vitalis.discovery.uncertainty import ParameterDistribution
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

EXPOSURE_TARGET = "Systemic circulation:testosterone"
SETPOINT_HANDLE = "miniaturization.setpoint"


def _final_summary(attr: str) -> Callable[[SimulationResult], float]:
    def fn(result: SimulationResult) -> float:
        return float(getattr(summarize(result)[-1], attr))

    return fn


def build_aga_example(
    *, follicles: int = 400, horizon_months: float = 120.0, replicates: int = 2, base_seed: int = 11
) -> WorkedExampleSpec:
    model = build_aga(follicles=follicles, profile="male_balding")
    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=horizon_months,
        observation_interval=horizon_months / 4,
        time_unit="month",
        snapshot_every=1,
    )
    baseline = ExperimentCondition(name="control", description="untreated male-balding scalp")
    exposure = InterventionContract(
        name="androgen exposure reduced (x0.3)",
        perturbation_type=PerturbationType.RECEPTOR_MODULATION,
        kind=InterventionKind.TIMED,
        target=EXPOSURE_TARGET,
        mechanism_of_action=(
            "systemic androgen exposure is set to 0.3 of reference from month 0, lowering "
            "the DHT signal that drives miniaturization at re-entry"
        ),
        selectivity=(
            "acts on shared exposure only; it does not move the per-follicle receptor or "
            "the setpoint (the clean lever of findings-2026-12-09 §4)"
        ),
        setpoint_reading=SetpointReading.ABSOLUTE,
        interventions=(
            Intervention(
                time=Q(0.0, "month"),
                target=EXPOSURE_TARGET,
                operation=InterventionOperation.SET,
                value=Q(0.3, "1"),
                label="exposure set to 0.3 from month 0",
            ),
        ),
        primary_observable="functional_fraction",
        off_target_effects=(
            OffTargetEffect(
                observable="mean_cycles",
                note="more re-entries over the horizon is a collateral change to report",
            ),
        ),
        evidence_refs=(ParameterSource(assumption="exposure factor 0.3 is an assumption"),),
    )
    reentry = InterventionContract(
        name="re-entry slowed (x2.0)",
        perturbation_type=PerturbationType.ENVIRONMENTAL_CHANGE,
        kind=InterventionKind.TIMED,
        target="latency_exit.mean",
        mechanism_of_action=(
            "the mean latency before a follicle re-enters cycling is multiplied by 2.0 "
            "from month 0; slower re-entry lowers the number of miniaturizing cycles over "
            "the horizon, a generic cycle-timing lever independent of the androgen pathway"
        ),
        selectivity="acts on the latency-exit transition parameter only",
        setpoint_reading=SetpointReading.ABSOLUTE,
        interventions=(
            Intervention(
                time=Q(0.0, "month"),
                target="latency_exit.mean",
                operation=InterventionOperation.MULTIPLY,
                value=Q(2.0, "1"),
                label="latency-exit mean x2.0 from month 0",
            ),
        ),
        primary_observable="functional_fraction",
        evidence_refs=(ParameterSource(assumption="re-entry-slowing factor is an assumption"),),
    )
    setpoint_nominal = model_parameters(model)[SETPOINT_HANDLE].value
    uncertainty = (
        SETPOINT_HANDLE,
        ParameterDistribution.from_range(0.85 * setpoint_nominal, 1.15 * setpoint_nominal),
    )
    return WorkedExampleSpec(
        name="AGA intervention worked example",
        disease_family="androgenetic alopecia",
        model=model,
        solver=solver,
        base_seed=base_seed,
        replicates=replicates,
        baseline=baseline,
        contracts={"exposure_reduction": exposure, "reentry_slowing": reentry},
        combination=("exposure+reentry", ["exposure_reduction", "reentry_slowing"]),
        observable_fns={
            "functional_fraction": _final_summary("functional_fraction"),
            "anagen_fraction": _final_summary("anagen_fraction"),
            "mean_cycles": _final_summary("mean_cycles"),
        },
        primary_observable="functional_fraction",
        off_target_observables=("mean_cycles", "anagen_fraction"),
        orientation={
            "functional_fraction": "increase",
            "anagen_fraction": "increase",
            "mean_cycles": "increase",
        },
        evidence_quality={
            "exposure_reduction": EvidenceQuality.MODERATE,
            "reentry_slowing": EvidenceQuality.ASSUMPTION,
            "exposure+reentry": EvidenceQuality.ASSUMPTION,
        },
        setpoint_reading=SetpointReading.ABSOLUTE,
        setpoint_band=(0.85, 1.0, 1.15),
        setpoint_handle=SETPOINT_HANDLE,
        uncertainty=uncertainty,
    )


__all__ = ["build_aga_example"]
