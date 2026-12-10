"""Worked-example engine for A8: baseline vs intervention vs combination, with report.

Given a disease model and a set of :class:`~vitalis.domain.intervention.InterventionContract`
objects, this runs every condition through the existing
:class:`~vitalis.application.experiments.ExperimentDefinition` machinery (control +
one treatment per contract + one combination), computes the primary and off-target
observables per condition, and assembles the A8 report: predicted effects, uncertainty
(replicate spread and a parameter-uncertainty propagation), robustness, a Pareto view, the
combination interaction, and the candidate ranking with its mandatory written explanation.
AGA results carry the D11 setpoint-reading label and the mandatory x0.85-1.15 band.

No "treatment"/"therapy"/"effective" appears in the rendered report except inside explicit
negations (plan §0); a test checks this over the rendered text.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

from vitalis.application.experiments import (
    ExperimentCondition,
    ExperimentDefinition,
    run_experiment,
)
from vitalis.discovery.combinations import classify_combination
from vitalis.discovery.ranking import Candidate, EvidenceQuality, RankingReport, rank_candidates
from vitalis.discovery.robustness import robustness_from_samples
from vitalis.discovery.uncertainty import ParameterDistribution, propagate
from vitalis.domain.intervention import InterventionContract, SetpointReading, combine
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration

ObservableFn = Callable[[SimulationResult], float]

#: desirable direction of each observable ("decrease" for a loss observable, "increase"
#: for a regrowth / functional observable)
Orientation = Mapping[str, str]


@dataclass(frozen=True)
class WorkedExampleSpec:
    name: str
    disease_family: str
    model: ModelDefinition
    solver: SolverConfiguration
    base_seed: int
    replicates: int
    #: baseline condition (may carry interventions, e.g. areata disease onset).
    baseline: ExperimentCondition
    contracts: dict[str, InterventionContract]
    combination: tuple[str, Sequence[str]]  # (label, [contract names])
    observable_fns: dict[str, ObservableFn]
    primary_observable: str
    off_target_observables: tuple[str, ...]
    orientation: Orientation
    evidence_quality: dict[str, EvidenceQuality]
    setpoint_reading: SetpointReading = SetpointReading.NOT_APPLICABLE
    #: AGA band multipliers applied to the setpoint parameter (D11); empty for non-AGA.
    setpoint_band: tuple[float, ...] = ()
    setpoint_handle: str | None = None
    #: one parameter to propagate uncertainty over: (handle, distribution)
    uncertainty: tuple[str, ParameterDistribution] | None = None
    representation: Representation = Representation.UNIT_POPULATION
    registry: MechanismRegistry = field(default_factory=default_registry)


@dataclass(frozen=True)
class ConditionResult:
    name: str
    observables: dict[str, float]  # mean over replicates
    observable_se: dict[str, float]  # standard error over replicates
    primary_samples: tuple[float, ...]  # per-replicate primary observable


@dataclass(frozen=True)
class WorkedExampleReport:
    spec_name: str
    disease_family: str
    setpoint_reading: SetpointReading
    conditions: list[ConditionResult]
    ranking: RankingReport
    combination_label: str
    combination_text: str
    band_text: str
    uncertainty_text: str
    limitations: list[str]

    def text(self) -> str:
        return render_report(self)


def _orient(value: float, baseline: float, direction: str) -> float:
    """Signed effect oriented so larger is more desirable."""
    delta = value - baseline
    return -delta if direction == "decrease" else delta


def _run_conditions(spec: WorkedExampleSpec) -> dict[str, list[SimulationResult]]:
    treatments = []
    for cname, contract in spec.contracts.items():
        treatments.append(
            ExperimentCondition(
                name=cname,
                parameter_overrides=dict(contract.parameter_overrides),
                initial_overrides=dict(contract.initial_overrides),
                interventions=(*spec.baseline.interventions, *contract.interventions),
            )
        )
    combo_label, combo_names = spec.combination
    ivs, params, initial = combine(combo_label, *(spec.contracts[n] for n in combo_names))
    treatments.append(
        ExperimentCondition(
            name=combo_label,
            parameter_overrides=params,
            initial_overrides=initial,
            interventions=(*spec.baseline.interventions, *ivs),
        )
    )
    definition = ExperimentDefinition.for_model(
        spec.model,
        name=spec.name,
        representation=spec.representation,
        solver=spec.solver,
        control=spec.baseline,
        treatments=tuple(treatments),
        replicates=spec.replicates,
        base_seed=spec.base_seed,
    )
    outcomes = run_experiment(definition, spec.model, spec.registry)
    by_condition: dict[str, list[SimulationResult]] = {}
    for outcome in outcomes:
        by_condition.setdefault(outcome.record.condition, []).append(outcome.result)
    return by_condition


def _condition_results(spec: WorkedExampleSpec) -> list[ConditionResult]:
    by_condition = _run_conditions(spec)
    names = ("control", *spec.contracts.keys(), spec.combination[0])
    out: list[ConditionResult] = []
    for name in names:
        results = by_condition[name]
        obs_means: dict[str, float] = {}
        obs_se: dict[str, float] = {}
        primary_samples: tuple[float, ...] = ()
        for obs, fn in spec.observable_fns.items():
            vals = np.array([fn(r) for r in results], dtype=float)
            obs_means[obs] = float(vals.mean())
            obs_se[obs] = float(vals.std(ddof=1) / np.sqrt(vals.size)) if vals.size > 1 else 0.0
            if obs == spec.primary_observable:
                primary_samples = tuple(float(v) for v in vals)
        out.append(
            ConditionResult(
                name=name,
                observables=obs_means,
                observable_se=obs_se,
                primary_samples=primary_samples,
            )
        )
    return out


def _predict_primary(
    spec: WorkedExampleSpec, condition: ExperimentCondition
) -> Callable[[Mapping[str, float]], dict[str, float]]:
    """A ``predict`` closure over parameter handles -> {primary: value}, at a single seed,
    for the uncertainty / robustness analyses. Reuses the condition's interventions."""
    fn = spec.observable_fns[spec.primary_observable]
    base = spec.model

    def predict(point: Mapping[str, float]) -> dict[str, float]:
        overrides = dict(condition.parameter_overrides)
        for handle, value in point.items():
            # handles here are rule parameters "<binding>.<param>"; look up the unit.
            current = overrides.get(handle)
            unit = current.unit if current is not None else "1"
            overrides[handle] = Quantity(value=float(value), unit=unit)
        compiled = compile_for(
            base,
            spec.registry,
            spec.representation,
            parameter_overrides=overrides or None,
            initial_overrides=dict(condition.initial_overrides) or None,
        )
        result = create_simulation(
            compiled, spec.solver, seed=spec.base_seed, interventions=condition.interventions
        ).run()
        if result.status is not SimulationStatus.COMPLETED:
            raise RuntimeError(f"worked-example predict failed: {result.validation}")
        return {spec.primary_observable: fn(result)}

    return predict


def run_worked_example(spec: WorkedExampleSpec) -> WorkedExampleReport:
    conditions = _condition_results(spec)
    by_name = {c.name: c for c in conditions}
    control = by_name["control"]
    base_primary = control.observables[spec.primary_observable]
    primary_dir = spec.orientation.get(spec.primary_observable, "increase")

    # Build ranking candidates (singles + combination), effects oriented so larger = better.
    candidates: list[Candidate] = []
    for name in (*spec.contracts.keys(), spec.combination[0]):
        c = by_name[name]
        effects = {
            obs: _orient(
                c.observables[obs], control.observables[obs], spec.orientation.get(obs, "increase")
            )
            for obs in spec.observable_fns
        }
        primary_effect = _orient(c.observables[spec.primary_observable], base_primary, primary_dir)
        fragile = _replicate_fragility(control, c, primary_dir)
        quality = spec.evidence_quality.get(name, EvidenceQuality.ASSUMPTION)
        adverse = {obs: c.observables[obs] for obs in spec.off_target_observables}
        candidates.append(
            Candidate(
                name=name,
                setpoint_reading=spec.setpoint_reading.value,
                effects=effects,
                primary_observable=spec.primary_observable,
                primary_effect=primary_effect,
                uncertainty=c.observable_se[spec.primary_observable],
                fragile=fragile,
                evidence_quality=quality,
                adverse=adverse,
            )
        )
    ranking = rank_candidates(candidates)

    combination_text = _combination_text(spec, by_name, base_primary, primary_dir)
    band_text = _band_text(spec)
    uncertainty_text = _uncertainty_text(spec, conditions)
    limitations = _limitations(spec)
    return WorkedExampleReport(
        spec_name=spec.name,
        disease_family=spec.disease_family,
        setpoint_reading=spec.setpoint_reading,
        conditions=conditions,
        ranking=ranking,
        combination_label=spec.combination[0],
        combination_text=combination_text,
        band_text=band_text,
        uncertainty_text=uncertainty_text,
        limitations=limitations,
    )


def _replicate_fragility(
    control: ConditionResult, candidate: ConditionResult, direction: str
) -> bool:
    """Robustness of the primary effect from the paired per-replicate samples (common
    random numbers across conditions). Fragile when the effect's sign is not stable or its
    spread swamps its mean."""
    base = np.asarray(control.primary_samples, dtype=float)
    cand = np.asarray(candidate.primary_samples, dtype=float)
    if base.size < 2 or base.shape != cand.shape:
        return False
    sign = -1.0 if direction == "decrease" else 1.0
    effect = sign * (cand - base)
    res = robustness_from_samples(candidate.name, np.zeros_like(effect), effect)
    return res.fragile


def _as_condition(spec: WorkedExampleSpec, name: str) -> ExperimentCondition:
    if name == spec.combination[0]:
        ivs, params, initial = combine(name, *(spec.contracts[n] for n in spec.combination[1]))
        return ExperimentCondition(
            name=name,
            parameter_overrides=params,
            initial_overrides=initial,
            interventions=(*spec.baseline.interventions, *ivs),
        )
    contract = spec.contracts[name]
    return ExperimentCondition(
        name=name,
        parameter_overrides=dict(contract.parameter_overrides),
        initial_overrides=dict(contract.initial_overrides),
        interventions=(*spec.baseline.interventions, *contract.interventions),
    )


def _combination_text(
    spec: WorkedExampleSpec,
    by_name: dict[str, ConditionResult],
    base_primary: float,
    primary_dir: str,
) -> str:
    label, names = spec.combination
    singles = {n: by_name[n].observables[spec.primary_observable] for n in names}
    combo = by_name[label].observables[spec.primary_observable]
    effect = classify_combination(
        spec.primary_observable, base_primary, singles, combo, direction=primary_dir
    )
    return (
        f"{label}: observed combined change {effect.observed:+g}, additive expectation "
        f"{effect.expected_additive:+g} -> {effect.interaction.value} "
        f"(excess {effect.excess:+g}). This is a model statement about how the "
        "perturbations combine, not a clinical claim."
    )


def _band_text(spec: WorkedExampleSpec) -> str:
    if spec.setpoint_reading is not SetpointReading.ABSOLUTE or not spec.setpoint_band:
        return ""
    if spec.uncertainty is None and spec.setpoint_handle is None:
        return ""
    handle = spec.setpoint_handle
    if handle is None:
        return ""
    cond = spec.baseline
    predict = _predict_primary(spec, cond)
    base = predict({})[spec.primary_observable]
    nominal_q = None
    compiled_params = {b.ref: b.parameters for b in spec.model.bindings.values()}
    for ref, params in compiled_params.items():
        pname = handle.split(".", 1)[1] if "." in handle else handle
        if handle.startswith(ref) and pname in params:
            nominal_q = params[pname]
            break
    rows = []
    for mult in spec.setpoint_band:
        if nominal_q is None:
            break
        val = nominal_q.value * mult
        y = predict({handle: val})[spec.primary_observable]
        rows.append(f"x{mult:g}->{y:.3f}")
    band = "; ".join(rows) if rows else "n/a"
    return (
        f"Setpoint band (D11 mandatory, setpoint value not yet empirically anchored): "
        f"baseline {spec.primary_observable}={base:.3f}; across {handle} band: {band}"
    )


def _uncertainty_text(spec: WorkedExampleSpec, conditions: list[ConditionResult]) -> str:
    # Replicate-based (common-random-number) uncertainty is always available and is the
    # core uncertainty of each predicted value.
    lines = [
        f"replicate spread (n={spec.replicates}, common random numbers): "
        + "; ".join(
            f"{c.name} {spec.primary_observable}="
            f"{c.observables[spec.primary_observable]:.3f}"
            f"±{c.observable_se[spec.primary_observable]:.3f}"
            for c in conditions
        )
    ]
    if spec.uncertainty is not None:
        handle, dist = spec.uncertainty
        predict = _predict_primary(spec, _as_condition(spec, next(iter(spec.contracts))))
        report = propagate(
            predict, {handle: dist}, [spec.primary_observable], samples=16, seed=spec.base_seed + 3
        )
        u = report.get(spec.primary_observable)
        lines.append(
            f"parameter-uncertainty propagation over {handle} (first candidate): "
            f"{spec.primary_observable} {u.range_text()} across {report.samples} draws"
        )
    return " | ".join(lines)


def _limitations(spec: WorkedExampleSpec) -> list[str]:
    out = [
        "Research model: every rate and functional form is an assumption; nothing here is "
        "a clinical finding and no result is a treatment recommendation (explicit negation).",
    ]
    if spec.disease_family == "alopecia areata":
        out.append(
            "No-memory limitation: the areata model carries no per-follicle chronicity, so "
            "intervention timing does not change the outcome (see aa-chronicity-design.md); "
            "a separate milestone adds chronicity."
        )
    if spec.setpoint_reading is SetpointReading.ABSOLUTE:
        out.append(
            "D11 absolute reading: the setpoint is fixed at build; a shrunk follicle does not "
            "regrow, so these perturbations are preventive in the model. Band reporting is "
            "mandatory until the setpoint value is anchored."
        )
    return out


def render_report(report: WorkedExampleReport) -> str:
    lines = [
        f"VITALIS intervention worked example — {report.disease_family} (milestone A8)",
        "=" * 72,
        "model perturbations, not clinical acts; no result is a treatment recommendation",
        "",
        f"setpoint reading: {report.setpoint_reading.value}",
        "",
        "1. CONDITIONS (observable means over replicates)",
    ]
    obs_names = list(report.conditions[0].observables)
    header = "   " + f"{'condition':<16}" + "".join(f"{o[:22]:>24}" for o in obs_names)
    lines.append(header)
    for c in report.conditions:
        row = f"   {c.name:<16}" + "".join(f"{c.observables[o]:>24.4f}" for o in obs_names)
        lines.append(row)
    lines += ["", "2. CANDIDATE RANKING (criteria reported individually; no single composite)"]
    for r in report.ranking.rows:
        note = f"  [{r.note}]" if r.note else ""
        lines.append(
            f"   #{r.rank} {r.name}: effect {r.primary_effect:+.4f} "
            f"(SE {r.uncertainty:.4f}, evidence {r.evidence_quality.name.lower()}){note}"
        )
        if r.adverse:
            adv = ", ".join(f"{k}={v:.4f}" for k, v in r.adverse.items())
            lines.append(f"       off-target: {adv}")
    if report.ranking.order_rationale:
        lines.append(f"   order rationale: {report.ranking.order_rationale}")
    if report.ranking.explanations:
        lines.append("   ranking explanations (mandatory):")
        for e in report.ranking.explanations:
            lines.append(f"     - {e}")
    for note in report.ranking.notes:
        lines.append(f"   note: {note}")
    lines += ["", "3. COMBINATION", f"   {report.combination_text}"]
    band = report.band_text or (
        "not applicable: this model has no fixed miniaturization setpoint "
        "(D11 band applies only to the absolute AGA reading)."
    )
    lines += ["", "4. SETPOINT BAND", f"   {band}"]
    lines += ["", "5. UNCERTAINTY", f"   {report.uncertainty_text}"]
    lines += ["", "6. LIMITATIONS"]
    for lim in report.limitations:
        lines.append(f"   - {lim}")
    return "\n".join(lines)


__all__ = [
    "ConditionResult",
    "ObservableFn",
    "WorkedExampleReport",
    "WorkedExampleSpec",
    "render_report",
    "run_worked_example",
]
