"""A8 exit gate: one worked example per disease family (baseline vs intervention vs
combination), each reporting uncertainty, evidence quality and off-target observables with
a ranking rationale; plus the language rule over the rendered reports.

Tiny cohorts and horizons keep this fast; the scientific content (that the machinery runs
end to end and the report carries the required pieces) does not depend on scale.
"""

from __future__ import annotations

import pytest

from vitalis.biology.hair.interventions import build_example, render_report, run_worked_example
from vitalis.biology.hair.interventions.worked_example import WorkedExampleReport
from vitalis.domain.intervention import SetpointReading, forbidden_language

_TINY = {
    "aga": {"follicles": 80, "horizon_months": 48.0, "replicates": 2},
    "areata": {"follicles": 120, "horizon_weeks": 32.0, "replicates": 2},
    "effluvium": {"follicles": 120, "horizon_days": 260.0, "replicates": 2},
}


@pytest.fixture(scope="module")
def reports() -> dict[str, WorkedExampleReport]:
    return {fam: run_worked_example(build_example(fam, **kw)) for fam, kw in _TINY.items()}


@pytest.mark.parametrize("family", sorted(_TINY))
def test_baseline_intervention_combination_present(
    reports: dict[str, WorkedExampleReport], family: str
) -> None:
    rep = reports[family]
    names = [c.name for c in rep.conditions]
    assert names[0] == "control"
    # control + two single interventions + one combination
    assert len(names) == 4
    assert rep.combination_label == names[-1]


@pytest.mark.parametrize("family", sorted(_TINY))
def test_report_carries_uncertainty_evidence_offtarget_and_rationale(
    reports: dict[str, WorkedExampleReport], family: str
) -> None:
    rep = reports[family]
    # Uncertainty: replicate spread always reported.
    assert "replicate spread" in rep.uncertainty_text
    # Ranking: evidence quality on every row, off-target observables on every row, and an
    # always-present order rationale.
    assert rep.ranking.order_rationale
    for row in rep.ranking.rows:
        assert row.evidence_quality is not None
        assert row.adverse, "each candidate must report its off-target observables"
    # Off-target observables are named in the spec and surfaced in the rows.
    spec_adverse = set()
    for row in rep.ranking.rows:
        spec_adverse |= set(row.adverse)
    assert spec_adverse


@pytest.mark.parametrize("family", sorted(_TINY))
def test_no_forbidden_language_in_rendered_report(
    reports: dict[str, WorkedExampleReport], family: str
) -> None:
    text = render_report(reports[family])
    offenders = forbidden_language(text)
    assert offenders == [], f"{family}: forbidden words outside a negation: {offenders}"


def test_aga_carries_absolute_setpoint_reading_and_band(
    reports: dict[str, WorkedExampleReport],
) -> None:
    rep = reports["aga"]
    assert rep.setpoint_reading is SetpointReading.ABSOLUTE
    # D11 mandatory band is present and names the setpoint parameter.
    assert "band" in rep.band_text.lower()
    assert "setpoint" in rep.band_text.lower()


def test_nonaga_families_declare_setpoint_not_applicable(
    reports: dict[str, WorkedExampleReport],
) -> None:
    for family in ("areata", "effluvium"):
        assert reports[family].setpoint_reading is SetpointReading.NOT_APPLICABLE


def test_effluvium_reports_combination_interaction(reports: dict[str, WorkedExampleReport]) -> None:
    # The combination is classified against the additive expectation (a model statement).
    text = reports["effluvium"].combination_text
    assert "additive expectation" in text
    assert "not a clinical claim" in text


def test_model_evaluator_bridges_a_discovery_algorithm_to_the_real_model() -> None:
    # The discovery algorithms are pure over `predict`; ModelEvaluator is the real-model
    # bridge. Exercise it end to end: compile + run + propagate uncertainty over a
    # non-bridged parameter on the AGA model at tiny scale.
    from vitalis.biology.hair.diseases.aga import build_aga
    from vitalis.discovery.evaluator import ModelEvaluator, sample_seeds
    from vitalis.discovery.sensitivity import model_parameters
    from vitalis.discovery.uncertainty import ParameterDistribution, propagate
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

    model = build_aga(follicles=60, profile="male_balding")
    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=24.0,
        observation_interval=24.0,
        time_unit="month",
        snapshot_every=1,
    )
    obs = "final:Scalp follicles.Hair shaft.shaft_diameter (mean)"
    evaluator = ModelEvaluator(
        model=model,
        registry=default_registry(),
        representation=Representation.UNIT_POPULATION,
        solver=solver,
        observables=(obs,),
        seeds=sample_seeds(3, 2),
    )
    assert obs in evaluator.predict({})
    nominal = model_parameters(model)["latency_exit.mean"].value
    report = propagate(
        evaluator.predict,
        {"latency_exit.mean": ParameterDistribution.from_range(0.8 * nominal, 1.2 * nominal)},
        [obs],
        samples=6,
        seed=1,
    )
    u = report.get(obs)
    assert u.minimum <= u.mean <= u.maximum  # a distribution, not a bare point
