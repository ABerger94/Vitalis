"""A8 discovery-extension tests over cheap analytic surrogates.

Every discovery algorithm is a pure function of a ``predict`` callable (or of plain
samples), so each is checked here against a surrogate whose answer is known in closed
form — no simulation required. The same functions are exercised on the real model by the
scientific worked-example tests.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from vitalis.discovery.active_selection import ExperimentCandidate, select_experiment
from vitalis.discovery.combinations import Interaction, classify_combination
from vitalis.discovery.comparison import compare_models
from vitalis.discovery.global_sensitivity import sobol_indices
from vitalis.discovery.multi_objective import Direction, pareto_front
from vitalis.discovery.ranking import Candidate, EvidenceQuality, rank_candidates
from vitalis.discovery.robustness import robustness_from_samples
from vitalis.discovery.uncertainty import ParameterDistribution, propagate


def test_sobol_isolates_the_influential_parameter() -> None:
    # y depends only on x1; x2 is inert. S1(x1) ~ 1, S1(x2) ~ 0.
    def predict(point: Mapping[str, float]) -> dict[str, float]:
        return {"y": 3.0 * point["x1"]}

    report = sobol_indices(
        predict,
        {"x1": (0.0, 1.0), "x2": (0.0, 1.0)},
        ["y"],
        n_base=512,
        seed=1,
        bootstrap=50,
    )
    idx = {s.parameter: s for s in report.ranked("y")}
    # Total index is the reliable estimator at modest N: x1 carries ~all the variance.
    assert idx["x1"].total > 0.9
    assert idx["x2"].total < 0.1
    # x1's first-order effect clearly dominates x2's.
    assert idx["x1"].first_order > idx["x2"].first_order + 0.5


def test_propagate_summarizes_a_distribution_not_a_point() -> None:
    # y = x, x ~ Uniform(0, 10): mean ~ 5, p05 < p50 < p95, bounds within [0, 10].
    def predict(point: Mapping[str, float]) -> dict[str, float]:
        return {"y": point["x"]}

    report = propagate(
        predict,
        {"x": ParameterDistribution.from_range(0.0, 10.0)},
        ["y"],
        samples=2000,
        seed=2,
    )
    u = report.get("y")
    assert 4.0 < u.mean < 6.0
    assert u.p05 < u.p50 < u.p95
    assert u.minimum >= 0.0 and u.maximum <= 10.0
    assert "90%" in u.range_text()


def test_pareto_marks_a_dominated_candidate() -> None:
    # maximize effect, minimize cost. 'mid' is dominated by 'good' (better on both).
    report = pareto_front(
        {
            "good": {"effect": 1.0, "cost": 1.0},
            "mid": {"effect": 0.5, "cost": 2.0},
            "cheap_weak": {"effect": 0.2, "cost": 0.5},
        },
        {"effect": Direction.MAXIMIZE, "cost": Direction.MINIMIZE},
    )
    front = {c.name for c in report.front}
    assert "mid" not in front  # dominated by 'good'
    assert "good" in front and "cheap_weak" in front  # trade-off endpoints survive


def test_compare_models_reports_spread() -> None:
    report = compare_models({"A": {"obs": 1.0}, "B": {"obs": 1.5}, "C": {"obs": 3.0}}, ["obs"])
    assert report.difference("obs", "C", "A") == 2.0
    row = next(r for r in report.observables if r.observable == "obs")
    assert row.spread == 2.0


def test_robustness_flags_sign_unstable_effects() -> None:
    base = np.zeros(8)
    stable = np.array([0.9, 1.0, 1.1, 1.0, 0.95, 1.05, 1.0, 1.0])
    assert not robustness_from_samples("y", base, stable).fragile
    flipping = np.array([1.0, -1.0, 0.8, -0.9, 1.1, -1.2, 0.5, -0.4])
    assert robustness_from_samples("y", base, flipping).fragile


def test_classify_combination_additive_synergy_antagonism() -> None:
    # direction increase: beneficial is up. singles each +1 from baseline 0 -> expected +2.
    singles = {"a": 1.0, "b": 1.0}
    assert (
        classify_combination("y", 0.0, singles, 2.0, direction="increase").interaction
        is Interaction.ADDITIVE
    )
    assert (
        classify_combination("y", 0.0, singles, 3.0, direction="increase").interaction
        is Interaction.SYNERGY
    )
    assert (
        classify_combination("y", 0.0, singles, 1.0, direction="increase").interaction
        is Interaction.SUB_ADDITIVE
    )
    # combination moves the wrong way entirely -> antagonism.
    assert (
        classify_combination("y", 0.0, singles, -1.0, direction="increase").interaction
        is Interaction.ANTAGONISM
    )


def test_select_experiment_picks_cheapest_discriminating() -> None:
    cands = [
        ExperimentCandidate(name="expensive", predicted_gap=1.0, gap_se=0.1, cost=10.0),
        ExperimentCandidate(name="cheap_ok", predicted_gap=1.0, gap_se=0.2, cost=2.0),
        ExperimentCandidate(name="cheap_blurry", predicted_gap=0.1, gap_se=0.2, cost=1.0),
    ]
    result = select_experiment(cands, k=2.0)
    assert result.chosen == "cheap_ok"


def test_select_experiment_none_discriminates() -> None:
    cands = [
        ExperimentCandidate(name="blurry", predicted_gap=0.1, gap_se=0.2, cost=1.0),
        ExperimentCandidate(name="also_blurry", predicted_gap=0.2, gap_se=0.3, cost=2.0),
    ]
    result = select_experiment(cands, k=2.0)
    assert result.chosen is None
    assert "no candidate discriminates" in result.rationale


def _cand(
    name: str, effect: float, se: float, ev: EvidenceQuality, fragile: bool = False
) -> Candidate:
    return Candidate(
        name=name,
        effects={"y": effect},
        primary_observable="y",
        primary_effect=effect,
        uncertainty=se,
        fragile=fragile,
        evidence_quality=ev,
    )


def test_ranking_demotes_poorly_supported_larger_effect_with_explanation() -> None:
    # 'big' has a larger effect but weaker evidence than 'solid'; it must not outrank it
    # silently. Effects are close relative to their SEs.
    big = _cand("big", 1.05, 0.3, EvidenceQuality.ASSUMPTION)
    solid = _cand("solid", 1.0, 0.05, EvidenceQuality.STRONG)
    report = rank_candidates([big, solid])
    assert report.ordered_names()[0] == "solid"
    assert report.explanations, "a demotion must carry a written explanation"
    assert "plan" in report.explanations[0].lower()
    assert report.order_rationale  # always present


def test_ranking_keeps_a_clearly_separated_larger_effect() -> None:
    # A much larger, tightly-estimated effect at EQUAL evidence and non-fragile keeps rank:
    # the rule demotes only poorly supported or statistically indistinct larger effects.
    big = _cand("big", 2.0, 0.05, EvidenceQuality.MODERATE)
    small = _cand("small", 0.5, 0.05, EvidenceQuality.MODERATE)
    report = rank_candidates([big, small])
    assert report.ordered_names()[0] == "big"
    assert report.explanations == []
    assert "follows predicted effect" in report.order_rationale


def test_ranking_demotes_fragile_effect() -> None:
    fragile_big = _cand("fragile_big", 1.5, 0.05, EvidenceQuality.MODERATE, fragile=True)
    robust_small = _cand("robust_small", 1.0, 0.05, EvidenceQuality.MODERATE)
    report = rank_candidates([fragile_big, robust_small])
    assert report.ordered_names()[0] == "robust_small"
    assert report.explanations
