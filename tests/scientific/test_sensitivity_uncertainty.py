"""Calibration of the stochastic sensitivity standard error.

The normalized sensitivity is a ratio of replicate means, p * mean(d) / mean(y). Its
reported standard error must match the actual spread of the estimate across repeated,
independent batches of replicates, including when the baseline itself is noisy.
"""

from __future__ import annotations

import math
from itertools import pairwise

import numpy as np
import pytest

from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.discovery.sensitivity import local_sensitivity, ratio_sensitivity
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific


def _naive_se(d: np.ndarray, y: np.ndarray, value: float) -> float:
    """The earlier estimator: derivative noise only, baseline treated as exact."""
    return float(d.std(ddof=1) / math.sqrt(d.size) * abs(value / y.mean()))


def _batches(case: str, n_batches: int, r: int, rng: np.random.Generator):  # type: ignore[no-untyped-def]
    for _ in range(n_batches):
        y = rng.normal(10.0, 3.0, r)  # baseline CV 30%
        # "independent": derivative unrelated to baseline noise; "correlated": it tracks it
        d = rng.normal(10.0, 1.0, r) if case == "independent" else y + rng.normal(0.0, 0.3, r)
        yield d, y


@pytest.mark.parametrize(
    ("case", "naive_direction"),
    [("independent", "under"), ("correlated", "over")],
)
@pytest.mark.parametrize("replicates", [10, 20, 40])
def test_delta_method_se_matches_spread_across_batches(
    case: str, naive_direction: str, replicates: int
) -> None:
    rng = np.random.default_rng(2024)
    estimates, reported, naive = [], [], []
    for d, y in _batches(case, 4000, replicates, rng):
        s, se = ratio_sensitivity(d, y, 1.0)
        assert se is not None
        estimates.append(s)
        reported.append(se)
        naive.append(_naive_se(d, y, 1.0))
    empirical = float(np.std(estimates, ddof=1))
    assert float(np.mean(reported)) == pytest.approx(empirical, rel=0.1)
    ratio = float(np.mean(naive)) / empirical
    if naive_direction == "under":
        assert ratio < 0.5  # ignoring a noisy baseline badly understates the uncertainty
    else:
        assert ratio > 2.0  # ignoring the covariance badly overstates it


def test_ratio_sensitivity_edge_cases() -> None:
    s, se = ratio_sensitivity(np.array([2.0]), np.array([4.0]), 3.0)
    assert s == pytest.approx(1.5) and se is None
    s, se = ratio_sensitivity(np.array([1.0, 2.0]), np.array([0.0, 0.0]), 1.0)
    assert math.isnan(s) and se is None
    s, se = ratio_sensitivity(np.array([2.0, 2.0, 2.0]), np.array([4.0, 4.0, 4.0]), 1.0)
    assert s == pytest.approx(0.5) and se == pytest.approx(0.0)
    with pytest.raises(ValueError):
        ratio_sensitivity(np.array([1.0, 2.0]), np.array([1.0]), 1.0)


def test_stochastic_model_se_matches_spread_across_independent_batches(registry) -> None:  # type: ignore[no-untyped-def]
    """Birth-death process, observable = final molecule count (Poisson, CV ~ 22%, so the
    baseline is substantially noisy). Repeated independent seed batches: the reported SE
    must agree with the observed batch-to-batch spread of the estimate, and the estimate
    with the exact value d ln<n> / d ln k = 1."""
    model = build_birth_death_model(2.0, 0.1)  # stationary mean 20
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=60, observation_interval=1)
    n_batches, r = 30, 8
    estimates, reported = [], []
    for b in range(n_batches):
        report = local_sensitivity(
            model,
            registry,
            Representation.COUNT,
            cfg,
            ["final:mRNA"],
            parameters=["transcription.k"],
            relative_step=0.1,
            seeds=range(1000 + b * r, 1000 + (b + 1) * r),
        )
        (entry,) = report.entries
        assert entry.normalized_se is not None
        estimates.append(entry.normalized)
        reported.append(entry.normalized_se)
    empirical = float(np.std(estimates, ddof=1))
    # sd from 30 batches has ~13% relative error; SE from 8 replicates is itself noisy
    assert 0.6 < float(np.mean(reported)) / empirical < 1.6
    pooled_se = empirical / math.sqrt(n_batches)
    assert abs(float(np.mean(estimates)) - 1.0) < 4 * pooled_se + 0.02


def test_deterministic_sensitivity_finite_difference_bias_converges_quadratically(
    reaction_model, registry
) -> None:  # type: ignore[no-untyped-def]
    """For A(t)=A0 exp(-k t), central relative-step bias is O(h^2).

    The exact normalized sensitivity is -k*T. Its finite-step central-difference
    counterpart is -sinh(k*T*h)/h, so this test isolates truncation bias from
    stochastic sampling error and ODE solver error.
    """
    k, t_end = 0.3, 10.0
    model = reaction_model(
        {"A": Q(50.0, "uM")},
        [("decay", [("A", 1)], [], Q(k, "1/s"))],
    )
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=t_end, observation_interval=0.5)
    steps = (0.2, 0.1, 0.05, 0.025)
    errors = []
    for step in steps:
        report = local_sensitivity(
            model,
            registry,
            Representation.CONCENTRATION,
            cfg,
            ["final:A"],
            parameters=["decay.k"],
            relative_step=step,
        )
        (entry,) = report.entries
        expected_finite_step = -math.sinh(k * t_end * step) / step
        assert entry.normalized == pytest.approx(expected_finite_step, rel=2e-5, abs=2e-6)
        assert entry.normalized_se is None
        errors.append(abs(entry.normalized - (-k * t_end)))

    assert all(larger > smaller for larger, smaller in pairwise(errors))
    assert errors[0] / errors[1] == pytest.approx(4.0, rel=0.03)
    assert errors[1] / errors[2] == pytest.approx(4.0, rel=0.03)
    assert errors[2] / errors[3] == pytest.approx(4.0, rel=0.04)


def test_stochastic_sensitivity_step_sizes_report_sampling_uncertainty(registry) -> None:  # type: ignore[no-untyped-def]
    """For birth-death transcription, the exact normalized sensitivity is one.

    Common seeds couple baseline/up/down evaluations within each replicate. Across
    step sizes the estimate is checked against its own delta-method SE; no monotonic
    precision claim is made because discrete event paths can desynchronize as rates move.
    """
    model = build_birth_death_model(2.0, 0.1)
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=60, observation_interval=1)
    seeds = tuple(range(5000, 5064))
    for step in (0.2, 0.1, 0.05):
        report = local_sensitivity(
            model,
            registry,
            Representation.COUNT,
            cfg,
            ["final:mRNA"],
            parameters=["transcription.k"],
            relative_step=step,
            seeds=seeds,
        )
        (entry,) = report.entries
        assert entry.normalized_se is not None
        assert math.isfinite(entry.normalized)
        assert math.isfinite(entry.normalized_se)
        # The expected sensitivity is one; uncertainty, not an arbitrary fixed tolerance,
        # determines how far an individual stochastic estimate may deviate.
        assert abs(entry.normalized - 1.0) < 4.0 * entry.normalized_se + 0.05
