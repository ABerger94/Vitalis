"""Reference benchmarks: Gillespie SSA vs analytical moments."""

import numpy as np
import pytest

from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific
N = Representation.COUNT


def _ssa(model, registry, t_end, dt, seed):  # type: ignore[no-untyped-def]
    compiled = compile_model(model, registry, N)
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=t_end, observation_interval=dt)
    result = Simulation(compiled, cfg, seed=seed).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation
    return result


def test_birth_death_stationary_distribution_is_poisson(registry) -> None:  # type: ignore[no-untyped-def]
    k, g = 1.0, 0.1  # mean = variance = 10
    model = build_birth_death_model(k, g)
    finals = np.array([_ssa(model, registry, 100, 100, seed).final("mRNA") for seed in range(400)])
    mean, var = finals.mean(), finals.var(ddof=1)
    se_mean = np.sqrt(10 / len(finals))
    assert abs(mean - 10) < 4 * se_mean
    assert 0.8 < var / mean < 1.25  # Fano factor of a Poisson distribution is 1
    assert np.all(finals == np.round(finals))  # counts stay integral


def test_isomerization_mean_follows_exponential_decay(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    n0, k, t = 200, 0.5, 2.0
    model = reaction_model(
        {"A": Q(n0, "molecules"), "B": Q(0, "molecules")},
        [("iso", [("A", 1)], [("B", 1)], Q(k, "1/s"))],
    )
    finals = np.array([_ssa(model, registry, t, t, s).final("A") for s in range(300)])
    p = np.exp(-k * t)
    se = np.sqrt(n0 * p * (1 - p) / len(finals))  # binomial
    assert abs(finals.mean() - n0 * p) < 4 * se
    assert np.all(finals <= n0)


def test_dimerization_conserves_atoms_exactly(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    model = reaction_model(
        {"A": Q(101, "molecules"), "B": Q(0, "molecules")},
        [("dimer", [("A", 2)], [("B", 1)], Q(0.01, "1/s"))],
    )
    r = _ssa(model, registry, 50, 1, seed=3)
    assert np.all(r.series("A") + 2 * r.series("B") == 101)
    assert r.final("A") >= 1  # an odd molecule can never dimerize


def test_same_seed_same_trajectory_different_seed_different(registry) -> None:  # type: ignore[no-untyped-def]
    model = build_birth_death_model()
    a = _ssa(model, registry, 50, 1, seed=11)
    b = _ssa(model, registry, 50, 1, seed=11)
    c = _ssa(model, registry, 50, 1, seed=12)
    assert a.data_hash() == b.data_hash()
    assert a.data_hash() != c.data_hash()


def test_resume_from_snapshot_equals_uninterrupted_run(registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(build_birth_death_model(), registry, N)
    full_cfg = SolverConfiguration(
        kind=SolverKind.STOCHASTIC_SSA, t_end=100, observation_interval=1
    )
    half_cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=50, observation_interval=1)
    full = Simulation(compiled, full_cfg, seed=5).run()
    first = Simulation(compiled, half_cfg, seed=5)
    first.run()
    assert first.final_state is not None
    resumed = Simulation(compiled, full_cfg, seed=999).run(start_state=first.final_state)
    assert resumed.times[0] == 50
    assert np.array_equal(resumed.series("mRNA"), full.series("mRNA")[50:])


def test_replicate_sensitivity_of_birth_death_mean(registry) -> None:  # type: ignore[no-untyped-def]
    """Stationary mean k/g: d ln<n> / d ln k = 1 and d ln<n> / d ln g = -1 exactly.
    The replicate estimate must agree within a few standard errors."""
    from vitalis.discovery.sensitivity import local_sensitivity

    model = build_birth_death_model(2.0, 0.1)  # mean 20
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=200, observation_interval=1)
    report = local_sensitivity(
        model,
        registry,
        N,
        cfg,
        ["mean:mRNA"],
        parameters=["transcription.k", "degradation.k"],
        relative_step=0.1,
        seeds=range(40),
    )
    assert report.seeds == list(range(40))
    by = {e.parameter: e for e in report.entries}
    for name, expected in (("transcription.k", 1.0), ("degradation.k", -1.0)):
        e = by[name]
        assert e.normalized_se is not None and 0 < e.normalized_se < 0.2
        # central differences of k/g over +-10% are exact for k; for 1/g the bias is ~h^2
        assert abs(e.normalized - expected) < 4 * e.normalized_se + 0.02
