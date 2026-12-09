"""Operator-split agent engine (SolverConfiguration.coupling_step).

References, as for the coupled engine: closed forms, exact distributions and conservation
laws; plus the coupled engine itself as the reference for the coupling error, which must
fall as the second power of the coupling step.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from tests.scientific.test_population_benchmarks import growth_model, run, uptake_model
from vitalis.biology.cellular.examples import DEATH, cellular, population_scaffold
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.agents.batch import integrate_batch
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific

TIGHT = {"rtol": 1e-10, "atol": 1e-14}


# -- the batched integrator --------------------------------------------------------------
def test_batch_integrator_matches_closed_forms_per_cell() -> None:
    """Each cell keeps its own clock: exponential growth to a threshold (event) or to the
    end of its own duration."""
    mu = np.array([0.5, 1.0, 2.0, 0.1, 3.0])
    thr = np.array([100.0, 100.0, 1e12, 100.0, 1e12])
    D = np.array([3.0, 3.0, 3.0, 3.0, 0.7])
    res = integrate_batch(
        lambda Y, r: mu[r, None] * Y,
        lambda Y, r: (thr[r] - Y[:, 0]) / thr[r],
        np.full((5, 1), 60.0),
        D,
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_array_equal(res.event, [True, True, False, False, False])
    np.testing.assert_allclose(res.tau[:2], np.log(100 / 60) / mu[:2], rtol=1e-9)
    np.testing.assert_allclose(res.y[:2, 0], 100.0, rtol=1e-12)
    np.testing.assert_array_equal(res.tau[2:], D[2:])
    np.testing.assert_allclose(res.y[2:, 0], 60 * np.exp(mu[2:] * D[2:]), rtol=1e-8)


def test_batch_integrator_handles_empty_and_zero_duration() -> None:
    def f(Y: np.ndarray, r: np.ndarray) -> np.ndarray:
        return Y

    def m(Y: np.ndarray, r: np.ndarray) -> np.ndarray:
        return np.ones(len(r))

    empty = integrate_batch(f, m, np.zeros((0, 2)), np.zeros(0), rtol=1e-8, atol=1e-12)
    assert empty.y.shape == (0, 2)
    zero = integrate_batch(f, m, np.ones((2, 1)), np.zeros(2), rtol=1e-8, atol=1e-12)
    np.testing.assert_array_equal(zero.y, 1.0)
    assert not zero.event.any()


# -- exactness where splitting has nothing to approximate ----------------------------------
def test_without_a_medium_splitting_is_exact_at_any_coupling_step() -> None:
    """Cells that do not interact are integrated exactly, however long the step."""
    mu = math.log(2)
    res = run(
        growth_model(8, 50.0, mu, threshold=100.0), t_end=3.5, interval=0.5, coupling_step=5.0
    )
    np.testing.assert_allclose(
        res.series("Cells.biomass"), 8 * 50 * np.exp(mu * res.times), rtol=1e-6
    )
    lineage = res.agents.lineage  # type: ignore[union-attr]
    ends = lineage["end_time"][lineage["fate"] == "divided"]
    np.testing.assert_allclose(ends, np.round(ends), atol=1e-6)
    assert res.final("Cells.count") == 8 * 2**3


def test_constant_hazard_survival_is_exact_in_split_mode() -> None:
    n0, h, t = 2000, 0.1, 10.0
    res = run(growth_model(n0, 50.0, 0.0, hazard=h), t_end=t, interval=1.0, seed=7,
              coupling_step=1.0)  # fmt: skip
    p = math.exp(-h * t)
    assert abs(res.final("Cells.count") - n0 * p) < 4 * math.sqrt(n0 * p * (1 - p))
    lineage = res.agents.lineage  # type: ignore[union-attr]
    died = lineage["end_time"][lineage["fate"] == "died"]
    truncated_mean = 1 / h - t * p / (1 - p)
    assert abs(died.mean() - truncated_mean) < 4 * (1 / h) / math.sqrt(died.size)


def test_competing_death_causes_in_split_mode() -> None:
    model, pop, cell, _ = population_scaffold("two deaths", environment=None)
    volume = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(cellular("a", DEATH, {"cell": volume}, hazard=Q(0.3, "1/h")))
    model.add_binding(cellular("b", DEATH, {"cell": volume}, hazard=Q(0.1, "1/h")))
    model.set_initial(pop.id, Q(2000, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    res = run(model, t_end=20, interval=2.0, seed=3, coupling_step=2.0)
    a, b = res.final("Cells.deaths (a)"), res.final("Cells.deaths (b)")
    n = a + b
    assert abs(a / n - 0.75) < 4 * math.sqrt(0.75 * 0.25 / n)


# -- the medium ----------------------------------------------------------------------------
def _substrate_totals(res: object) -> list[float]:
    env_fl = 0.05e6  # 0.05 nL in fL
    out = []
    for t, glc, biomass in zip(
        res.times,  # type: ignore[attr-defined]
        res.series("Glucose"),  # type: ignore[attr-defined]
        res.series("Cells.biomass"),  # type: ignore[attr-defined]
        strict=True,
    ):
        cells = res.agents.cells_at(float(t))  # type: ignore[attr-defined]
        inside = float(np.sum(cells["Glucose_in"] * cells["Cell.volume"]))
        out.append(glc * env_fl + inside + 2.0 * biomass)
    return out


@pytest.mark.parametrize("coupling_step", [1.0, 0.1])
def test_split_exchange_conserves_substrate_exactly(coupling_step: float) -> None:
    """What cells take up is exactly what the medium loses, whatever the coupling step."""
    res = run(uptake_model(), t_end=12, interval=1.0, coupling_step=coupling_step)
    totals = _substrate_totals(res)
    np.testing.assert_allclose(totals, totals[0], rtol=1e-6)
    assert res.final("Glucose") < 0.5


def _deterministic_uptake(coupling_step: float | None) -> object:
    """Uptake model with exactly equal daughters and no deaths: deterministic, so the
    coupled run is a reference for the coupling error alone."""
    return run(
        uptake_model(),
        t_end=10,
        interval=0.5,
        overrides={"division.partition_cv": Q(0, "1")},
        coupling_step=coupling_step,
        **TIGHT,
    )


def test_coupling_error_is_second_order() -> None:
    ref = _deterministic_uptake(None)
    steps = [0.5, 0.25, 0.125, 0.0625]
    errors = []
    for dt in steps:
        res = _deterministic_uptake(dt)
        glc = np.abs(res.series("Glucose") - ref.series("Glucose")).max()  # type: ignore[attr-defined]
        bio = np.abs(
            res.series("Cells.biomass") / ref.series("Cells.biomass") - 1  # type: ignore[attr-defined]
        ).max()
        errors.append(max(glc / ref.series("Glucose")[0], bio))  # type: ignore[attr-defined]
    ratios = [a / b for a, b in itertools.pairwise(errors)]
    # halving the step divides a second-order error by ~4
    assert all(3.0 < r < 5.5 for r in ratios), (errors, ratios)
    assert errors[-1] < 1e-4, errors


def test_medium_that_would_turn_negative_halves_the_coupling_step() -> None:
    """Tiny medium, fast uptake: one long step would take more glucose than exists."""
    res = run(
        uptake_model(glucose=0.05),
        t_end=6,
        interval=3.0,
        overrides={"uptake.vmax": Q(30, "mM/h")},
        coupling_step=3.0,
    )
    stats = res.metadata["solver_statistics"]
    assert stats["coupling_halvings"] > 0
    assert res.series("Glucose").min() >= -1e-9
    totals = _substrate_totals(res)
    np.testing.assert_allclose(totals, totals[0], rtol=1e-6)


# -- reproducibility -----------------------------------------------------------------------
def test_split_runs_are_bitwise_reproducible() -> None:
    model = uptake_model()
    a = run(model, 10, 0.5, seed=3, coupling_step=0.5)
    b = run(model, 10, 0.5, seed=3, coupling_step=0.5)
    c = run(model, 10, 0.5, seed=4, coupling_step=0.5)
    assert a.data_hash() == b.data_hash()
    assert a.data_hash() != c.data_hash()


def test_split_resume_from_checkpoint_is_bitwise() -> None:
    model = growth_model(10, 50.0, 0.5, threshold=100.0, cv=0.2, hazard=0.05)
    compiled = compile_for(model, default_registry(), Representation.CELL_POPULATION)
    config = SolverConfiguration(
        kind=SolverKind.AGENT_BASED,
        t_end=6,
        observation_interval=0.002,
        time_unit="h",
        coupling_step=0.01,
    )
    full = create_simulation(compiled, config, seed=5).run()
    checkpoints = []
    create_simulation(compiled, config, seed=5).run(
        checkpoint_every=1000, on_checkpoint=checkpoints.append
    )
    assert len(checkpoints) >= 2
    resumed = create_simulation(compiled, config, seed=5).run(resume=checkpoints[1])
    assert resumed.status is SimulationStatus.COMPLETED
    np.testing.assert_array_equal(resumed.values, full.values)
    assert resumed.data_hash() == full.data_hash()


# -- configuration -------------------------------------------------------------------------
def test_coupling_step_is_for_agent_based_runs_only() -> None:
    with pytest.raises(ValueError, match="agent-based"):
        SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1, coupling_step=1)


def test_coupling_step_is_omitted_from_saved_configuration_when_unset() -> None:
    cfg = SolverConfiguration(kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=1)
    assert "coupling_step" not in cfg.model_dump()


def test_split_mode_rejects_other_integrators() -> None:
    compiled = compile_for(growth_model(2, 50.0, 0.1), default_registry(),
                           Representation.CELL_POPULATION)  # fmt: skip
    config = SolverConfiguration(
        kind=SolverKind.AGENT_BASED,
        t_end=1,
        observation_interval=1,
        method="LSODA",
        coupling_step=0.5,
    )
    result = create_simulation(compiled, config, seed=1).run()
    assert result.status is SimulationStatus.FAILED
    assert "per-cell RK45" in str(result.validation)
