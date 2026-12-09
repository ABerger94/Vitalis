"""Scientific checks of the anagen-effluvium / injury model (milestone A6).

Exit gate (full-buildout-plan section 8): the module reproduces disease-associated
behavior - a transient cytotoxic insult causes abrupt shedding of growing hair followed
by full recovery (reversible anagen effluvium, R32), while sustained mechanical traction
causes partly permanent loss (R33). The lost state is absorbing. Tolerances follow D5.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from vitalis.biology.hair.diseases.injury import (
    LOST,
    build_injury,
    simulate_effluvium,
    toxic_insult,
    traction,
)
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.factory import compile_for, create_simulation

from .test_compartments import _cfg, column, run

pytestmark = pytest.mark.scientific


# -- exit gate: reversible anagen effluvium vs permanent traction loss --------------------------
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_transient_insult_sheds_then_recovers_fully(seed: int) -> None:
    summary, course = simulate_effluvium(
        interventions=(toxic_insult(60, 21),), seed=seed, days=540, step=7
    )
    # abrupt, substantial shedding
    assert summary.peak_loss > 0.4
    # full recovery: no permanent loss and hair returns near baseline
    assert summary.permanent_loss < 1e-9
    assert summary.recovered
    assert course.lost_fraction[-1] == 0.0


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_sustained_traction_causes_partly_permanent_loss(seed: int) -> None:
    summary, _course = simulate_effluvium(
        interventions=tuple(traction(60, 400)), seed=seed, days=720, step=7
    )
    # a non-zero fraction is lost permanently, and loss does not fully recover
    assert summary.permanent_loss > 0.1
    assert not summary.recovered
    assert summary.final_loss > summary.permanent_loss - 1e-9


# -- shedding is fast; the hair-loss peak lags via the regrowth cycle ---------------------------
def test_shedding_is_prompt_and_the_injured_state_is_transient() -> None:
    _s, c = simulate_effluvium(interventions=(toxic_insult(60, 21),), seed=1, days=540, step=7)
    # the dystrophic (injured, shedding) state peaks within ~2 weeks of the insult
    inj_peak_day = float(c.time[int(np.argmax(c.injured_fraction))])
    assert 60 <= inj_peak_day <= 60 + 21
    # and it empties again afterwards (reversible)
    assert c.injured_fraction[-1] < 0.02
    # the hair-loss peak comes later (shed follicles sit in telogen/latency before regrowth)
    assert float(c.time[int(np.argmax(c.hair_loss))]) > inj_peak_day


# -- healthy baseline and the absorbing lost state ----------------------------------------------
def test_no_insult_means_no_injury_and_no_loss() -> None:
    result = run(build_injury(follicles=2000), _cfg(300, 10.0, "day"))
    for s in ("injured_matrix", LOST):
        assert np.all(column(result, f"Scalp follicles.{s}") == 0)


def test_persistence_zero_never_loses_a_follicle_permanently() -> None:
    # a pulse with persistence 0 (toxic) leaves the lost state empty for all time
    _s, c = simulate_effluvium(interventions=(toxic_insult(60, 30),), seed=2, days=540, step=7)
    assert np.all(c.lost_fraction == 0.0)


def test_lost_state_is_absorbing() -> None:
    result = run(
        build_injury(follicles=3000),
        _cfg(720, 7.0, "day"),
        interventions=tuple(traction(60, 400)),
    )
    lost = column(result, f"Scalp follicles.{LOST}")
    assert np.all(np.diff(lost) >= 0)  # count only ever rises


# -- bit-identical resume -----------------------------------------------------------------------
def test_resume_is_bit_identical() -> None:
    compiled = compile_for(
        build_injury(follicles=1500), default_registry(), Representation.UNIT_POPULATION
    )
    cfg = _cfg(360, 1.0, "day")
    ivs = tuple(traction(30, 300))
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=3, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    assert checkpoints
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=3, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time
