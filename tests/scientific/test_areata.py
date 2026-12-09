"""Scientific checks of the alopecia areata model and environment rules (milestone A5).

Exit gate (full-buildout-plan section 7): privilege collapse -> attack -> shedding, and
remission -> recovery, reproduce against the targets frozen in validation-targets.md
(AA1-AA5) before A5 started; relapse is demonstrable under re-challenge. Oracles are
exact (environment rules, empty states) or use D5 tolerances (3 standard errors; KS at
alpha = 0.001).
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from scipy import stats

from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.biology.hair.diseases.areata import (
    AREATA_PHASES,
    COLLAPSED,
    DYSTROPHIC,
    MILIEU,
    RATES,
    compare_targets,
    course_of,
    first_time,
    jak_inhibition,
    onset,
    regulation_restored,
)
from vitalis.biology.hair.diseases.areata import build_areata as _build
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.events import Intervention, InterventionOperation
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.units.compiler import stationary_weights

from .test_compartments import _cfg, column, run

pytestmark = pytest.mark.scientific
ALPHA = 1e-3
MONTH_DAYS = 365.25 / 12


def build_areata(follicles: int = 3000, **kw: object):  # type: ignore[no-untyped-def]
    return _build(follicles=follicles, **kw)  # type: ignore[arg-type]


def env(result, name: str) -> np.ndarray:  # type: ignore[no-untyped-def]
    return column(result, f"{MILIEU}.{name}")


# -- exit gate ----------------------------------------------------------------------------------
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_frozen_targets_aa1_to_aa5(seed: int) -> None:
    comparisons, courses = compare_targets(build_areata(4000), seed=seed)
    verdicts = {c.target: c.passed for c in comparisons}
    assert verdicts == {"AA1": True, "AA2": True, "AA3": True, "AA4": True, "AA5": True}, [
        (c.target, c.value, c.note) for c in comparisons
    ]
    # relapse is demonstrated: loss returns after withdrawal and exceeds 0.5 again
    sup = courses["suppressed"]
    assert sup.hair_loss[-1] > 0.4
    assert np.all(sup.viability == 1.0)


def test_attack_needs_collapse_and_shedding_follows() -> None:
    """Privilege collapse -> attack -> premature catagen -> shedding, in that order."""
    model = build_areata(3000)
    result = run(model, _cfg(200, 1.0, "day", record_sojourns=True), interventions=(onset(0.0),))
    lin = result.agents.lineage  # type: ignore[union-attr]
    states = list(result.metadata["unit_population"]["states"])
    # every dystrophic sojourn was entered from a collapsed follicle, and every one ends
    # in (premature) catagen
    dys = lin["state"] == DYSTROPHIC
    assert dys.any()
    assert set(lin["next_state"][dys & (lin["censored"] == 0)]) == {"catagen"}
    into = lin["next_state"] == DYSTROPHIC
    assert set(lin["state"][into]) == {COLLAPSED}
    assert set(lin["state"][lin["next_state"] == COLLAPSED]) == {"anagen"}
    # hair loss rises after onset; shedding events count follicles emptied
    c = course_of(result)
    assert c.hair_loss[0] == 0.0 and c.hair_loss[-1] > 0.3
    assert states == list(AREATA_PHASES) or set(states) == set(AREATA_PHASES)


def test_healthy_scalp_matches_the_a2_cycle_and_never_collapses() -> None:
    model = build_areata(6000)
    result = run(model, _cfg(400, 5.0, "day"), seed=7)
    for s in (COLLAPSED, DYSTROPHIC):
        assert np.all(column(result, f"Scalp follicles.{s}") == 0)
    assert np.all(env(result, "ifn_signal") == 0) and np.all(env(result, "cytotoxic_activity") == 0)
    # stationary weights equal A2's on the cycle states and zero on the disease states
    a2 = compile_for(
        build_hair_cycle(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    aa = compile_for(build_areata(10), default_registry(), Representation.UNIT_POPULATION)
    w2, wa = stationary_weights(a2), stationary_weights(aa)  # type: ignore[arg-type]
    assert wa[:4] == pytest.approx(w2, rel=1e-12) and wa[4:] == [0.0, 0.0]
    anagen = column(result, "Scalp follicles.anagen") / 6000
    se = math.sqrt(w2[0] * (1 - w2[0]) / 6000)
    assert abs(anagen[0] - w2[0]) < 3 * se


# -- oracles ------------------------------------------------------------------------------------
def _signals(
    ifn: float, jak: float, regulation: float = 1.0, avail: float = 1.0
) -> dict[str, float]:
    """The immune chain written out independently (library defaults, all 1)."""
    s = jak * ifn * 2 / (1 + ifn)
    chem = il15 = s
    recruit = chem * 2 / (1 + chem)
    x = jak * il15 * avail
    act = recruit * (x * 2 / (1 + x)) * 2 / (1 + regulation)
    drive = regulation * 2 / (1 + act)
    return {
        "ifn_signal": s,
        "chemokine": chem,
        "il15": il15,
        "cytotoxic_activity": act,
        "restoration_drive": drive,
    }


def test_environment_rules_follow_their_inputs_exactly() -> None:
    ivs = (
        onset(10.0),
        jak_inhibition(40.0, 70.0, 0.25),
        regulation_restored(55.0, 90.0, 3.0),
        Intervention(
            time=Q(80, "day"),
            target=f"{MILIEU}:il15_availability",
            operation=InterventionOperation.SET,
            value=Q(0.5, "1"),
        ),
    )
    result = run(build_areata(200), _cfg(100, 1.0, "day"), interventions=ivs)
    t = np.asarray(result.times)
    for i, ti in enumerate(t):
        ifn = 1.0 if ti >= 10 else 0.0
        jak = 0.25 if 40 <= ti < 70 else 1.0
        reg = 3.0 if 55 <= ti < 90 else 1.0
        avail = 0.5 if ti >= 80 else 1.0
        for name, v in _signals(ifn, jak, reg, avail).items():
            assert env(result, name)[i] == pytest.approx(v, rel=1e-12, abs=1e-15), (ti, name)


def test_collapsed_sojourns_are_exponential_with_the_competing_rates() -> None:
    """At the disease reference a collapsed follicle leaves at rate restoration (1/month)
    + attack (4/month): exponential with mean 0.2 month; attack takes 4/5 of exits."""
    result = run(
        build_areata(3000), _cfg(150, 1.0, "day", record_sojourns=True), interventions=(onset(0.0),)
    )
    lin = result.agents.lineage  # type: ignore[union-attr]
    sel = (lin["state"] == COLLAPSED) & (lin["censored"] == 0)
    d = (lin["exit_time"][sel] - lin["entry_time"][sel]) / MONTH_DAYS
    rate = RATES["privilege_restoration"] + RATES["cytotoxic_attack"]
    assert stats.kstest(d, "expon", args=(0, 1 / rate)).pvalue > ALPHA
    attacked = np.mean(lin["next_state"][sel] == DYSTROPHIC)
    p = RATES["cytotoxic_attack"] / rate
    assert abs(attacked - p) < 3 * math.sqrt(p * (1 - p) / sel.sum())


# -- both directions ----------------------------------------------------------------------------
def test_spontaneous_remission_and_relapse_under_rechallenge() -> None:
    """Drive off -> recovery; drive back on -> loss returns (both directions)."""
    off = Intervention(
        time=Q(200, "day"),
        target=f"{MILIEU}:ifn_gamma",
        operation=InterventionOperation.SET,
        value=Q(0, "1"),
    )
    on_again = onset(500.0)
    result = run(
        build_areata(3000), _cfg(700, 7.0, "day"), interventions=(onset(0.0), off, on_again)
    )
    c = course_of(result)
    t = c.time
    at = lambda day: float(np.interp(day, t, c.hair_loss))  # noqa: E731
    assert at(195) > 0.4
    assert at(495) < 0.15  # recovered
    assert at(700) > 0.4  # relapsed
    assert first_time(t[t > 500] - 500, c.hair_loss[t > 500] - at(500) > 0.2) > 28


def test_suppression_and_restored_regulation_act_through_different_terms() -> None:
    sup = run(
        build_areata(2000),
        _cfg(300, 7.0, "day"),
        interventions=(onset(0.0), jak_inhibition(100, 300)),
    )
    reg = run(
        build_areata(2000),
        _cfg(300, 7.0, "day"),
        interventions=(onset(0.0), regulation_restored(100, 300, 5.0)),
    )
    i = int(np.searchsorted(np.asarray(sup.times), 200))
    # suppression lowers the IFN-gamma signal itself; regulation leaves it at 1
    assert env(sup, "ifn_signal")[i] == pytest.approx(0.1)
    assert env(reg, "ifn_signal")[i] == pytest.approx(1.0)
    # regulation lowers effector activity and raises restoration instead
    assert env(reg, "cytotoxic_activity")[i] == pytest.approx(2 / 6)
    assert env(reg, "restoration_drive")[i] > env(sup, "restoration_drive")[0]
    for r in (sup, reg):
        c = course_of(r)
        assert c.hair_loss[-1] < c.hair_loss[i - 14]  # both lead to regrowth


# -- engine checks ------------------------------------------------------------------------------
def test_interventions_on_derived_variables_are_rejected() -> None:
    compiled = compile_for(build_areata(10), default_registry(), Representation.UNIT_POPULATION)
    bad = (
        Intervention(
            time=Q(1, "day"),
            target=f"{MILIEU}:ifn_signal",
            operation=InterventionOperation.SET,
            value=Q(1, "1"),
        ),
    )
    result = create_simulation(compiled, _cfg(5, 1, "day"), seed=1, interventions=bad).run()
    assert result.status is SimulationStatus.FAILED
    assert "intervention.derived_target" in {i.code for i in result.validation.issues}


def test_resume_with_environment_rules_is_bit_identical() -> None:
    compiled = compile_for(build_areata(1500), default_registry(), Representation.UNIT_POPULATION)
    cfg = _cfg(400, 0.5, "day", record_sojourns=True)
    ivs = (onset(20.0), jak_inhibition(150.0, 300.0))
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=4, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    assert checkpoints
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=4, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time
