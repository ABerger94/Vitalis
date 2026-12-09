"""Scientific checks of the scarring (cicatricial) alopecia model (milestone A6).

Exit gate (full-buildout-plan section 8): the module reproduces a disease-associated
behavior - chronic inflammation drives progressive, irreversible follicle loss, which an
anti-inflammatory intervention prevents, while destroyed follicles never return. The
four research outcomes are reported separately and regeneration is structurally zero.
Oracles are exact (the fibrosis environment-rule chain, empty states) or use D5
tolerances.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.biology.hair.diseases.scarring import (
    MILIEU,
    NICHE_DAMAGED,
    SCARRED,
    anti_inflammatory,
    build_scarring,
    compare_outcomes,
    course_of,
    onset,
)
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


def env(result, name: str) -> np.ndarray:  # type: ignore[no-untyped-def]
    return column(result, f"{MILIEU}.{name}")


# -- exit gate: progressive, irreversible loss prevented by intervention ------------------------
@pytest.mark.parametrize("subtype", ["lymphocytic", "neutrophilic"])
def test_untreated_disease_scars_progressively_and_irreversibly(subtype: str) -> None:
    result = run(
        build_scarring(subtype=subtype, follicles=3000),
        _cfg(104 * 7, 7.0, "day"),
        interventions=tuple(onset(0.0)),
    )
    c = course_of(result)
    # scarred follicles only accumulate: the count never decreases (absorbing state)
    scarred_count = column(result, f"Scalp follicles.{SCARRED}")
    assert np.all(np.diff(scarred_count) >= 0)
    # substantial irreversible loss by two years, and hair loss is severe
    assert c.scarred_fraction[-1] > 0.3
    assert c.hair_loss[-1] > 0.5


def test_intervention_prevents_damage_but_cannot_reverse_scarring() -> None:
    model = build_scarring(subtype="lymphocytic", follicles=3000)
    days = 104 * 7
    # treat early (week 4) vs never
    untreated = course_of(run(model, _cfg(days, 7.0, "day"), interventions=tuple(onset(0.0))))
    treated = course_of(
        run(
            model,
            _cfg(days, 7.0, "day"),
            interventions=(*onset(0.0), anti_inflammatory(4 * 7, days, 0.05)),
        )
    )
    # much less scarring with early treatment (damage prevented)
    assert treated.scarred_fraction[-1] < 0.5 * untreated.scarred_fraction[-1]
    # whatever scarred before treatment is frozen: the scarred fraction never falls
    assert np.all(np.diff(treated.scarred_fraction) >= -1e-12)
    assert np.all(np.diff(untreated.scarred_fraction) >= -1e-12)


# -- healthy start matches A2 and disease states start empty ------------------------------------
def test_healthy_start_matches_a2_and_leaves_disease_states_empty() -> None:
    a2 = compile_for(
        build_hair_cycle(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    sc = compile_for(
        build_scarring(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    w2, wsc = stationary_weights(a2), stationary_weights(sc)
    assert wsc[:4] == pytest.approx(w2, rel=1e-12)
    assert wsc[4:] == [0.0, 0.0, 0.0]  # inflamed, niche_damaged, scarred
    # a healthy run (no onset) keeps the disease states empty for all time
    result = run(build_scarring(follicles=2000), _cfg(400, 10.0, "day"))
    for s in ("inflamed", NICHE_DAMAGED, SCARRED):
        assert np.all(column(result, f"Scalp follicles.{s}") == 0)


# -- oracle: the fibrosis environment-rule chain follows its inputs exactly ----------------------
def _fibrosis(
    inflammation: float, tgf: float, avail: float, mmp: float, prot: float
) -> dict[str, float]:
    s = avail * tgf * 2 / (1 + tgf)  # tgf_beta_signalling (K=n=1)
    activated = (s * 2 / (1 + s)) * (1 + inflammation) / 2  # fibroblast_activation (K_tgf=gamma=1)
    drive = activated / max(mmp, 0.05)  # ecm_remodelling (floor=0.05)
    injury = inflammation * 2 / (1 + prot)  # niche_injury (delta=1)
    return {
        "tgf_signal": s,
        "activated_fibroblasts": activated,
        "fibrotic_drive": drive,
        "niche_injury": injury,
    }


def test_fibrosis_rules_follow_their_inputs_exactly() -> None:
    def iv(name: str, value: float, t: float, until: float | None = None) -> Intervention:
        return Intervention(
            time=Q(t, "day"),
            until=None if until is None else Q(until, "day"),
            target=f"{MILIEU}:{name}",
            operation=InterventionOperation.SET,
            value=Q(value, "1"),
        )

    ivs = (
        *onset(10.0),  # inflammation, tgf_beta -> 1 at day 10
        iv("tgf_beta_availability", 0.25, 40, 70),
        iv("mmp", 3.0, 55, 90),
        iv("niche_protection", 4.0, 80),
    )
    result = run(build_scarring(follicles=200), _cfg(100, 1.0, "day"), interventions=ivs)
    t = np.asarray(result.times)
    for i, ti in enumerate(t):
        infl = tgf = 1.0 if ti >= 10 else 0.0
        avail = 0.25 if 40 <= ti < 70 else 1.0
        mmp = 3.0 if 55 <= ti < 90 else 1.0
        prot = 4.0 if ti >= 80 else 1.0
        for name, v in _fibrosis(infl, tgf, avail, mmp, prot).items():
            assert env(result, name)[i] == pytest.approx(v, rel=1e-12, abs=1e-15), (ti, name)


# -- reversibility: viable follicles recover, scarred do not ------------------------------------
def test_viable_follicles_recover_while_scarred_stay_lost() -> None:
    """After anti-inflammatory treatment, inflamed/niche-damaged follicles return to the
    cycle (cycling fraction rises), but the scarred fraction is frozen."""
    model = build_scarring(subtype="lymphocytic", follicles=4000)
    days = 120 * 7
    c = course_of(
        run(
            model,
            _cfg(days, 7.0, "day"),
            interventions=(*onset(0.0), anti_inflammatory(20 * 7, days, 0.02)),
        )
    )
    weeks = c.time / 7.0
    i_treat = int(np.argmin(np.abs(weeks - 20)))
    # viable follicles recover: the cycling fraction rises after treatment (restoration)
    assert c.cycling_fraction[-1] > c.cycling_fraction[i_treat] + 0.05
    # scarred follicles never come back: the scarred fraction only ever rises, and the
    # viable (non-scarred) fraction can never exceed its value when treatment began only
    # through regeneration (it does not: scarred is monotone non-decreasing throughout).
    assert np.all(np.diff(c.scarred_fraction) >= -1e-12)


# -- the two subtypes are distinct configurations -----------------------------------------------
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_neutrophilic_scars_more_than_lymphocytic(seed: int) -> None:
    days = 78 * 7
    lym = course_of(
        run(
            build_scarring(subtype="lymphocytic", follicles=3000),
            _cfg(days, 7.0, "day"),
            interventions=tuple(onset(0.0)),
            seed=seed,
        )
    )
    neu = course_of(
        run(
            build_scarring(subtype="neutrophilic", follicles=3000),
            _cfg(days, 7.0, "day"),
            interventions=tuple(onset(0.0)),
            seed=seed,
        )
    )
    assert neu.scarred_fraction[-1] > lym.scarred_fraction[-1]


# -- the four outcomes are reported separately; regeneration is zero ----------------------------
def test_four_outcome_classes_are_separate_and_regeneration_is_zero() -> None:
    oc, courses = compare_outcomes(subtype="lymphocytic", seed=1, treat_from_weeks=6)
    assert set(courses) == {"untreated", "treated"}
    assert oc.regenerate_lost == 0.0  # absorbing scarred state: no mechanism
    assert 0.0 < oc.prevent_damage <= 1.0  # early treatment prevents damage
    assert 0.0 < oc.preserve_survivors <= 1.0
    assert 0.0 <= oc.restore_viable <= 1.0
    assert "never merged" in oc.note


# -- interventions on derived variables are rejected (decision D8) ------------------------------
def test_interventions_on_derived_variables_are_rejected() -> None:
    compiled = compile_for(
        build_scarring(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    bad = (
        Intervention(
            time=Q(1, "day"),
            target=f"{MILIEU}:fibrotic_drive",
            operation=InterventionOperation.SET,
            value=Q(1, "1"),
        ),
    )
    result = create_simulation(compiled, _cfg(5, 1, "day"), seed=1, interventions=bad).run()
    assert result.status is SimulationStatus.FAILED
    assert "intervention.derived_target" in {i.code for i in result.validation.issues}


# -- bit-identical resume -----------------------------------------------------------------------
def test_resume_is_bit_identical() -> None:
    compiled = compile_for(
        build_scarring(follicles=1500), default_registry(), Representation.UNIT_POPULATION
    )
    cfg = _cfg(300, 1.0, "day")
    ivs = (*onset(10.0), anti_inflammatory(120.0, 260.0))
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=5, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    assert checkpoints
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=5, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time
