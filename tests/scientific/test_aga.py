"""Scientific checks of the androgenetic alopecia model (milestone A4).

Exit gate (full-buildout-plan section 6):

* miniaturization emerges from the mechanism, never scripted per cycle: the model has no
  per-cycle factors, and every follicle's size equals the exact oracle built from its own
  receptor and 5-alpha-reductase values and its own count of re-entries;
* the direction of anagen shortening under elevated androgen signalling matches the
  sourced expectation (C2: balding subjects of R2 have shorter anagen than subject 1).

Profiles and factors are the model's labelled assumptions (see aga.py); stochastic
comparisons use the D5 tolerances (3 standard errors) or margins far outside them.
"""

from __future__ import annotations

import itertools
import json

import numpy as np
import pytest

from vitalis.biology.hair.diseases.aga import (
    COMPETING_DRIVERS,
    DHT_PATHWAY,
    PROFILES,
    THRESHOLD_RECEPTOR,
    anagen_durations,
    build_aga,
    reference_growth,
    sensitivity,
    summarize,
    sweep,
)
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.contract import ExecutionType
from vitalis.domain.model import InitialDistribution, ModelDefinition, StateTransition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.units.compiler import compile_unit_model

from .test_compartments import _cfg, run

pytestmark = pytest.mark.scientific


def _growth(receptor: np.ndarray, enzyme: np.ndarray, testosterone: float) -> np.ndarray:
    """The rule chain written out independently (default parameters, all 1)."""
    dht = testosterone * enzyme
    act = receptor * dht / (1.0 + dht)
    wnt = 1.0 / (1.0 + act)
    return wnt / (wnt + 1.0 + act)


# -- exit gate: emergence ------------------------------------------------------------------------
@pytest.mark.parametrize("testosterone", [1.0, 2.0])
def test_miniaturization_follows_each_follicles_own_signal_exactly(testosterone: float) -> None:
    model = build_aga(follicles=1500, testosterone=testosterone)
    scripted = [u for b in model.bindings.values() if b.transition for u in b.transition.updates]
    assert [u.name for u in scripted] == ["count_cycle"], "no scripted per-cycle factors"
    result = run(model, _cfg(180, 1.0, "month", record_sojourns=True, snapshot_every=30))
    s = result.agents.snapshots  # type: ignore[union-attr]
    ratio = _growth(s["Dermal papilla.receptor"], s["Outer root sheath.srd5a"], testosterone)
    ratio /= reference_growth()
    expected = np.minimum(ratio, 1.0) ** s["Follicle.cycles"]
    np.testing.assert_allclose(s["Follicle.diameter"], expected, rtol=1e-10, atol=1e-300)
    np.testing.assert_allclose(s["Hair shaft.shaft_diameter"], expected, rtol=1e-10, atol=1e-300)
    np.testing.assert_allclose(s["Follicle.anagen_modifier"], expected, rtol=1e-10, atol=1e-300)
    # the derived signals hold the values of the follicle's last re-entry
    seen = s["Follicle.cycles"] > 0
    np.testing.assert_allclose(
        s["Dermal papilla.growth_signal"][seen], (ratio * reference_growth())[seen], rtol=1e-12
    )
    assert np.all(s["Dermal papilla.dht"][~seen] == 0)
    # heterogeneity: per-follicle values are fixed for the run and spread as declared
    first = s["time"] == 0
    receptor = s["Dermal papilla.receptor"][first]
    assert receptor.mean() == pytest.approx(1.5, abs=3 * 1.5 * 0.2 / np.sqrt(1500))
    assert receptor.std() / receptor.mean() == pytest.approx(0.2, abs=0.02)
    stats = result.metadata["solver_statistics"]
    assert stats["clipped_initial_values"] == 0 and stats["clipped_rule_values"] > 0


def test_progressive_miniaturization_and_bimodal_sizes() -> None:
    result = run(build_aga(follicles=2000), _cfg(240, 1.0, "month", snapshot_every=48))
    rows = summarize(result)
    means = [r.mean_diameter for r in rows]
    assert means[0] == 1.0 and all(b < a for a, b in itertools.pairwise(means))
    functional = [r.functional_fraction for r in rows]
    assert all(b <= a for a, b in itertools.pairwise(functional))
    last = rows[-1]
    # some follicles become vellus-like while others stay terminal
    assert last.diameter_quantiles[0] < 0.05 and last.diameter_quantiles[2] == 1.0
    assert last.growth_output < rows[0].growth_output / 2


# -- exit gate: direction of anagen shortening ---------------------------------------------------
def test_anagen_shortens_under_androgen_signalling_as_in_c2() -> None:
    """C2 (R2): balding subjects 2 and 3 have mean anagen 5.2 and 6.5 months against 16.9
    for non-balding subject 1. The model is not calibrated to C2: only the direction is
    compared. (R2's balding subjects also have shorter latency and slightly longer
    telogen; the model changes neither, which the model card records.)"""
    windows = [(0.0, 24.0), (72.0, 120.0)]

    def durations(profile: str, testosterone: float = 1.0) -> list[tuple[float, float, int]]:
        model = build_aga(follicles=2000, profile=profile, testosterone=testosterone)
        cfg = _cfg(200, 1.0, "month", record_sojourns=True)
        return anagen_durations(run(model, cfg, seed=4), windows)

    occipital, balding, high = (
        durations("occipital"),
        durations("male_balding"),
        durations("male_balding", 2.0),
    )
    # balding follicles' anagen shortens over the years; the occipital site's hardly does
    assert balding[1][1] < 0.7 * balding[0][1]
    assert occipital[1][1] > 0.85 * occipital[0][1]
    # more androgen, shorter anagen; the late balding anagen moves towards C2's range
    assert high[1][1] < balding[1][1] < occipital[1][1]
    assert balding[1][1] < 16.91


def test_regional_and_exposure_ordering() -> None:
    def final(**kwargs: object) -> float:
        model = build_aga(follicles=1500, **kwargs)  # type: ignore[arg-type]
        return summarize(run(model, _cfg(180, 1.0, "month", snapshot_every=180)))[-1].mean_diameter

    occipital = final(profile="occipital")
    balding = final(profile="male_balding")
    assert balding < occipital - 0.2
    assert final(profile="male_balding", testosterone=2.0) < balding
    # exposure and sensitivity are separate: low exposure spares susceptible follicles
    assert final(profile="male_balding", testosterone=0.25) == 1.0
    # R16's female frontal levels sit below the threshold in this model (no loss)
    assert final(profile="female_frontal") == 1.0
    assert PROFILES["female_frontal"].enzyme == pytest.approx(1 / 3.25)


# -- sensitivity ---------------------------------------------------------------------------------
def test_dht_pathway_is_a_dominant_driver_among_independent_competitors() -> None:
    """A test, not an input: rank the DHT pathway against Wnt, inhibitory tone, DKK1,
    TGF-beta1, the regional threshold and the response gains."""
    report = sensitivity(build_aga(follicles=1000))
    obs = report.observables[0]
    ranked = [e.parameter for e in report.ranked(obs)]
    by = {e.parameter: e for e in report.entries if e.observable == obs}
    assert set(ranked) == set(DHT_PATHWAY + COMPETING_DRIVERS)
    # every DHT-pathway input that raises signalling lowers final diameter, and strongly
    for p in DHT_PATHWAY:
        e = by[p]
        assert e.normalized_se is not None and abs(e.normalized) > 3 * e.normalized_se
        assert (e.normalized > 0) == (p == "receptor_activation.K"), p
        assert abs(e.normalized) > 0.5
    assert ranked.index("Dermal papilla:receptor") < 3
    # exposure, enzyme and conversion rate enter only as a product: not separable
    t = by["Systemic circulation:testosterone"].normalized
    assert by["Outer root sheath:srd5a"].normalized == pytest.approx(t, rel=1e-9)
    assert by["androgen_conversion.k"].normalized == pytest.approx(t, rel=1e-9)
    # competing drivers act in their sourced directions
    assert by["papilla_response.wnt"].normalized > 0
    for p in ("inhibitory_tone", "dkk1_gain", "tgfb_gain"):
        assert by[f"papilla_response.{p}"].normalized < 0


def test_sweeps_on_the_dht_pathway_are_monotone() -> None:
    model = build_aga(follicles=800)
    for target in DHT_PATHWAY[:3]:
        points = sweep(model, target, (0.25, 0.5, 1.0, 2.0), months=96)
        d = [p.mean_diameter for p in points]
        assert all(b <= a for a, b in itertools.pairwise(d)), target
        assert d[0] > 0.99 and d[-1] < 0.5
    with pytest.raises(KeyError):
        sweep(model, "nope")


# -- reproducibility -----------------------------------------------------------------------------
def test_resume_with_rules_and_spreads_is_bit_identical() -> None:
    model = build_aga(follicles=1000)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = _cfg(120, 0.05, "month", record_sojourns=True, snapshot_every=400)
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=5).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    assert create_simulation(compiled, cfg, seed=5).run().data_hash() == full.data_hash()
    assert checkpoints
    for ck in checkpoints[:: max(1, len(checkpoints) // 4)]:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=5).run(resume=restored)
        assert resumed.data_hash() == full.data_hash()


# -- compiler checks -----------------------------------------------------------------------------
def errors(model: ModelDefinition) -> set[str]:
    report, _ = compile_unit_model(model, default_registry())
    return {i.code for i in report.errors}


def _binding(model: ModelDefinition, label: str):  # type: ignore[no-untyped-def]
    return next(b for b in model.bindings.values() if b.label == label)


def test_rule_bindings_are_ordered_and_checked() -> None:
    model = build_aga(follicles=20)
    report, compiled = compile_unit_model(model, default_registry())
    assert compiled is not None, report.issues
    assert [r.binding_ref for r in compiled.rules] == [
        "androgen_conversion",
        "receptor_activation",
        "papilla_response",
        "miniaturization",
    ]
    for b in model.bindings.values():
        c = default_registry().get(b.mechanism_key, b.mechanism_version).contract
        if b.transition == StateTransition(source="latency", target="anagen") and b.label != (
            "anagen_exit"
        ):
            assert c.execution_type in (
                ExecutionType.TRANSITION_RULE,
                ExecutionType.STATE_TRANSITION,
            )

    # reversed insertion order still runs in dependency order
    reordered = build_aga(follicles=20)
    reordered.bindings = dict(reversed(list(reordered.bindings.items())))
    _, again = compile_unit_model(reordered, default_registry())
    assert again is not None
    assert [r.binding_ref for r in again.rules] == [r.binding_ref for r in compiled.rules]

    # a rule needs a transition
    m = build_aga(follicles=20)
    b = _binding(m, "papilla_response")
    m.bindings[b.id] = b.model_copy(update={"transition": None})
    assert "mechanism.transition_missing" in errors(m)

    # two rules writing one variable on the same transition
    m = build_aga(follicles=20)
    b = _binding(m, "receptor_activation")
    conv = _binding(m, "androgen_conversion")
    m.bindings[b.id] = b.model_copy(
        update={"ports": {**b.ports, "activation": conv.ports["product"]}}
    )
    assert "rule.conflict" in errors(m)

    # a dependency cycle: conversion reads the activation that reads its product
    m = build_aga(follicles=20)
    conv = _binding(m, "androgen_conversion")
    act = _binding(m, "receptor_activation")
    m.bindings[conv.id] = conv.model_copy(
        update={"ports": {**conv.ports, "enzyme": act.ports["activation"]}}
    )
    assert "rule.cycle" in errors(m)

    # rules write unit variables only, never the shared environment
    m = build_aga(follicles=20)
    conv = _binding(m, "androgen_conversion")
    m.bindings[conv.id] = conv.model_copy(
        update={"ports": {**conv.ports, "product": conv.ports["substrate"]}}
    )
    assert "population.port_location" in errors(m)


def test_initial_distribution_checks() -> None:
    model = build_aga(follicles=20)
    # an environment variable cannot have a per-unit spread
    env = next(ic for ic in model.initial_conditions if ic.variable == "testosterone")
    model.set_initial(
        env.entity_id, env.value, "testosterone", distribution=InitialDistribution(cv=0.1)
    )
    assert "initial.distribution_target" in errors(model)
    # a zero starting value cannot be spread log-normally
    model = build_aga(follicles=20)
    dht = next(ic for ic in model.initial_conditions if ic.variable == "dht")
    model.set_initial(dht.entity_id, dht.value, "dht", distribution=InitialDistribution(cv=0.1))
    assert "initial.distribution_target" in errors(model)
    # a stationary start cannot take a spread in a variable feeding a bridge
    model = build_aga(follicles=20)
    mod = next(ic for ic in model.initial_conditions if ic.variable == "anagen_modifier")
    model.set_initial(
        mod.entity_id, mod.value, "anagen_modifier", distribution=InitialDistribution(cv=0.1)
    )
    assert "population.stationary_unsupported" in errors(model)
    model = build_aga(follicles=20, initial_state="anagen")
    model.set_initial(
        mod.entity_id, mod.value, "anagen_modifier", distribution=InitialDistribution(cv=0.1)
    )
    assert errors(model) == set()
    with pytest.raises(ValueError):
        InitialDistribution(cv=0)


def test_threshold_and_parameters_move_the_setpoint() -> None:
    assert reference_growth(receptor=1.0) > reference_growth() > reference_growth(receptor=1.5)
    assert THRESHOLD_RECEPTOR == 1.25
    m = build_aga(follicles=10, threshold_receptor=1.0)
    sp = _binding(m, "miniaturization").parameters["setpoint"]
    assert sp == Q(reference_growth(receptor=1.0), "1")
    m = build_aga(follicles=10, parameters={"papilla_response": {"tgfb_gain": 2.0}})
    assert _binding(m, "papilla_response").parameters["tgfb_gain"] == Q(2.0, "1")
    assert _binding(m, "miniaturization").parameters["setpoint"] == Q(
        reference_growth({"papilla_response": {"tgfb_gain": 2.0}}), "1"
    )


def test_every_rule_parameter_is_sourced_or_flagged() -> None:
    model = build_aga(follicles=10)
    rules = [
        b
        for b in model.bindings.values()
        if b.mechanism_key.startswith("vitalis.hair.")
        and b.label
        in ("androgen_conversion", "receptor_activation", "papilla_response", "miniaturization")
    ]
    assert len(rules) == 4
    for b in rules:
        assert set(b.parameter_sources) == set(b.parameters), b.label
        for src in b.parameter_sources.values():
            assert src.assumption and src.assumption.startswith("ASSUMPTION")
        assert b.evidence_ids
        assert b.evidence_status.value == "unvalidated"
        for ev in b.evidence_ids:
            rec = model.graph.get_evidence(ev)
            assert rec.verification is not None
            species = rec.context.species if rec.context else None
            if species != "Homo sapiens" or (
                rec.context and rec.context.experimental_system.value == "cell_culture"
            ):
                assert ev in b.species_transfers or b.label == "androgen_conversion", (
                    b.label,
                    rec.title,
                )
