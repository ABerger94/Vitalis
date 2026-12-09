"""Scientific checks of typed unit state and compartments (milestone A3).

Exit gate: a follicle given the full compartment graph but no variables, updates or
bridges reproduces the A2 results bit for bit. The other checks use exact oracles
(deterministic updates, fixed durations, thresholds) or sampling-error tolerances
(decision D5: 3 standard errors, or Kolmogorov-Smirnov at alpha = 0.001).

Factors such as 0.9 below are test values that exercise the machinery; they are not
estimates of any biological quantity.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from scipy import stats

from vitalis.biology.hair.cycle import R2_ANAGEN, build_hair_cycle
from vitalis.biology.hair.ontology import (
    CELL_POPULATIONS,
    add_anatomy,
    add_structural_state,
)
from vitalis.biology.hair.telogen_effluvium import build_telogen_effluvium, trigger
from vitalis.biology.units import (
    CONSTANT_BRIDGEABLE,
    ENVIRONMENT,
    BridgeSpec,
    TransitionSpec,
    UpdateSpec,
    VariableSpec,
    build_unit_model,
    constant,
    fixed,
    lognormal,
    threshold,
)
from vitalis.domain.bridges import BridgeMapping, MappingKind
from vitalis.domain.entities import StateVariableSpec
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.events import Intervention, InterventionOperation
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific
ALPHA = 1e-3
DAY = 86400.0


def _cfg(t_end: float, interval: float, unit: str, **solver: object) -> SolverConfiguration:
    return SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=t_end,
        observation_interval=interval,
        time_unit=unit,
        **solver,  # type: ignore[arg-type]
    )


def run(
    model: ModelDefinition,
    cfg: SolverConfiguration,
    *,
    seed: int = 1,
    interventions: tuple[Intervention, ...] = (),
) -> SimulationResult:
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    result = create_simulation(compiled, cfg, seed=seed, interventions=interventions).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation.issues
    return result


def column(result: SimulationResult, name: str) -> np.ndarray:
    i = next(i for i, v in enumerate(result.variables) if v.name == name)
    return result.values[:, i]


# -- exit gate ---------------------------------------------------------------------------------
@pytest.mark.parametrize("telogen_effluvium", [False, True])
def test_compartmented_follicle_reproduces_a2_bit_for_bit(telogen_effluvium: bool) -> None:
    def build() -> ModelDefinition:
        if telogen_effluvium:
            return build_telogen_effluvium(follicles=3000)
        return build_hair_cycle(follicles=3000)

    plain = build()
    compartmented = build()
    added = add_anatomy(compartmented, cell_populations=[c.name for c in CELL_POPULATIONS])
    assert len(added) == 11 + len(CELL_POPULATIONS)
    assert compartmented.content_hash() != plain.content_hash()
    compiled = compile_for(compartmented, default_registry(), Representation.UNIT_POPULATION)
    assert compiled.variables == () and compiled.bridges == ()  # type: ignore[union-attr]
    cfg = _cfg(1500, 1.0, "day", record_sojourns=True, snapshot_every=100)
    ivs = (trigger(Q(400, "day")),) if telogen_effluvium else ()
    a = run(plain, cfg, seed=4, interventions=ivs)
    b = run(compartmented, cfg, seed=4, interventions=ivs)
    assert a.data_hash() == b.data_hash()
    assert [v.name for v in a.variables] == [v.name for v in b.variables]
    assert a.metadata["events"] == b.metadata["events"]
    assert a.metadata["unit_population"] == b.metadata["unit_population"]


# -- updates at re-entry -----------------------------------------------------------------------
def test_structural_state_follows_reentries_exactly() -> None:
    model = build_hair_cycle(follicles=1500)
    add_structural_state(model, diameter_factor=Q(0.9, "1"), shaft_factor=Q(0.95, "1"))
    result = run(model, _cfg(120, 1.0, "month", record_sojourns=True, snapshot_every=24))
    snaps = result.agents.snapshots  # type: ignore[union-attr]
    cycles = snaps["Follicle.cycles"]
    assert np.all(cycles == np.round(cycles)) and cycles.max() >= 3
    np.testing.assert_allclose(snaps["Follicle.diameter"], 0.9**cycles, rtol=1e-12)
    np.testing.assert_allclose(snaps["Hair shaft.shaft_diameter"], 0.95**cycles, rtol=1e-12)
    np.testing.assert_array_equal(snaps["Follicle.anagen_modifier"], 1.0)
    # cycles counts the follicle's re-entries into anagen, as recorded in its history
    lineage = result.agents.lineage  # type: ignore[union-attr]
    reentries = (lineage["state"] == "latency") & (lineage["next_state"] == "anagen")
    per_unit = np.bincount(lineage["unit_id"][reentries], minlength=1500)
    final = snaps["time"] == snaps["time"].max()
    np.testing.assert_array_equal(cycles[final][np.argsort(snaps["unit_id"][final])], per_unit)
    # the mean column is the population mean of the same values
    mean = column(result, "Scalp follicles.Follicle.diameter (mean)")
    assert mean[-1] == pytest.approx(snaps["Follicle.diameter"][final].mean(), rel=1e-12)
    assert result.metadata["solver_statistics"]["clipped_updates"] == 0
    assert "variables" in result.metadata["unit_population"]


def test_bridged_anagen_durations_scale_with_the_modifier() -> None:
    model = build_hair_cycle(follicles=3000, initial_state="latency")
    add_structural_state(model, anagen_factor=Q(0.8, "1"))
    result = run(model, _cfg(150, 1.0, "month", record_sojourns=True))
    lin = result.agents.lineage  # type: ignore[union-attr]
    anagen = (lin["state"] == "anagen") & (lin["censored"] == 0)
    m, s = R2_ANAGEN
    s2 = math.log1p((s / m) ** 2)
    reference = stats.lognorm(math.sqrt(s2), scale=math.exp(math.log(m) - s2 / 2))
    # the k-th anagen of a follicle follows its k-th re-entry: modifier 0.8**k
    order = np.zeros(lin["unit_id"].size, dtype=int)
    seen: dict[int, int] = {}
    for i in np.argsort(lin["entry_time"], kind="stable"):
        if anagen[i]:
            seen[int(lin["unit_id"][i])] = seen.get(int(lin["unit_id"][i]), 0) + 1
            order[i] = seen[int(lin["unit_id"][i])]
    for k in (1, 2):
        sel = anagen & (order == k)
        durations = lin["exit_time"][sel] - lin["entry_time"][sel]  # months
        assert sel.sum() > 2500  # nearly every follicle completes it before the end
        assert stats.kstest(durations / 0.8**k, reference.cdf).pvalue > ALPHA


def test_unit_modifier_matches_a2_fractions_statistically() -> None:
    plain = run(build_hair_cycle(follicles=20_000), _cfg(24, 1.0, "month"), seed=3)
    model = build_hair_cycle(follicles=20_000)
    add_structural_state(model)
    bridged = run(model, _cfg(24, 1.0, "month"), seed=5)
    for phase in ("anagen", "telogen"):
        a = column(plain, f"Scalp follicles.{phase}") / 20_000
        b = column(bridged, f"Scalp follicles.{phase}") / 20_000
        p = a.mean()
        se = math.sqrt(2 * p * (1 - p) / 20_000)
        assert abs(a.mean() - b.mean()) < 3 * se * 2  # time-correlated: generous factor 2


# -- fixed durations and thresholds ------------------------------------------------------------
def test_fixed_duration_sojourns_are_exact_and_follow_interventions() -> None:
    model = build_unit_model(
        "fixed",
        ["a", "b"],
        [
            fixed("a_exit", "a", "b", Q(3, "day")),
            lognormal("b_exit", "b", "a", Q(5, "day"), Q(2, "day")),
        ],
        units=4000,
    )
    shorten = Intervention(
        time=Q(50, "day"),
        target="a_exit.duration",
        operation=InterventionOperation.SET,
        value=Q(1, "day"),
    )
    result = run(
        model, _cfg(100, 0.5, "day", record_sojourns=True), seed=2, interventions=(shorten,)
    )
    lin = result.agents.lineage  # type: ignore[union-attr]
    a = (lin["state"] == "a") & (lin["censored"] == 0)
    d = lin["exit_time"][a] - lin["entry_time"][a]
    before = a & (lin["exit_time"] < 50) & (lin["left_truncated"] == 0)
    after = a & (lin["entry_time"] >= 50)
    np.testing.assert_allclose(lin["exit_time"][before] - lin["entry_time"][before], 3.0, atol=1e-9)
    np.testing.assert_allclose(lin["exit_time"][after] - lin["entry_time"][after], 1.0, atol=1e-9)
    # units already past one day in 'a' leave the moment the duration is shortened
    caught = a & (lin["entry_time"] < 49) & (lin["exit_time"] >= 50)
    assert caught.sum() > 100
    np.testing.assert_allclose(lin["exit_time"][caught], 50.0, atol=1e-9)
    assert d.min() >= 0
    # stationary start: the fraction in 'a' is 3 / (3 + 5)
    frac = column(result, "Units.a")[:90] / 4000
    se = math.sqrt(0.375 * 0.625 / 4000)
    assert abs(frac.mean() - 0.375) < 3 * se * 3


def test_threshold_exit_fires_on_entry_once_the_variable_crosses() -> None:
    size = StateVariableSpec(name="size", unit="1", valid_range=(0.0, None))
    model = build_unit_model(
        "threshold",
        ["grow", "rest", "lost"],
        [
            lognormal("grow_exit", "grow", "rest", Q(10, "day"), Q(3, "day")),
            TransitionSpec(
                "rest_exit",
                "rest",
                "grow",
                ("vitalis.state.lognormal_transition", "1.0.0"),
                {"mean": Q(4, "day"), "sd": Q(1, "day")},
                updates=(UpdateSpec("shrink", "Unit", "size", "multiply", Q(0.8, "1")),),
            ),
            threshold("loss", "grow", "lost", ("Unit", "size"), Q(0.5, "1"), event="loss"),
        ],
        units=2000,
        initial_state="grow",
        variables=[VariableSpec("Unit", size, Q(1, "1"))],
    )
    result = run(model, _cfg(200, 1.0, "day", record_sojourns=True, snapshot_every=50))
    lin = result.agents.lineage  # type: ignore[union-attr]
    lost = lin["next_state"] == "lost"
    assert lost.sum() > 1000
    # the loss is immediate: a zero-length 'grow' sojourn after the 4th shrink (0.8^4 < 0.5)
    np.testing.assert_array_equal(lin["exit_time"][lost], lin["entry_time"][lost])
    snaps = result.agents.snapshots  # type: ignore[union-attr]
    in_lost = snaps["phase"] == "lost"
    np.testing.assert_allclose(snaps["Unit.size"][in_lost], 0.8**4, rtol=1e-12)
    assert np.all(snaps["Unit.size"][~in_lost] >= 0.8**3 - 1e-12)
    assert column(result, "Units.loss (cumulative)")[-1] == column(result, "Units.lost")[-1]


# -- environment ------------------------------------------------------------------------------
def _environment_model(units: int) -> ModelDefinition:
    signal = StateVariableSpec(name="signal", unit="1")
    return build_unit_model(
        "environment",
        ["a", "b"],
        [
            TransitionSpec("a_exit", "a", "b", CONSTANT_BRIDGEABLE),
            constant("b_exit", "b", "a", Q(0.5, "1/day")),
        ],
        units=units,
        initial_state="a",
        variables=[VariableSpec(ENVIRONMENT, signal, Q(1, "1"))],
        bridges=[
            BridgeSpec(
                "signal_rate",
                (ENVIRONMENT, "signal"),
                ("a_exit", "rate"),
                BridgeMapping(
                    kind=MappingKind.LINEAR,
                    parameters={"intercept": Q(0, "1/day"), "slope": Q(0.1, "1/day")},
                ),
                shared=True,
            )
        ],
    )


def test_environment_intervention_drives_shared_bridge() -> None:
    n = 20_000
    window = Intervention(
        time=Q(10, "day"),
        until=Q(20, "day"),
        target=f"{ENVIRONMENT}:signal",
        operation=InterventionOperation.SET,
        value=Q(10, "1"),
    )
    result = run(_environment_model(n), _cfg(30, 0.5, "day"), seed=6, interventions=(window,))
    t = result.times
    signal = column(result, f"{ENVIRONMENT}.signal")
    np.testing.assert_array_equal(signal, np.where((t >= 10) & (t < 20), 10.0, 1.0))
    # two-state Markov chain: dp/dt = -k_ab p + k_ba (1 - p), k_ab = 0.1 * signal
    p, expected, dt = 1.0, [], 1e-3
    grid = np.arange(0, 30 + dt / 2, dt)
    for ti in grid:
        expected.append(p)
        k = 0.1 * (10.0 if 10 <= ti < 20 else 1.0)
        p += dt * (-k * p + 0.5 * (1 - p))
    exact = np.interp(t, grid, expected)
    frac = column(result, "Units.a") / n
    se = np.sqrt(exact * (1 - exact) / n)
    assert np.all(np.abs(frac - exact) < 4 * se + 2e-3)
    log = result.metadata["events"]
    assert [e["kind"] for e in log] == ["intervention", "intervention_end"]
    assert log[0]["after_si"] == 10.0 and log[1]["after_si"] == 1.0


def test_interventions_on_bridged_parameters_and_overlaps_are_rejected() -> None:
    model = _environment_model(10)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    bad = [
        Intervention(time=Q(1, "day"), target="a_exit.rate", operation="set", value=Q(1, "1/day")),
        Intervention(
            time=Q(1, "day"),
            until=Q(5, "day"),
            target=ENVIRONMENT,
            operation="set",
            value=Q(2, "1"),
        ),
        Intervention(
            time=Q(4, "day"),
            until=Q(6, "day"),
            target=f"{ENVIRONMENT}:signal",
            operation="multiply",
            value=Q(2, "1"),
        ),
    ]
    sim = create_simulation(compiled, _cfg(10, 1, "day"), seed=1, interventions=bad)
    result = sim.run()
    assert result.status is SimulationStatus.FAILED
    codes = {i.code for i in result.validation.issues}
    assert {"intervention.bridged_target", "intervention.overlap"} <= codes


# -- reproducibility ---------------------------------------------------------------------------
def test_resume_with_unit_variables_is_bit_identical() -> None:
    model = build_hair_cycle(follicles=2000)
    add_structural_state(model, diameter_factor=Q(0.9, "1"), anagen_factor=Q(0.95, "1"))
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = _cfg(1500, 0.5, "day", record_sojourns=True, snapshot_every=500)
    ivs = (trigger(Q(400, "day")),)
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=9, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    again = create_simulation(compiled, cfg, seed=9, interventions=ivs).run()
    assert full.data_hash() == again.data_hash()
    assert checkpoints
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=9, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time


def test_resume_with_environment_window_is_bit_identical() -> None:
    model = _environment_model(3000)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = _cfg(1500, 0.5, "day")
    ivs = (
        Intervention(
            time=Q(900, "day"),
            until=Q(1200, "day"),
            target=ENVIRONMENT,
            operation=InterventionOperation.MULTIPLY,
            value=Q(5, "1"),
        ),
    )
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=3, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    times = [ck.state.simulation_time / DAY for ck in checkpoints]
    assert 900.0 in times
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=3, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time
