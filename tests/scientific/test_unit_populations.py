"""Scientific checks of the unit-population engine (Sprint A2).

Every tolerance is derived from sampling error (decision D5): 3 standard errors of the
simulated estimate, or a Kolmogorov-Smirnov test at alpha = 0.001. Seeds are fixed, so
each check is deterministic; the tolerances say how unlucky a seed would have to be.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from scipy import integrate, stats

from vitalis.biology.hair.cycle import (
    CATAGEN_ASSUMED,
    R2_ANAGEN,
    R2_LATENCY,
    build_hair_cycle,
    telogen_moments,
)
from vitalis.biology.hair.telogen_effluvium import build_telogen_effluvium, trigger
from vitalis.biology.units import build_unit_model, constant, lognormal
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
MONTH = 365.25 / 12  # days


def run(
    model: ModelDefinition,
    *,
    t_end: float,
    interval: float,
    unit: str = "month",
    seed: int = 1,
    interventions: tuple[Intervention, ...] = (),
    **solver: object,
) -> SimulationResult:
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=t_end,
        observation_interval=interval,
        time_unit=unit,
        **solver,  # type: ignore[arg-type]
    )
    result = create_simulation(compiled, cfg, seed=seed, interventions=interventions).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation.issues
    return result


def lognormal_dist(mean: float, sd: float) -> stats.rv_continuous:
    s2 = math.log1p((sd / mean) ** 2)
    return stats.lognorm(math.sqrt(s2), scale=math.exp(math.log(mean) - s2 / 2))


HAIR_MEANS = [R2_ANAGEN[0], CATAGEN_ASSUMED[0], telogen_moments()[0], R2_LATENCY[0]]
HAIR_SDS = [R2_ANAGEN[1], CATAGEN_ASSUMED[1], telogen_moments()[1], R2_LATENCY[1]]
PHASES = ("anagen", "catagen", "telogen", "latency")


# -- renewal oracle --------------------------------------------------------------------------
def test_stationary_phase_fractions_match_renewal_theory() -> None:
    """Started in equilibrium, independent follicles stay in it: at any fixed time the
    phase counts are multinomial with p_i = d_i / sum(d) (latency included)."""
    n = 40_000
    r = run(build_hair_cycle(follicles=n), t_end=60, interval=12)
    p = np.array(HAIR_MEANS) / sum(HAIR_MEANS)
    for row in (0, -1):  # initial sample and five years (about three cycles) later
        counts = r.values[row, :4]
        assert counts.sum() == n
        se = np.sqrt(p * (1 - p) / n)
        assert np.all(np.abs(counts / n - p) < 3 * se), (counts / n, p)


def test_shedding_rate_matches_renewal_theory() -> None:
    """Sheddings per follicle over T: mean T / mu, variance about T sigma^2 / mu^3
    (stationary renewal counting process), with mu, sigma^2 of the cycle length."""
    n, t_end = 20_000, 120.0
    r = run(build_hair_cycle(follicles=n), t_end=t_end, interval=12)
    mu = sum(HAIR_MEANS)
    var = sum(s * s for s in HAIR_SDS)
    expected = n * t_end / mu
    se = math.sqrt(n * t_end * var / mu**3)
    shed = r.final("Scalp follicles.shedding (cumulative)")
    assert abs(shed - expected) < 3 * se, (shed, expected, se)


def test_zero_latency_textbook_fractions() -> None:
    """Textbook check (spec 3.2): anagen 3 years, catagen 2 weeks, telogen 3 months and
    no latency give about 91 % anagen, 1 % catagen, 8 % telogen."""
    durations = {"anagen": 36.0, "catagen": 14 / MONTH, "telogen": 3.0}
    model = build_unit_model(
        "Textbook cycle",
        list(durations),
        [
            lognormal("a", "anagen", "catagen", Q(36, "month"), Q(6, "month")),
            lognormal("c", "catagen", "telogen", Q(14, "day"), Q(3, "day")),
            lognormal("t", "telogen", "anagen", Q(3, "month"), Q(1, "month"), "shedding"),
        ],
        units=50_000,
    )
    r = run(model, t_end=24, interval=12)
    d = np.array(list(durations.values()))
    p = d / d.sum()
    assert np.round(p, 2).tolist() == [0.91, 0.01, 0.08]
    shares = r.values[-1, :3] / 50_000
    se = np.sqrt(p * (1 - p) / 50_000)
    assert np.all(np.abs(shares - p) < 3 * se)


# -- sojourn durations -------------------------------------------------------------------
def first_sojourns(r: SimulationResult, state: str) -> tuple[np.ndarray, np.ndarray]:
    """Durations and censoring flags of each unit's first sojourn in ``state`` that
    began at or after t = 0 (no left truncation)."""
    s = r.agents.lineage  # type: ignore[union-attr]
    mask = (s["state"] == state) & (s["left_truncated"] == 0)
    _, idx = np.unique(s["unit_id"][mask], return_index=True)
    rows = np.flatnonzero(mask)[idx]
    durations = s["exit_time"][rows] - s["entry_time"][rows]
    return durations, s["censored"][rows].astype(bool)


def test_durations_are_lognormal_ks_with_truncation() -> None:
    """Every follicle starts in anagen at t = 0. Completed first anagens are a sample of
    the log-normal truncated at t_end (later ones are censored): KS against F(x)/F(T)."""
    n, t_end = 5000, 60.0
    model = build_hair_cycle(follicles=n, initial_state="anagen")
    r = run(model, t_end=t_end, interval=6, record_sojourns=True)
    dist = lognormal_dist(*R2_ANAGEN)
    d, censored = first_sojourns(r, "anagen")
    assert d.size == n
    done = d[~censored]
    assert np.all(d[censored] >= t_end - 1e-9)
    p = stats.kstest(done, lambda x: dist.cdf(x) / dist.cdf(t_end)).pvalue
    assert p > ALPHA, p
    # the censored share is a binomial with p = S(t_end)
    surv = dist.sf(t_end)
    assert abs(censored.mean() - surv) < 3 * math.sqrt(surv * (1 - surv) / n)
    # catagen and telogen follow (few are censored at five years)
    for state, i in (("catagen", 1), ("telogen", 2)):
        d, c = first_sojourns(r, state)
        dist_i = lognormal_dist(HAIR_MEANS[i], HAIR_SDS[i])
        assert stats.kstest(d[~c], dist_i.cdf).pvalue > ALPHA


def kaplan_meier(t: np.ndarray, censored: np.ndarray, at: np.ndarray) -> tuple[np.ndarray, ...]:
    order = np.argsort(t)
    t, censored = t[order], censored[order]
    at_risk = np.arange(t.size, 0, -1)
    events = ~censored
    factors = np.where(events, 1 - 1 / at_risk, 1.0)
    s = np.cumprod(factors)
    g = np.cumsum(np.where(events, 1 / (at_risk * np.maximum(at_risk - 1, 1)), 0.0))
    idx = np.searchsorted(t, at, side="right") - 1
    surv = np.where(idx >= 0, s[np.maximum(idx, 0)], 1.0)
    var = surv**2 * np.where(idx >= 0, g[np.maximum(idx, 0)], 0.0)
    return surv, np.sqrt(var)


def test_kaplan_meier_with_heavy_censoring() -> None:
    """One year of follow-up censors about 40 % of first anagens; KM still recovers S(a)
    within 3 Greenwood SEs across the observed window."""
    model = build_hair_cycle(follicles=4000, initial_state="anagen")
    r = run(model, t_end=12, interval=3, record_sojourns=True)
    d, c = first_sojourns(r, "anagen")
    assert c.mean() > 0.3
    at = np.array([2.0, 4.0, 6.0, 9.0, 11.5])
    km, se = kaplan_meier(d, c, at)
    truth = lognormal_dist(*R2_ANAGEN).sf(at)
    assert np.all(np.abs(km - truth) < 3 * se), (km, truth, se)


# -- competing hazards --------------------------------------------------------------------
def test_competing_constant_hazards() -> None:
    """A -> B at rate r1 and A -> C at r2: P(B) = r1 / (r1 + r2); time in A ~ Exp(r1 + r2)."""
    n, r1, r2 = 20_000, 0.3, 0.1
    model = build_unit_model(
        "Competing",
        ["A", "B", "C"],
        [constant("to_b", "A", "B", Q(r1, "1/day")), constant("to_c", "A", "C", Q(r2, "1/day"))],
        units=n,
        initial_state="A",
    )
    r = run(model, t_end=200, interval=10, unit="day", record_sojourns=True)
    b = r.final("Units.B")
    p = r1 / (r1 + r2)
    assert abs(b / n - p) < 3 * math.sqrt(p * (1 - p) / n)
    d, c = first_sojourns(r, "A")
    assert not c.any()
    assert stats.kstest(d, stats.expon(scale=1 / (r1 + r2)).cdf).pvalue > ALPHA


def test_competing_lognormal_and_constant() -> None:
    """Root-finding path: A leaves by a log-normal clock or a constant hazard, whichever
    fires first. P(log-normal wins) = int f_L(t) exp(-r t) dt."""
    n, rate = 10_000, 0.05
    model = build_unit_model(
        "Race",
        ["A", "B", "C"],
        [
            lognormal("clock", "A", "B", Q(10, "day"), Q(4, "day")),
            constant("accident", "A", "C", Q(rate, "1/day")),
        ],
        units=n,
        initial_state="A",
    )
    r = run(model, t_end=400, interval=20, unit="day", record_sojourns=True)
    dist = lognormal_dist(10, 4)
    p_clock = integrate.quad(lambda t: dist.pdf(t) * math.exp(-rate * t), 0, np.inf)[0]
    assert abs(r.final("Units.B") / n - p_clock) < 3 * math.sqrt(p_clock * (1 - p_clock) / n)
    d, _ = first_sojourns(r, "A")
    cdf = lambda t: 1 - dist.sf(t) * np.exp(-rate * np.asarray(t))  # noqa: E731
    assert stats.kstest(d, cdf).pvalue > ALPHA
    assert r.metadata["solver_statistics"]["root_solves"] > 0


# -- hazard multiplier ---------------------------------------------------------------------
def test_multiplier_change_keeps_accumulated_hazard() -> None:
    """From day 5 on, the exit hazard is tripled. A unit that entered at 0 survives to
    age a with probability exp(-H(a)) before day 5 and exp(-H(5) - 3 (H(a) - H(5)))
    after: the change does not reset age or the hazard already accumulated."""
    n, tau, k = 20_000, 5.0, 3.0
    model = build_unit_model(
        "Multiplier",
        ["A", "B"],
        [lognormal("exit", "A", "B", Q(8, "day"), Q(3, "day"))],
        units=n,
        initial_state="A",
    )
    iv = Intervention(
        time=Q(tau, "day"),
        target="exit.hazard_multiplier",
        operation=InterventionOperation.SET,
        value=Q(k, "1"),
    )
    r = run(model, t_end=60, interval=1, unit="day", interventions=(iv,), record_sojourns=True)
    dist = lognormal_dist(8, 3)

    def cdf(a: np.ndarray) -> np.ndarray:
        a = np.asarray(a, dtype=float)
        h = -dist.logsf(a)
        h_tau = -dist.logsf(tau)
        total = np.where(a <= tau, h, h_tau + k * (h - h_tau))
        return 1 - np.exp(-total)

    d, c = first_sojourns(r, "A")
    assert not c.any()
    assert stats.kstest(d, cdf).pvalue > ALPHA


def test_sustained_multiplier_shortens_only_while_active() -> None:
    """Between day 4 and day 6 the hazard is x5; outside, the base hazard applies."""
    n = 20_000
    model = build_unit_model(
        "Window",
        ["A", "B"],
        [lognormal("exit", "A", "B", Q(8, "day"), Q(3, "day"))],
        units=n,
        initial_state="A",
    )
    iv = Intervention(
        time=Q(4, "day"),
        until=Q(6, "day"),
        target="exit.hazard_multiplier",
        operation=InterventionOperation.SET,
        value=Q(5, "1"),
    )
    r = run(model, t_end=60, interval=1, unit="day", interventions=(iv,), record_sojourns=True)
    dist = lognormal_dist(8, 3)

    def cdf(a: np.ndarray) -> np.ndarray:
        h = -dist.logsf(np.asarray(a, dtype=float))
        h4, h6 = -dist.logsf(4.0), -dist.logsf(6.0)
        total = np.where(
            a <= 4, h, np.where(a <= 6, h4 + 5 * (h - h4), h4 + 5 * (h6 - h4) + h - h6)
        )
        return 1 - np.exp(-total)

    d, _ = first_sojourns(r, "A")
    assert stats.kstest(d, cdf).pvalue > ALPHA
    kinds = [e["kind"] for e in r.metadata["events"]]
    assert kinds == ["intervention", "intervention_end"]
    assert [e["after_si"] for e in r.metadata["events"]] == [5.0, 1.0]


# -- persistent history and bookkeeping ------------------------------------------------
def test_shedding_history_per_follicle_is_consistent() -> None:
    model = build_hair_cycle(follicles=2000)
    r = run(model, t_end=48, interval=1, record_sojourns=True, snapshot_every=12)
    a = r.agents
    assert a is not None
    last = a.snapshots["time"] == a.snapshot_times[-1]
    per_unit = a.snapshots["shedding"][last]
    s = a.lineage
    shed = np.bincount(
        s["unit_id"][(s["state"] == "telogen") & (s["censored"] == 0)], minlength=2000
    )
    assert np.array_equal(per_unit, shed)
    assert per_unit.sum() == r.final("Scalp follicles.shedding (cumulative)")
    assert a.snapshot_times.tolist() == [0.0, 12.0, 24.0, 36.0, 48.0]
    phases = a.snapshots["phase"][last]
    assert np.array_equal([int(np.sum(phases == p)) for p in PHASES], r.values[-1, :4].astype(int))


# -- determinism, checkpoints, D3 -------------------------------------------------------
def test_same_seed_same_hash_and_resume_bit_identical() -> None:
    model = build_telogen_effluvium(follicles=3000)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=1500,
        observation_interval=0.5,
        time_unit="day",
        snapshot_every=500,
        record_sojourns=True,
    )
    ivs = (trigger(Q(400.25, "day")), trigger(Q(1100, "day"), days=50))
    checkpoints: list[Checkpoint] = []
    full = create_simulation(compiled, cfg, seed=9, interventions=ivs).run(
        checkpoint_every=1, on_checkpoint=checkpoints.append
    )
    again = create_simulation(compiled, cfg, seed=9, interventions=ivs).run()
    other = create_simulation(compiled, cfg, seed=10, interventions=ivs).run()
    assert full.data_hash() == again.data_hash() != other.data_hash()
    times = [ck.state.simulation_time / 86400 for ck in checkpoints]
    assert 1100.0 in times  # taken while the second trigger is active
    for ck in checkpoints:
        restored = Checkpoint.from_dict(json.loads(json.dumps(ck.to_dict())))
        resumed = create_simulation(compiled, cfg, seed=9, interventions=ivs).run(resume=restored)
        assert resumed.data_hash() == full.data_hash(), ck.state.simulation_time


def _window(start: float, end: float, value: float) -> Intervention:
    return Intervention(
        time=Q(start, "day"),
        until=Q(end, "day"),
        target="anagen_exit.hazard_multiplier",
        operation=InterventionOperation.SET,
        value=Q(value, "1"),
    )


def test_overlapping_sustained_interventions_are_rejected() -> None:
    compiled = compile_for(
        build_hair_cycle(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=30, observation_interval=1, time_unit="day"
    )
    sim = create_simulation(
        compiled, cfg, seed=1, interventions=(_window(1, 10, 2), _window(5, 20, 3))
    )
    r = sim.run()
    assert r.status is SimulationStatus.FAILED
    assert any(i.code == "intervention.overlap" for i in r.validation.issues)


def test_abutting_windows_and_permanent_change_compose() -> None:
    """[1, 5) x2 then [5, 9) x3 abut (no overlap); a permanent change at day 7 sets the
    base the active window is applied to, and the value after the windows."""
    compiled = compile_for(
        build_hair_cycle(follicles=10), default_registry(), Representation.UNIT_POPULATION
    )
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=12, observation_interval=1, time_unit="day"
    )
    permanent = Intervention(
        time=Q(7, "day"),
        target="anagen_exit.hazard_multiplier",
        operation=InterventionOperation.SET,
        value=Q(0.5, "1"),
    )
    add_window = Intervention(
        time=Q(5, "day"),
        until=Q(9, "day"),
        target="anagen_exit.hazard_multiplier",
        operation=InterventionOperation.MULTIPLY,
        value=Q(3, "1"),
    )
    r = create_simulation(
        compiled, cfg, seed=1, interventions=(add_window, _window(1, 5, 2), permanent)
    ).run()
    assert r.status is SimulationStatus.COMPLETED, r.validation.issues
    log = [(e["time_s"] / 86400, e["kind"], e["after_si"]) for e in r.metadata["events"]]
    assert log == [
        (1.0, "intervention", 2.0),
        (5.0, "intervention", 3.0),  # start applied before end (D3)
        (5.0, "intervention_end", 3.0),
        (7.0, "intervention", 1.5),  # new base 0.5, window x3 still active
        (9.0, "intervention_end", 0.5),
    ]
