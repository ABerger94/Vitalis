"""Sprint A2 validation run: healthy baseline and telogen-effluvium lag.

Prints a Markdown section with every number used in
docs/research/alopecia/a2-validation-report.md. Deterministic (fixed seeds):

    python scripts/a2_validation.py > /tmp/a2.md

Simulation output only. Nothing here is a clinical prediction.
"""

from __future__ import annotations

import math
import statistics

import numpy as np

from vitalis.biology.hair.cycle import (
    CATAGEN_ASSUMED,
    R2_ANAGEN,
    R2_CATAGEN_TELOGEN,
    R2_LATENCY,
    build_hair_cycle,
    telogen_moments,
)
from vitalis.biology.hair.telogen_effluvium import (
    TRIGGER_DAYS,
    TRIGGER_MULTIPLIER,
    build_telogen_effluvium,
    shedding_response,
    trigger,
)
from vitalis.discovery.metrics import Observable
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

MONTH_DAYS = 365.25 / 12
PHASES = ("anagen", "catagen", "telogen", "latency")


def healthy(n: int = 100_000) -> None:
    model = build_hair_cycle(follicles=n)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=120, observation_interval=1, time_unit="month"
    )
    r = create_simulation(compiled, cfg, seed=20261209).run()
    means = [R2_ANAGEN[0], CATAGEN_ASSUMED[0], telogen_moments()[0], R2_LATENCY[0]]
    oracle = [m / sum(means) for m in means]
    final = r.values[-1, :4] / n
    print(f"### Healthy baseline ({n} follicles, 10 years, seed 20261209)\n")
    print("| Phase | Renewal oracle | Simulated at 10 y | 3 SE |")
    print("|---|---|---|---|")
    for p, o, f in zip(PHASES, oracle, final, strict=True):
        print(f"| {p} | {o:.4f} | {f:.4f} | {3 * math.sqrt(o * (1 - o) / n):.4f} |")
    rate = Observable.parse("rate:Scalp follicles.shedding (cumulative)").evaluate(r) / n
    print(
        f"\nShedding: {rate:.5f} per follicle per month simulated; renewal oracle "
        f"{1 / sum(means):.5f} (1 / mean cycle length of {sum(means):.2f} months)."
    )
    ct = final[1] + final[2]
    visible = ct / (final[0] + final[1] + final[2])
    print(
        f"\n**T1 (held-out).** Non-growing (catagen + telogen) share: {ct:.1%} of follicles, "
        f"{visible:.1%} of follicles holding a hair (latency excluded). T1: 17.8 ± 2.8 %. "
        f"Difference from the hair-holding share: {(0.178 - visible) / 0.028:.1f} T1 SDs.\n"
    )


def effluvium(replicates: int = 10, n: int = 20_000) -> None:
    model = build_telogen_effluvium(follicles=n)
    compiled = compile_for(model, default_registry(), Representation.UNIT_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS, t_end=1095, observation_interval=1, time_unit="day"
    )
    onset = Q(365, "day")
    rows = []
    for rep in range(replicates):
        r = create_simulation(compiled, cfg, seed=7000 + rep, interventions=[trigger(onset)]).run()
        resp = shedding_response(r, onset, window_days=365)
        back = Observable.parse("return_to(0.1):Scalp follicles.anagen").evaluate(r)
        rows.append((resp, back - 365))
    print(
        f"### Telogen effluvium ({replicates} replicates x {n} follicles; trigger "
        f"x{TRIGGER_MULTIPLIER:g} on anagen exit for {TRIGGER_DAYS:g} days at day 365; "
        "daily observations; seeds 7000-7009)\n"
    )

    def summary(values: list[float]) -> str:
        m = statistics.fmean(values)
        se = statistics.stdev(values) / math.sqrt(len(values))
        return f"{m:.1f} ± {se:.1f}"

    excess = [100 * r.excess_fraction for r, _ in rows]
    print("| Measure (days from trigger onset unless stated) | Mean ± SE over replicates |")
    print("|---|---|")
    print(f"| Excess shedding (% of follicles, first year) | {summary(excess)} |")
    print(
        "| Onset: first day excess > 3 Poisson SE "
        f"| {summary([r.onset_lag_days for r, _ in rows])} |"
    )
    print(f"| Peak shedding day | {summary([r.peak_lag_days for r, _ in rows])} |")
    print(
        "| Excess-weighted mean lag over the excess episode "
        f"| {summary([r.mean_lag_days for r, _ in rows])} |"
    )
    print(
        "| Same, positive excess only over 365 days (first definition; biased up by "
        f"clipped noise) | {summary([r.clipped_mean_lag_days for r, _ in rows])} |"
    )
    print(
        "| Anagen count back within 10 % of its largest deficit "
        f"| {summary([b for _, b in rows])} |"
    )
    ct = R2_CATAGEN_TELOGEN[0] * MONTH_DAYS
    print(
        f"\nPrediction before TE data: catagen + telogen mean {R2_CATAGEN_TELOGEN[0]} months "
        f"= {ct:.1f} days (R2), plus the time to leave anagen within the "
        f"{TRIGGER_DAYS:g}-day trigger.\n"
    )
    mean_lag = statistics.fmean(r.mean_lag_days for r, _ in rows)
    print("| Target | Value | End point | Model measure | Model | Difference |")
    print("|---|---|---|---|---|---|")
    for name, value, spread, end in (
        ("H1", 68.4, None, "hair loss at monthly evaluation"),
        ("H2", 64.8, 25.6, "hair-loss complaint"),
        ("H3", 133.5, 5.8, "hair-loss complaint (other causes)"),
    ):
        diff = mean_lag - value
        extra = f" ({diff / spread:+.1f} target SD)" if spread else ""
        shown = f"{value} ± {spread}" if spread else f"{value}"
        print(
            f"| {name} | {shown} d | {end} | excess-weighted mean lag (episode) "
            f"| {mean_lag:.1f} d | {diff:+.1f} d{extra} |"
        )
    print(
        f"\nSD of replicate mean lags: {np.std([r.mean_lag_days for r, _ in rows], ddof=1):.2f} d"
    )


if __name__ == "__main__":
    healthy()
    effluvium()
