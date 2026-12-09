"""Condition comparisons across replicates: summary statistics, effect sizes, Welch tests,
and mean trajectories with uncertainty bands."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from pydantic import BaseModel
from scipy import stats

from vitalis.application.experiments import RunOutcome
from vitalis.discovery.metrics import Observable
from vitalis.simulation.results import SimulationResult


class ConditionSummary(BaseModel):
    condition: str
    n: int
    mean: float
    std: float
    ci95_low: float
    ci95_high: float
    difference_vs_control: float | None = None
    relative_change: float | None = None
    p_value: float | None = None  # Welch's t-test vs control (needs >= 2 replicates each)


class Comparison(BaseModel):
    observable: str
    unit: str
    control: str
    conditions: list[ConditionSummary]

    def table(self) -> str:
        head = f"{'condition':<28} {'n':>3} {'mean':>11} {'95% CI':>25} {'diff':>11} {'p':>8}"
        rows = [f"{self.observable} [{self.unit}]", head]
        for c in self.conditions:
            ci = f"[{c.ci95_low:.4g}, {c.ci95_high:.4g}]"
            diff = "" if c.difference_vs_control is None else f"{c.difference_vs_control:+.4g}"
            p = "" if c.p_value is None or math.isnan(c.p_value) else f"{c.p_value:.3g}"
            rows.append(
                f"{c.condition[:28]:<28} {c.n:>3} {c.mean:>11.4g} {ci:>25} {diff:>11} {p:>8}"
            )
        return "\n".join(rows)


def _summary(name: str, values: np.ndarray) -> ConditionSummary:
    n = len(values)
    mean = float(np.mean(values))
    std = float(np.std(values, ddof=1)) if n > 1 else 0.0
    half = float(stats.t.ppf(0.975, n - 1) * std / math.sqrt(n)) if n > 1 else 0.0
    return ConditionSummary(
        condition=name, n=n, mean=mean, std=std, ci95_low=mean - half, ci95_high=mean + half
    )


def compare_conditions(
    outcomes: Sequence[RunOutcome], observable: str, control: str | None = None
) -> Comparison:
    if not outcomes:
        raise ValueError("no outcomes to compare")
    obs = Observable.parse(observable)
    order: list[str] = []
    values: dict[str, list[float]] = {}
    for o in outcomes:
        if o.record.status != "completed":
            continue
        values.setdefault(o.record.condition, []).append(obs.evaluate(o.result))
        if o.record.condition not in order:
            order.append(o.record.condition)
    if not order:
        raise ValueError("no completed runs to compare")
    control = control or order[0]
    ctrl = np.array(values[control])
    summaries = []
    for name in order:
        v = np.array(values[name])
        s = _summary(name, v)
        if name != control:
            s.difference_vs_control = s.mean - float(ctrl.mean())
            s.relative_change = (
                s.difference_vs_control / float(ctrl.mean()) if ctrl.mean() else None
            )
            if len(v) > 1 and len(ctrl) > 1 and (v.std() > 0 or ctrl.std() > 0):
                s.p_value = float(stats.ttest_ind(v, ctrl, equal_var=False).pvalue)
        summaries.append(s)
    unit = obs.unit(next(o.result for o in outcomes if o.record.status == "completed"))
    return Comparison(observable=str(obs), unit=unit, control=control, conditions=summaries)


def mean_trajectory(
    results: Sequence[SimulationResult], variable: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean and standard deviation of a variable over replicates sharing a time grid."""
    if not results:
        raise ValueError("no results")
    times = results[0].times
    for r in results[1:]:
        if r.times.shape != times.shape or not np.allclose(r.times, times):
            raise ValueError("replicates do not share an observation grid")
    stack = np.vstack([r.series(variable) for r in results])
    std = stack.std(axis=0, ddof=1) if len(results) > 1 else np.zeros_like(times)
    return times, stack.mean(axis=0), std
