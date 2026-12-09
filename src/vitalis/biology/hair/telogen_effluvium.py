"""Telogen effluvium: a transient trigger on the healthy follicle cycle (Sprint A2).

The trigger raises the hazard of the anagen -> catagen transition for a limited time (a
sustained intervention on ``anagen_exit.hazard_multiplier`` with ``until``). Shedding is
not forced: follicles pushed out of anagen pass through catagen and telogen at their
calibrated durations, so any delay between trigger and shedding comes from the healthy
model (R2's catagen + telogen interval, mean 1.79 months).

The trigger's strength and duration are ASSUMPTIONS: no primary human source gives the
fraction of anagen follicles a given insult moves into catagen, or for how long. They
set the size of the response, not its timing, which is what the held-out targets
(H1-H3 in validation-targets.md) test.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.domain.model import ModelDefinition
from vitalis.domain.units import Q, Quantity, parse_unit
from vitalis.simulation.events import Intervention, InterventionOperation
from vitalis.simulation.results import SimulationResult

TRIGGER_TARGET = "anagen_exit.hazard_multiplier"
#: ASSUMPTION: the anagen-exit hazard is multiplied by this while the trigger lasts.
TRIGGER_MULTIPLIER = 30.0
#: ASSUMPTION: the trigger lasts this many days (e.g. an acute febrile illness).
TRIGGER_DAYS = 7.0

TRIGGER_ASSUMPTIONS: tuple[str, ...] = (
    f"The trigger multiplies the anagen -> catagen hazard by {TRIGGER_MULTIPLIER:g} for "
    f"{TRIGGER_DAYS:g} days; strength and duration are not taken from data and set the "
    "size of the response, not its timing.",
    "The trigger acts on anagen exit only; it does not change catagen, telogen or latency "
    "durations.",
)


def build_telogen_effluvium(*, follicles: int = 10_000) -> ModelDefinition:
    """The healthy cycle, named for the telogen-effluvium experiment (the trigger itself is
    an intervention: see :func:`trigger`)."""
    model = build_hair_cycle(follicles=follicles, name="Human scalp telogen effluvium")
    model.assumptions.extend(TRIGGER_ASSUMPTIONS)
    return model


def trigger(
    start: Quantity | None = None,
    *,
    days: float = TRIGGER_DAYS,
    multiplier: float = TRIGGER_MULTIPLIER,
) -> Intervention:
    """A transient trigger starting at ``start`` (default: 12 months)."""
    start = start if start is not None else Q(12, "month")
    start_days = start.to_si() / 86400.0
    return Intervention(
        time=start,
        target=TRIGGER_TARGET,
        operation=InterventionOperation.SET,
        value=Q(multiplier, "1"),
        until=Q(start_days + days, "day"),
        label=f"telogen-effluvium trigger: anagen exit hazard x{multiplier:g} for {days:g} d",
    )


@dataclass(frozen=True)
class SheddingResponse:
    """Timing of the excess shedding after a trigger (days from trigger onset)."""

    baseline_rate: float  # sheddings per follicle per day before the trigger
    excess_fraction: float  # excess sheddings per follicle over the window
    mean_lag_days: float  # excess-weighted mean lag over the excess episode (unclipped)
    clipped_mean_lag_days: float  # same, weighting only positive excess over the window
    peak_lag_days: float  # midpoint of the interval with the highest shedding rate
    onset_lag_days: float  # first interval end where the excess exceeds 3 SE of baseline


def shedding_response(
    result: SimulationResult,
    trigger_time: Quantity,
    *,
    window_days: float = 365.0,
    variable: str = "Scalp follicles.shedding (cumulative)",
) -> SheddingResponse:
    """Measure the delayed shedding response from a unit-population result.

    The baseline rate is the mean rate over the observations before the trigger. Excess
    shedding in each later interval is its count minus the baseline expectation.
    """
    day = 86400.0
    tf = parse_unit(result.time_unit).factor
    t_days = result.times * tf / day
    t0 = trigger_time.to_si() / day
    cum = result.series(variable)
    n = float(result.metadata["unit_population"]["initial_units"])
    before = t_days <= t0 + 1e-9
    if before.sum() < 2:
        raise ValueError("need at least two observations before the trigger")
    tb = t_days[before]
    base_count = cum[before][-1] - cum[before][0]
    base = base_count / (tb[-1] - tb[0])
    after = (t_days >= t0 - 1e-9) & (t_days <= t0 + window_days + 1e-9)
    ta, ca = t_days[after], cum[after]
    dt = np.diff(ta)
    counts = np.diff(ca)
    excess = counts - base * dt
    mid = (ta[1:] + ta[:-1]) / 2 - t0
    # The excess episode ends where cumulative excess peaks: after it, net excess is not
    # positive. Weighting by the unclipped excess inside it avoids the upward bias that
    # clipping Poisson noise to zero adds far from the peak.
    episode = slice(0, int(np.argmax(np.cumsum(excess))) + 1)
    total = float(excess[episode].sum())
    mean_lag = float((excess[episode] * mid[episode]).sum() / total) if total > 0 else math.nan
    positive = np.clip(excess, 0, None)
    clipped_total = float(positive.sum())
    clipped = float((positive * mid).sum() / clipped_total) if clipped_total > 0 else math.nan
    rate = counts / dt
    peak = float(mid[int(np.argmax(rate))])
    # Poisson SE of the baseline expectation in one interval
    se = np.sqrt(np.maximum(base * dt, 1e-12))
    over = np.flatnonzero(excess > 3 * se)
    onset = float(ta[1:][over[0]] - t0) if over.size else float("nan")
    return SheddingResponse(
        baseline_rate=base / n,
        excess_fraction=float(excess.sum()) / n,
        mean_lag_days=mean_lag,
        clipped_mean_lag_days=clipped,
        peak_lag_days=peak,
        onset_lag_days=onset,
    )
