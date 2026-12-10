"""Intervention-combination analysis: additivity, synergy, antagonism.

Given the baseline value of an observable, the value under each single intervention, and
the value under the combination, the expected-additive combination effect is the sum of
the single effects (deltas from baseline). The observed combination effect is compared
with that expectation and classified, per observable, with a tolerance band.

"Synergy" and "antagonism" here are **model** statements about how perturbations combine
in this model, never clinical claims.
"""

from __future__ import annotations

from collections.abc import Mapping
from enum import StrEnum

from pydantic import BaseModel


class Interaction(StrEnum):
    ADDITIVE = "additive"
    SYNERGY = "synergy"  # combined effect exceeds the sum of singles (same direction)
    ANTAGONISM = "antagonism"  # combined effect falls short of the sum of singles
    SUB_ADDITIVE = "sub_additive"  # same as antagonism but still same direction as singles


class CombinationEffect(BaseModel):
    observable: str
    baseline: float
    single_effects: dict[str, float]  # name -> delta from baseline
    expected_additive: float
    observed: float  # delta from baseline under the combination
    interaction: Interaction
    #: observed - expected_additive, the interaction magnitude
    excess: float


def classify_combination(
    observable: str,
    baseline: float,
    single_values: Mapping[str, float],
    combination_value: float,
    *,
    direction: str = "decrease",
    tolerance: float = 0.05,
) -> CombinationEffect:
    """Classify how the singles combine for one observable.

    ``direction`` is the intended direction of a beneficial effect for this observable
    ("decrease" for a loss observable, "increase" for a regrowth observable); it only sets
    the sign convention for synergy vs antagonism. ``tolerance`` is the relative band (of
    the expected additive magnitude) within which the combination counts as additive.
    """
    singles = {n: float(v) - baseline for n, v in single_values.items()}
    expected = float(sum(singles.values()))
    observed = float(combination_value) - baseline
    excess = observed - expected
    band = tolerance * (abs(expected) if expected != 0 else 1.0)
    # Orient so that "more effect" is positive regardless of the observable's direction.
    sign = -1.0 if direction == "decrease" else 1.0
    oriented_excess = sign * excess
    if abs(excess) <= band:
        interaction = Interaction.ADDITIVE
    elif oriented_excess > 0:
        interaction = Interaction.SYNERGY
    else:
        # fell short of additive; sub-additive if still same direction as the singles
        same_dir = (sign * observed) > 0 and (sign * expected) > 0
        interaction = Interaction.SUB_ADDITIVE if same_dir else Interaction.ANTAGONISM
    return CombinationEffect(
        observable=observable,
        baseline=float(baseline),
        single_effects=singles,
        expected_additive=expected,
        observed=observed,
        interaction=interaction,
        excess=excess,
    )


__all__ = ["CombinationEffect", "Interaction", "classify_combination"]
