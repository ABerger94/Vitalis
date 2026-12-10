"""Robustness of a predicted effect under parameter uncertainty and seed.

A candidate's *effect* is the change in an observable from baseline. Robustness asks how
stable that effect is when the parameters are drawn from their uncertainty and the seed
varies: a large mean effect that flips sign across the uncertainty, or whose spread swamps
its mean, is fragile and must not be ranked as if it were solid (see ``ranking.py``).
"""

from __future__ import annotations

from collections.abc import Callable, Mapping

import numpy as np
from pydantic import BaseModel

from vitalis.discovery.uncertainty import ParameterDistribution

Predict = Callable[[Mapping[str, float]], Mapping[str, float]]


class RobustnessResult(BaseModel):
    observable: str
    mean_effect: float
    sd_effect: float
    #: fraction of samples whose effect has the same sign as the mean effect
    sign_stability: float
    #: sd / |mean| (inf when the mean is zero); large => fragile
    coefficient_of_variation: float
    fragile: bool
    samples: int

    def summary(self) -> str:
        tag = "FRAGILE" if self.fragile else "stable"
        return (
            f"{self.observable}: effect {self.mean_effect:+g} ± {self.sd_effect:g} "
            f"(sign stable {self.sign_stability:.0%}) [{tag}]"
        )


def robustness_from_samples(
    observable: str,
    baseline_samples: np.ndarray,
    perturbed_samples: np.ndarray,
    *,
    sign_threshold: float = 0.9,
    cv_threshold: float = 1.0,
) -> RobustnessResult:
    """Classify an effect from paired baseline/perturbed observable samples. Fragile when
    the sign is not stable above ``sign_threshold`` or the coefficient of variation exceeds
    ``cv_threshold``."""
    base = np.asarray(baseline_samples, dtype=float)
    pert = np.asarray(perturbed_samples, dtype=float)
    if base.shape != pert.shape or base.ndim != 1 or base.size == 0:
        raise ValueError("baseline and perturbed must be equal-length 1-D arrays")
    effect = pert - base
    mean = float(np.mean(effect))
    sd = float(np.std(effect, ddof=1)) if effect.size > 1 else 0.0
    if mean == 0:
        sign_stability = 0.0 if np.any(effect != 0) else 1.0
        cv = float("inf") if sd > 0 else 0.0
    else:
        sign_stability = float(np.mean(np.sign(effect) == np.sign(mean)))
        cv = sd / abs(mean)
    fragile = sign_stability < sign_threshold or cv > cv_threshold
    return RobustnessResult(
        observable=observable,
        mean_effect=mean,
        sd_effect=sd,
        sign_stability=sign_stability,
        coefficient_of_variation=cv,
        fragile=fragile,
        samples=int(effect.size),
    )


def robustness(
    predict: Predict,
    baseline_point: Mapping[str, float],
    perturbed_point: Mapping[str, float],
    distributions: Mapping[str, ParameterDistribution],
    observable: str,
    *,
    samples: int = 200,
    seed: int = 0,
    **thresholds: float,
) -> RobustnessResult:
    """Draw shared parameter noise, apply it to both the baseline and the perturbed point
    (common random numbers), and classify the effect's robustness for one observable."""
    names = list(distributions)
    rng = np.random.default_rng(seed)
    noise = {n: distributions[n].sample(rng, samples) for n in names}
    base_vals = np.empty(samples)
    pert_vals = np.empty(samples)
    for i in range(samples):
        shared = {n: float(noise[n][i]) for n in names}
        base_vals[i] = float(predict({**dict(baseline_point), **shared})[observable])
        pert_vals[i] = float(predict({**dict(perturbed_point), **shared})[observable])
    return robustness_from_samples(observable, base_vals, pert_vals, **thresholds)


__all__ = ["Predict", "RobustnessResult", "robustness", "robustness_from_samples"]
