"""Model comparison: the same observables across named models / variants.

Runs no simulations itself — it takes already-computed observable dicts (from
:class:`~vitalis.discovery.evaluator.ModelEvaluator` or an experiment) and tabulates the
value of each observable per model and the pairwise differences, so two model versions or
two disease variants can be compared on a common footing.
"""

from __future__ import annotations

from collections.abc import Mapping

from pydantic import BaseModel


class ObservableComparison(BaseModel):
    observable: str
    values: dict[str, float]  # model name -> value
    spread: float  # max - min across models


class ModelComparisonReport(BaseModel):
    models: list[str]
    observables: list[ObservableComparison]

    def difference(self, observable: str, a: str, b: str) -> float:
        for o in self.observables:
            if o.observable == observable:
                return o.values[a] - o.values[b]
        raise KeyError(observable)


def compare_models(
    evaluations: Mapping[str, Mapping[str, float]], observables: list[str]
) -> ModelComparisonReport:
    """Tabulate ``observables`` across the named ``evaluations`` (model name -> {obs:
    value}). Every model must have every observable."""
    models = list(evaluations)
    if len(models) < 2:
        raise ValueError("model comparison needs at least two models")
    rows = []
    for obs in observables:
        values = {}
        for m in models:
            if obs not in evaluations[m]:
                raise KeyError(f"model '{m}' missing observable '{obs}'")
            values[m] = float(evaluations[m][obs])
        rows.append(
            ObservableComparison(
                observable=obs,
                values=values,
                spread=max(values.values()) - min(values.values()),
            )
        )
    return ModelComparisonReport(models=models, observables=rows)


__all__ = ["ModelComparisonReport", "ObservableComparison", "compare_models"]
