"""Active experiment selection: the cheapest experiment that discriminates two hypotheses.

Given candidate experiments, each with the observable gap it is predicted to produce
between two hypotheses, the uncertainty (standard error) of that gap, and a cost, choose
the **cheapest** candidate whose predicted gap is discriminating — i.e. exceeds ``k``
standard errors. If none discriminates, that is reported plainly (run none, or gather more
precision first), never papered over.

This is the protected A8 discovery extension: it ships even if another extension slips.
"""

from __future__ import annotations

from collections.abc import Sequence

from pydantic import BaseModel, Field


class ExperimentCandidate(BaseModel):
    name: str
    #: Predicted gap in the discriminating observable between hypothesis A and B.
    predicted_gap: float
    #: Standard error of that gap (same units). Must be >= 0.
    gap_se: float = Field(ge=0.0)
    #: Relative cost (replicates, horizon, assay burden); any positive scale.
    cost: float = Field(gt=0.0)

    def discriminating(self, k: float) -> bool:
        """True when the predicted gap exceeds ``k`` standard errors (a zero SE with a
        non-zero gap always discriminates)."""
        if self.gap_se == 0:
            return self.predicted_gap != 0
        return abs(self.predicted_gap) >= k * self.gap_se


class SelectionResult(BaseModel):
    chosen: str | None
    k: float
    rationale: str
    ranked: list[ExperimentCandidate]


def select_experiment(
    candidates: Sequence[ExperimentCandidate], *, k: float = 2.0
) -> SelectionResult:
    """Pick the cheapest discriminating candidate (gap >= k*SE). Ties on cost break by the
    larger gap-to-SE ratio. Returns ``chosen=None`` with a rationale when none
    discriminates."""
    if not candidates:
        raise ValueError("need at least one candidate experiment")

    def ratio(c: ExperimentCandidate) -> float:
        return float("inf") if c.gap_se == 0 else abs(c.predicted_gap) / c.gap_se

    discriminating = [c for c in candidates if c.discriminating(k)]
    ranked = sorted(candidates, key=lambda c: (c.cost, -ratio(c)))
    if not discriminating:
        best = max(candidates, key=ratio)
        return SelectionResult(
            chosen=None,
            k=k,
            rationale=(
                f"no candidate discriminates at {k:g} SE; best is '{best.name}' at "
                f"{ratio(best):.2f} SE. Gather more precision (replicates / horizon) or "
                "pick a different observable before running."
            ),
            ranked=ranked,
        )
    chosen = min(discriminating, key=lambda c: (c.cost, -ratio(c)))
    rationale = (
        f"'{chosen.name}' is the cheapest (cost {chosen.cost:g}) candidate whose predicted "
        f"gap {chosen.predicted_gap:+g} exceeds {k:g} SE ({ratio(chosen):.2f} SE); it best "
        "separates the two hypotheses per unit cost."
    )
    return SelectionResult(chosen=chosen.name, k=k, rationale=rationale, ranked=ranked)


__all__ = ["ExperimentCandidate", "SelectionResult", "select_experiment"]
