"""Candidate ranking (plan §5): several criteria weighed together, reported individually.

Each candidate carries its predicted effect(s), the uncertainty / robustness of the
primary effect, an evidence-quality tier, and its adverse (off-target) observables. The
rules, enforced here:

* **No single composite success score as the only output.** The report keeps every
  observable and every criterion separate; a convenience ``composite`` may be computed but
  never stands alone.
* **A large predicted effect from a poorly supported model must not outrank a smaller,
  robust result without an explicit written explanation.** When the raw effect order would
  place a less-supported, larger-effect candidate above a better-supported, smaller-effect
  one, the ranker records a mandatory written explanation naming the evidence and
  robustness gap. The recommended order puts the solidly-supported candidate first; the
  explanation says why.
"""

from __future__ import annotations

import math
from enum import IntEnum

from pydantic import BaseModel, Field


class EvidenceQuality(IntEnum):
    """Ordinal quality tier (higher is better). Derived from the A7 evidence classes and
    whether magnitudes are assumptions."""

    ASSUMPTION = 0
    WEAK = 1
    MODERATE = 2
    STRONG = 3


class Candidate(BaseModel):
    name: str
    setpoint_reading: str | None = None
    #: Every observable's predicted effect (signed change from baseline), kept individually.
    effects: dict[str, float]
    #: The observable whose effect size drives ranking.
    primary_observable: str
    #: Magnitude of the primary effect, oriented so larger = more desirable.
    primary_effect: float
    #: Standard error / spread of the primary effect (>= 0).
    uncertainty: float = Field(ge=0.0)
    #: From a robustness analysis: a fragile effect cannot rank as if solid.
    fragile: bool = False
    evidence_quality: EvidenceQuality = EvidenceQuality.ASSUMPTION
    #: Off-target / adverse observables, reported alongside, never netted into the effect.
    adverse: dict[str, float] = Field(default_factory=dict)


class RankedRow(BaseModel):
    rank: int
    name: str
    primary_effect: float
    uncertainty: float
    fragile: bool
    evidence_quality: EvidenceQuality
    effects: dict[str, float]
    adverse: dict[str, float]
    note: str | None = None


class RankingReport(BaseModel):
    primary_observable: str
    rows: list[RankedRow]
    #: A one-line account of *why the recommended order is what it is*, always present:
    #: it names whether any inversions had to be repaired, so a reader is never left to
    #: infer the rationale. The itemised ``explanations`` carry each individual conflict.
    order_rationale: str = ""
    #: Mandatory written explanations for every effect-vs-support conflict.
    explanations: list[str] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)

    def ordered_names(self) -> list[str]:
        return [r.name for r in self.rows]


#: how many combined standard errors two effects must differ by to count as cleanly
#: separated (below this, a larger effect is not statistically distinguishable).
_SEPARATION_K = 2.0


def _should_demote(hi: Candidate, lo: Candidate) -> bool:
    """Should the larger-effect candidate ``hi`` be ranked *below* the smaller-effect
    ``lo``? Only when ``lo`` is better supported on a criterion that matters:

    * ``hi`` is fragile and ``lo`` is not; or
    * ``hi`` has a strictly weaker evidence tier than ``lo``; or
    * the two effects are **not** cleanly separated (their gap is within
      ``_SEPARATION_K`` combined standard errors) and ``lo`` is the less uncertain.

    A clearly larger effect from an equally- or better-supported, non-fragile candidate
    keeps its rank — the rule demotes *poorly supported or statistically indistinct*
    larger effects, not every larger effect.
    """
    if hi.fragile and not lo.fragile:
        return True
    if hi.evidence_quality < lo.evidence_quality:
        return True
    gap = hi.primary_effect - lo.primary_effect
    # Combined standard error of the difference of two means (errors in quadrature), so the
    # "not separated" band is ~K sigma of the actual gap, not the far wider sum of SEs.
    combined_se = math.hypot(hi.uncertainty, lo.uncertainty)
    not_separated = gap <= _SEPARATION_K * combined_se
    return (
        not_separated
        and lo.uncertainty < hi.uncertainty
        and hi.evidence_quality == lo.evidence_quality
    )


def rank_candidates(candidates: list[Candidate]) -> RankingReport:
    """Rank by primary effect, but never let a less-supported larger-effect candidate
    outrank a better-supported smaller-effect one without a written explanation; the
    recommended order repairs such inversions and records why."""
    if not candidates:
        raise ValueError("need at least one candidate")
    primaries = {c.primary_observable for c in candidates}
    if len(primaries) != 1:
        raise ValueError(f"candidates must share one primary observable, got {primaries}")

    # Start from the effect-only order (desc by primary effect).
    by_effect = sorted(candidates, key=lambda c: -c.primary_effect)
    explanations: list[str] = []

    # Repair inversions: if a later (smaller-effect) candidate is better supported than an
    # earlier (larger-effect) one, the larger-effect one may not outrank it silently.
    ordered = list(by_effect)
    changed = True
    while changed:
        changed = False
        for i in range(len(ordered) - 1):
            hi, lo = ordered[i], ordered[i + 1]
            if lo.primary_effect < hi.primary_effect and _should_demote(hi, lo):
                explanations.append(
                    f"'{lo.name}' is ranked above '{hi.name}' despite a smaller predicted "
                    f"effect ({lo.primary_effect:+g} vs {hi.primary_effect:+g}): "
                    f"'{hi.name}' is less robust / weaker-supported ("
                    f"{'fragile, ' if hi.fragile else ''}evidence "
                    f"{hi.evidence_quality.name.lower()}, uncertainty {hi.uncertainty:g}) "
                    f"while '{lo.name}' is "
                    f"{'not fragile, ' if not lo.fragile else ''}evidence "
                    f"{lo.evidence_quality.name.lower()}, uncertainty {lo.uncertainty:g}. "
                    "A large effect from a poorly supported model does not outrank a smaller "
                    "robust one (plan §5)."
                )
                ordered[i], ordered[i + 1] = lo, hi
                changed = True
    # De-duplicate explanations while keeping order.
    seen: set[str] = set()
    unique_expl: list[str] = []
    for e in explanations:
        if e not in seen:
            seen.add(e)
            unique_expl.append(e)

    rows = [
        RankedRow(
            rank=i + 1,
            name=c.name,
            primary_effect=c.primary_effect,
            uncertainty=c.uncertainty,
            fragile=c.fragile,
            evidence_quality=c.evidence_quality,
            effects=dict(c.effects),
            adverse=dict(c.adverse),
            note=("fragile under uncertainty" if c.fragile else None),
        )
        for i, c in enumerate(ordered)
    ]
    notes = [
        "criteria reported individually; there is no single composite success score",
        "a candidate's adverse observables are listed, never netted into its effect",
    ]
    if unique_expl:
        order_rationale = (
            f"recommended order departs from pure predicted-effect order; "
            f"{len(unique_expl)} demotion(s) recorded below, each because a smaller-effect "
            "candidate is better supported or more robust (plan §5)."
        )
    else:
        order_rationale = (
            "recommended order follows predicted effect: no smaller-effect candidate was "
            "better supported or more robust than a larger-effect one, so no demotion was "
            "needed. Effect, uncertainty, evidence quality and adverse observables are still "
            "reported per candidate rather than as one composite score."
        )
    return RankingReport(
        primary_observable=next(iter(primaries)),
        rows=rows,
        order_rationale=order_rationale,
        explanations=unique_expl,
        notes=notes,
    )


__all__ = ["Candidate", "EvidenceQuality", "RankedRow", "RankingReport", "rank_candidates"]
