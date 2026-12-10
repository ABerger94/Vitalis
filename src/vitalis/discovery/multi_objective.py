"""Multi-objective (Pareto) analysis over candidate observable vectors.

A candidate is dominated when another candidate is at least as good on every objective and
strictly better on one. The non-dominated set is the Pareto front. No objectives are
collapsed into a single score — the front is reported with every objective kept separate.
"""

from __future__ import annotations

from collections.abc import Mapping
from enum import StrEnum

from pydantic import BaseModel, Field


class Direction(StrEnum):
    MINIMIZE = "minimize"
    MAXIMIZE = "maximize"


class ParetoCandidate(BaseModel):
    name: str
    objectives: dict[str, float]
    dominated: bool = False
    dominated_by: list[str] = Field(default_factory=list)


class ParetoReport(BaseModel):
    objectives: dict[str, Direction]
    candidates: list[ParetoCandidate]

    @property
    def front(self) -> list[ParetoCandidate]:
        return [c for c in self.candidates if not c.dominated]


def _at_least_as_good(a: float, b: float, direction: Direction) -> bool:
    return a <= b if direction is Direction.MINIMIZE else a >= b


def _strictly_better(a: float, b: float, direction: Direction) -> bool:
    return a < b if direction is Direction.MINIMIZE else a > b


def _dominates(
    a: Mapping[str, float], b: Mapping[str, float], objectives: Mapping[str, Direction]
) -> bool:
    """Does ``a`` dominate ``b``?"""
    all_as_good = all(_at_least_as_good(a[o], b[o], d) for o, d in objectives.items())
    any_better = any(_strictly_better(a[o], b[o], d) for o, d in objectives.items())
    return all_as_good and any_better


def pareto_front(
    candidates: Mapping[str, Mapping[str, float]], objectives: Mapping[str, Direction]
) -> ParetoReport:
    """Mark dominated candidates and return the report (``.front`` is the non-dominated
    set). Every candidate must score on every objective."""
    if not objectives:
        raise ValueError("need at least one objective")
    names = list(candidates)
    for name, obj in candidates.items():
        missing = [o for o in objectives if o not in obj]
        if missing:
            raise KeyError(f"candidate '{name}' missing objectives {missing}")
    rows: list[ParetoCandidate] = []
    for name in names:
        dominators = [
            other
            for other in names
            if other != name
            and _dominates(candidates[other], candidates[name], objectives)
            and not _dominates(candidates[name], candidates[other], objectives)
        ]
        rows.append(
            ParetoCandidate(
                name=name,
                objectives=dict(candidates[name]),
                dominated=bool(dominators),
                dominated_by=sorted(dominators),
            )
        )
    return ParetoReport(objectives=dict(objectives), candidates=rows)


__all__ = ["Direction", "ParetoCandidate", "ParetoReport", "pareto_front"]
