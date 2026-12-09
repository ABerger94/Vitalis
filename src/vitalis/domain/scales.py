"""Biological scales of organization.

Scales are ordered (molecular < ... < biosphere) so validators can check that, for
example, a ``contains`` relationship never places a cell inside a molecule. The set of
scales is extensible: plugins register new scales with an explicit rank.
"""

from __future__ import annotations

from enum import StrEnum


class BiologicalScale(StrEnum):
    MOLECULAR = "molecular"
    SUBCELLULAR = "subcellular"
    CELLULAR = "cellular"
    TISSUE = "tissue"
    ORGAN = "organ"
    ORGANISM = "organism"
    POPULATION = "population"
    ECOSYSTEM = "ecosystem"
    BIOSPHERE = "biosphere"


class ScaleRegistry:
    """Known scales and their rank (larger rank = higher level of organization)."""

    def __init__(self) -> None:
        self._ranks: dict[str, float] = {
            scale.value: float(rank) for rank, scale in enumerate(BiologicalScale)
        }

    def register(self, name: str, rank: float) -> None:
        if name in self._ranks and self._ranks[name] != rank:
            raise ValueError(f"scale '{name}' is already registered with rank {self._ranks[name]}")
        self._ranks[name] = rank

    def is_known(self, name: str) -> bool:
        return name in self._ranks

    def rank(self, name: str) -> float:
        try:
            return self._ranks[name]
        except KeyError:
            raise KeyError(f"unknown biological scale '{name}'") from None

    def names(self) -> list[str]:
        return sorted(self._ranks, key=self._ranks.__getitem__)


DEFAULT_SCALES = ScaleRegistry()
