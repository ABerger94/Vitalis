"""Representation levels for molecular state (Adaptive Fidelity, manual selection).

Representations are selected by the user only. Every simulation records the
representation it used; nothing switches representation automatically.
"""

from __future__ import annotations

from enum import StrEnum

from vitalis.domain.units import DIMENSIONLESS, Dimensions, Unit


class Representation(StrEnum):
    #: Continuous concentrations (amount or count per volume), deterministic rate laws.
    CONCENTRATION = "continuous_concentration"
    #: Discrete molecule counts, stochastic reaction events.
    COUNT = "discrete_count"
    #: Individual cells (agents) with continuous intracellular concentrations, sharing a
    #: well-mixed environment; cells grow, divide and die as discrete events.
    CELL_POPULATION = "cell_population"
    #: Individual structural units (e.g. hair follicles), each in one of a set of named
    #: states, moving between states as discrete stochastic events with age-dependent
    #: hazards. Units do not interact.
    UNIT_POPULATION = "unit_population"


_CONC_AMOUNT: Dimensions = (1, -3, 0, 0, 0, 0)
_CONC_COUNT: Dimensions = (0, -3, 0, 0, 1, 0)
_COUNT: Dimensions = (0, 0, 0, 0, 1, 0)
_TIME: Dimensions = (0, 0, 1, 0, 0, 0)
_LENGTH: Dimensions = (0, 1, 0, 0, 0, 0)


def accepts_state_unit(representation: Representation, unit: Unit) -> bool:
    """Whether a state variable in ``unit`` is valid for ``representation``.

    Unit populations carry no molecular state: their continuous variables are times,
    lengths or dimensionless quantities of each unit."""
    if representation is Representation.UNIT_POPULATION:
        return unit.dimensions in (_TIME, _LENGTH, DIMENSIONLESS)
    if representation in (Representation.CONCENTRATION, Representation.CELL_POPULATION):
        return unit.dimensions in (_CONC_AMOUNT, _CONC_COUNT)
    return unit.dimensions in (_COUNT, DIMENSIONLESS)
