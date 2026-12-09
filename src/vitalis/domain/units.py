"""Explicit units and dimensional analysis.

Every numeric biological quantity in VITALIS carries a unit. Units are parsed into a
scale factor relative to SI base units and a dimension vector, so that the compiler can
check rate laws for dimensional consistency before any simulation runs.

Supported syntax: unit symbols combined with ``*`` and ``/``, integer exponents with
``^`` (``s^-1``), parentheses and the literal ``1`` (``1/(M*s)``).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from functools import lru_cache

from pydantic import BaseModel, ConfigDict, field_validator, model_validator

#: Order of base dimensions in a dimension vector.
BASE_DIMENSIONS: tuple[str, ...] = ("amount", "length", "time", "mass", "count", "temperature")

Dimensions = tuple[int, int, int, int, int, int]
DIMENSIONLESS: Dimensions = (0, 0, 0, 0, 0, 0)


def _dims(**exponents: int) -> Dimensions:
    vec = [0] * len(BASE_DIMENSIONS)
    for name, exp in exponents.items():
        vec[BASE_DIMENSIONS.index(name)] = exp
    return tuple(vec)  # type: ignore[return-value]


class UnitError(ValueError):
    """Raised for unknown units, malformed expressions or incompatible conversions."""


@dataclass(frozen=True, slots=True)
class Unit:
    """A unit as a multiplicative factor to SI base units and a dimension vector."""

    factor: float
    dimensions: Dimensions
    symbol: str = ""

    def __mul__(self, other: Unit) -> Unit:
        dims = tuple(a + b for a, b in zip(self.dimensions, other.dimensions, strict=True))
        return Unit(self.factor * other.factor, dims, f"{self.symbol}*{other.symbol}")  # type: ignore[arg-type]

    def __truediv__(self, other: Unit) -> Unit:
        dims = tuple(a - b for a, b in zip(self.dimensions, other.dimensions, strict=True))
        return Unit(self.factor / other.factor, dims, f"{self.symbol}/({other.symbol})")  # type: ignore[arg-type]

    def __pow__(self, exponent: int) -> Unit:
        dims = tuple(a * exponent for a in self.dimensions)
        return Unit(self.factor**exponent, dims, f"({self.symbol})^{exponent}")  # type: ignore[arg-type]

    @property
    def is_dimensionless(self) -> bool:
        return self.dimensions == DIMENSIONLESS

    def is_compatible(self, other: Unit) -> bool:
        return self.dimensions == other.dimensions

    def conversion_factor_to(self, other: Unit) -> float:
        """Multiply a value in ``self`` by this factor to express it in ``other``."""
        if not self.is_compatible(other):
            raise UnitError(
                f"cannot convert '{self.symbol}' {describe_dimensions(self.dimensions)} "
                f"to '{other.symbol}' {describe_dimensions(other.dimensions)}"
            )
        return self.factor / other.factor


def describe_dimensions(dims: Dimensions) -> str:
    parts = [
        f"{name}^{exp}" if exp != 1 else name
        for name, exp in zip(BASE_DIMENSIONS, dims, strict=True)
        if exp
    ]
    return "[" + (" ".join(parts) or "dimensionless") + "]"


_LITRE = 1e-3  # m^3
_MOLAR = 1e3  # mol/m^3

_AMOUNT = _dims(amount=1)
_LENGTH = _dims(length=1)
_VOLUME = _dims(length=3)
_TIME = _dims(time=1)
_MASS = _dims(mass=1)
_COUNT = _dims(count=1)
_CONC = _dims(amount=1, length=-3)

_UNIT_TABLE: dict[str, tuple[float, Dimensions]] = {
    # dimensionless
    "1": (1.0, DIMENSIONLESS),
    "dimensionless": (1.0, DIMENSIONLESS),
    # amount of substance
    "mol": (1.0, _AMOUNT),
    "mmol": (1e-3, _AMOUNT),
    "umol": (1e-6, _AMOUNT),
    "µmol": (1e-6, _AMOUNT),
    "nmol": (1e-9, _AMOUNT),
    "pmol": (1e-12, _AMOUNT),
    # discrete counts (molecules, cells, individuals)
    "count": (1.0, _COUNT),
    "molecule": (1.0, _COUNT),
    "molecules": (1.0, _COUNT),
    "cell": (1.0, _COUNT),
    "cells": (1.0, _COUNT),
    "individual": (1.0, _COUNT),
    "individuals": (1.0, _COUNT),
    # length
    "m": (1.0, _LENGTH),
    "cm": (1e-2, _LENGTH),
    "mm": (1e-3, _LENGTH),
    "um": (1e-6, _LENGTH),
    "µm": (1e-6, _LENGTH),
    "nm": (1e-9, _LENGTH),
    # volume
    "L": (_LITRE, _VOLUME),
    "l": (_LITRE, _VOLUME),
    "mL": (1e-3 * _LITRE, _VOLUME),
    "uL": (1e-6 * _LITRE, _VOLUME),
    "µL": (1e-6 * _LITRE, _VOLUME),
    "nL": (1e-9 * _LITRE, _VOLUME),
    "pL": (1e-12 * _LITRE, _VOLUME),
    "fL": (1e-15 * _LITRE, _VOLUME),
    # molar concentration
    "M": (_MOLAR, _CONC),
    "mM": (1e-3 * _MOLAR, _CONC),
    "uM": (1e-6 * _MOLAR, _CONC),
    "µM": (1e-6 * _MOLAR, _CONC),
    "nM": (1e-9 * _MOLAR, _CONC),
    "pM": (1e-12 * _MOLAR, _CONC),
    # time
    "s": (1.0, _TIME),
    "ms": (1e-3, _TIME),
    "min": (60.0, _TIME),
    "h": (3600.0, _TIME),
    "hr": (3600.0, _TIME),
    "day": (86400.0, _TIME),
    "d": (86400.0, _TIME),
    "week": (7 * 86400.0, _TIME),
    # Julian year and its twelfth: the convention for "month" in follicle-cycle data.
    "month": (365.25 * 86400.0 / 12, _TIME),
    "year": (365.25 * 86400.0, _TIME),
    # mass
    "kg": (1.0, _MASS),
    "g": (1e-3, _MASS),
    "mg": (1e-6, _MASS),
    "ug": (1e-9, _MASS),
    "µg": (1e-9, _MASS),
    "ng": (1e-12, _MASS),
    "Da": (1.66053906660e-27, _MASS),
    "kDa": (1.66053906660e-24, _MASS),
    # temperature (absolute only; offset scales are deliberately unsupported)
    "K": (1.0, _dims(temperature=1)),
}

_TOKEN = re.compile(r"\s*(?:(?P<num>\d+(?:\.\d+)?)|(?P<sym>[A-Za-zµ_]+)|(?P<op>[*/^()\-]))")


class _Parser:
    def __init__(self, text: str) -> None:
        self.text = text
        self.tokens: list[tuple[str, str]] = []
        pos = 0
        stripped = text.strip()
        while pos < len(stripped):
            match = _TOKEN.match(stripped, pos)
            if not match or match.end() == pos:
                raise UnitError(f"invalid character in unit '{text}' at position {pos}")
            kind = match.lastgroup
            assert kind is not None
            self.tokens.append((kind, match.group(kind)))
            pos = match.end()
        self.i = 0

    def peek(self) -> tuple[str, str] | None:
        return self.tokens[self.i] if self.i < len(self.tokens) else None

    def take(self) -> tuple[str, str]:
        tok = self.peek()
        if tok is None:
            raise UnitError(f"unexpected end of unit expression '{self.text}'")
        self.i += 1
        return tok

    def parse(self) -> Unit:
        unit = self.expr()
        if self.peek() is not None:
            raise UnitError(f"unexpected token {self.peek()[1]!r} in unit '{self.text}'")  # type: ignore[index]
        return Unit(unit.factor, unit.dimensions, self.text.strip())

    def expr(self) -> Unit:
        unit = self.term()
        while (tok := self.peek()) is not None and tok[1] in "*/":
            self.take()
            rhs = self.term()
            unit = unit * rhs if tok[1] == "*" else unit / rhs
        return unit

    def term(self) -> Unit:
        base = self.factor()
        tok = self.peek()
        if tok is not None and tok[1] == "^":
            self.take()
            sign = 1
            if (nxt := self.peek()) is not None and nxt[1] == "-":
                self.take()
                sign = -1
            kind, value = self.take()
            if kind != "num" or "." in value:
                raise UnitError(f"exponent must be an integer in unit '{self.text}'")
            base = base ** (sign * int(value))
        return base

    def factor(self) -> Unit:
        kind, value = self.take()
        if value == "(":
            inner = self.expr()
            if self.take()[1] != ")":
                raise UnitError(f"missing ')' in unit '{self.text}'")
            return inner
        if kind == "num":
            if value != "1":
                raise UnitError(f"numeric literals other than 1 are not allowed: '{self.text}'")
            return Unit(1.0, DIMENSIONLESS, "1")
        if kind == "sym":
            if value not in _UNIT_TABLE:
                raise UnitError(f"unknown unit symbol '{value}' in '{self.text}'")
            factor, dims = _UNIT_TABLE[value]
            return Unit(factor, dims, value)
        raise UnitError(f"unexpected token {value!r} in unit '{self.text}'")


@lru_cache(maxsize=1024)
def parse_unit(text: str) -> Unit:
    """Parse a unit expression such as ``"uM"``, ``"1/s"`` or ``"1/(M*s)"``."""
    if not text or not text.strip():
        raise UnitError("unit expression must not be empty")
    return _Parser(text).parse()


def convert(value: float, from_unit: str, to_unit: str) -> float:
    return value * parse_unit(from_unit).conversion_factor_to(parse_unit(to_unit))


class Quantity(BaseModel):
    """A numeric value with an explicit unit, optional uncertainty and valid range.

    ``uncertainty`` is one standard deviation expressed in ``unit``. ``valid_range``
    is the inclusive interval (in ``unit``) over which the value is considered
    meaningful by its source; values outside it are rejected.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    value: float
    unit: str = "1"
    uncertainty: float | None = None
    valid_range: tuple[float | None, float | None] | None = None

    @field_validator("unit")
    @classmethod
    def _check_unit(cls, v: str) -> str:
        parse_unit(v)
        return v

    @field_validator("value")
    @classmethod
    def _check_finite(cls, v: float) -> float:
        if not math.isfinite(v):
            raise ValueError("quantity value must be finite")
        return v

    @field_validator("uncertainty")
    @classmethod
    def _check_uncertainty(cls, v: float | None) -> float | None:
        if v is not None and (v < 0 or not math.isfinite(v)):
            raise ValueError("uncertainty must be a finite, non-negative standard deviation")
        return v

    @model_validator(mode="after")
    def _check_range(self) -> Quantity:
        if self.valid_range is not None:
            lo, hi = self.valid_range
            if lo is not None and hi is not None and lo > hi:
                raise ValueError("valid_range lower bound exceeds upper bound")
            if (lo is not None and self.value < lo) or (hi is not None and self.value > hi):
                raise ValueError(f"value {self.value} outside valid_range {self.valid_range}")
        return self

    @property
    def parsed_unit(self) -> Unit:
        return parse_unit(self.unit)

    def to_si(self) -> float:
        return self.value * self.parsed_unit.factor

    def to(self, unit: str) -> Quantity:
        factor = self.parsed_unit.conversion_factor_to(parse_unit(unit))
        return Quantity(
            value=self.value * factor,
            unit=unit,
            uncertainty=None if self.uncertainty is None else self.uncertainty * factor,
            valid_range=None
            if self.valid_range is None
            else tuple(None if b is None else b * factor for b in self.valid_range),
        )

    def __str__(self) -> str:
        unc = f" ± {self.uncertainty:g}" if self.uncertainty is not None else ""
        return f"{self.value:g}{unc} {self.unit}"


def Q(value: float, unit: str = "1", **kwargs: object) -> Quantity:
    """Shorthand constructor: ``Q(5, "uM")``."""
    return Quantity(value=value, unit=unit, **kwargs)
