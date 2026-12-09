"""Exact rational-function algebra for recognising SBML kinetic laws.

A kinetic law is reduced to  N / D  where N and D are polynomials whose monomials are
``coefficient * prod(species ** exponent)``. Constants (parameters, compartment sizes,
boundary species) are substituted as numbers before reduction, so only dynamic species
remain symbolic. Recognition then inspects the structure of N and D (see
``importer.classify``) instead of pattern-matching the way a law happens to be written.

Anything outside this algebra (functions such as exp or log, piecewise, delays, time,
non-numeric exponents) raises :class:`UnsupportedMath`; the importer reports it rather
than approximating it.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass

Powers = tuple[tuple[str, float], ...]  # sorted (symbol, exponent) pairs, no zero exponents


class UnsupportedMath(ValueError):
    """The expression uses a construct the importer cannot represent exactly."""


def _powers(items: Mapping[str, float]) -> Powers:
    return tuple(sorted((k, v) for k, v in items.items() if v != 0))


@dataclass(frozen=True)
class Poly:
    """Sum of monomials: {powers: coefficient}."""

    terms: tuple[tuple[Powers, float], ...]

    @staticmethod
    def of(terms: Mapping[Powers, float]) -> Poly:
        return Poly(tuple(sorted((p, c) for p, c in terms.items() if c != 0)))

    @property
    def as_dict(self) -> dict[Powers, float]:
        return dict(self.terms)

    def is_zero(self) -> bool:
        return not self.terms

    def constant_value(self) -> float | None:
        """The value if this polynomial has no symbols, else None."""
        if self.is_zero():
            return 0.0
        if len(self.terms) == 1 and self.terms[0][0] == ():
            return self.terms[0][1]
        return None

    def symbols(self) -> set[str]:
        return {s for p, _ in self.terms for s, _ in p}

    def __add__(self, other: Poly) -> Poly:
        out = self.as_dict
        for p, c in other.terms:
            out[p] = out.get(p, 0.0) + c
        return Poly.of(out)

    def __mul__(self, other: Poly) -> Poly:
        out: dict[Powers, float] = {}
        for p1, c1 in self.terms:
            for p2, c2 in other.terms:
                merged = dict(p1)
                for s, e in p2:
                    merged[s] = merged.get(s, 0.0) + e
                key = _powers(merged)
                out[key] = out.get(key, 0.0) + c1 * c2
        return Poly.of(out)

    def scale(self, factor: float) -> Poly:
        return Poly.of({p: c * factor for p, c in self.terms})

    def shift(self, powers: Mapping[str, float]) -> Poly:
        """Multiply every monomial by prod(s ** e) (e may be negative)."""
        out: dict[Powers, float] = {}
        for p, c in self.terms:
            merged = dict(p)
            for s, e in powers.items():
                merged[s] = merged.get(s, 0.0) + e
            out[_powers(merged)] = c
        return Poly.of(out)


ONE = Poly.of({(): 1.0})


@dataclass(frozen=True)
class Rational:
    num: Poly
    den: Poly

    @staticmethod
    def const(value: float) -> Rational:
        if not math.isfinite(value):
            raise UnsupportedMath(f"non-finite constant {value}")
        return Rational(Poly.of({(): value}), ONE)

    @staticmethod
    def symbol(name: str, coefficient: float = 1.0) -> Rational:
        return Rational(Poly.of({((name, 1.0),): coefficient}), ONE).normalized()

    def constant_value(self) -> float | None:
        n, d = self.num.constant_value(), self.den.constant_value()
        if n is None or d is None or d == 0:
            return None
        return n / d

    def normalized(self) -> Rational:
        """Cancel the common monomial factor and make a single-monomial denominator 1."""
        if self.den.is_zero():
            raise UnsupportedMath("division by zero")
        if self.num.is_zero():
            return Rational(Poly.of({}), ONE)
        monomials = [p for p, _ in self.num.terms] + [p for p, _ in self.den.terms]
        common: dict[str, float] = {}
        first = dict(monomials[0])
        for s in first:
            exps = [dict(m).get(s, 0.0) for m in monomials]
            low = min(exps)
            if all(dict(m).get(s) is not None for m in monomials) and low > 0:
                common[s] = low
        num, den = self.num, self.den
        if common:
            neg = {s: -e for s, e in common.items()}
            num, den = num.shift(neg), den.shift(neg)
        if len(den.terms) == 1:
            powers, c = den.terms[0]
            num = num.shift({s: -e for s, e in powers}).scale(1.0 / c)
            den = ONE
        return Rational(num, den)

    def __add__(self, other: Rational) -> Rational:
        if self.den == other.den:
            return Rational(self.num + other.num, self.den).normalized()
        return Rational(
            self.num * other.den + other.num * self.den, self.den * other.den
        ).normalized()

    def __neg__(self) -> Rational:
        return Rational(self.num.scale(-1.0), self.den)

    def __sub__(self, other: Rational) -> Rational:
        return self + (-other)

    def __mul__(self, other: Rational) -> Rational:
        return Rational(self.num * other.num, self.den * other.den).normalized()

    def __truediv__(self, other: Rational) -> Rational:
        if other.num.is_zero():
            raise UnsupportedMath("division by zero")
        return Rational(self.num * other.den, self.den * other.num).normalized()

    def power(self, exponent: float) -> Rational:
        if exponent == 0:
            return Rational.const(1.0)
        single = len(self.num.terms) == 1 and len(self.den.terms) == 1
        if single:
            (pn, cn), (pd, cd) = self.num.terms[0], self.den.terms[0]
            coeff = cn / cd
            if coeff < 0 and not float(exponent).is_integer():
                raise UnsupportedMath("non-integer power of a negative quantity")
            powers = dict(pn)
            for s, e in pd:
                powers[s] = powers.get(s, 0.0) - e
            new = {s: e * exponent for s, e in powers.items()}
            return Rational(Poly.of({_powers(new): coeff**exponent}), ONE).normalized()
        if self.num.is_zero():
            return self
        if float(exponent).is_integer() and 0 < exponent <= 6:
            out = Rational.const(1.0)
            for _ in range(int(exponent)):
                out = out * self
            return out
        raise UnsupportedMath("non-integer or large power of a sum")


def degree_in(poly: Poly, symbol: str) -> set[float]:
    return {dict(p).get(symbol, 0.0) for p, _ in poly.terms}


Resolver = Callable[[str], Rational]
