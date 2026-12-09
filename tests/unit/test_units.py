import math

import pytest
from pydantic import ValidationError

from vitalis.domain.units import Q, UnitError, convert, describe_dimensions, parse_unit


@pytest.mark.parametrize(
    ("expr", "factor", "dims"),
    [
        ("uM", 1e-3, (1, -3, 0, 0, 0, 0)),
        ("1/s", 1.0, (0, 0, -1, 0, 0, 0)),
        ("s^-1", 1.0, (0, 0, -1, 0, 0, 0)),
        ("1/(M*s)", 1e-3, (-1, 3, -1, 0, 0, 0)),
        ("M/s", 1e3, (1, -3, -1, 0, 0, 0)),
        ("mol/L", 1e3, (1, -3, 0, 0, 0, 0)),
        ("molecules", 1.0, (0, 0, 0, 0, 1, 0)),
        ("1/min", 1 / 60, (0, 0, -1, 0, 0, 0)),
        ("um^3", 1e-18, (0, 3, 0, 0, 0, 0)),
    ],
)
def test_parse_unit(expr: str, factor: float, dims: tuple[int, ...]) -> None:
    unit = parse_unit(expr)
    assert math.isclose(unit.factor, factor, rel_tol=1e-12)
    assert unit.dimensions == dims


def test_conversions() -> None:
    assert math.isclose(convert(1, "mM", "uM"), 1000)
    assert math.isclose(convert(1, "mol/L", "M"), 1)
    assert math.isclose(convert(2, "h", "min"), 120)
    assert math.isclose(convert(1e6, "1/(M*s)", "1/(uM*s)"), 1.0)


@pytest.mark.parametrize("bad", ["", "foo", "uM^", "(uM", "2*uM", "uM^1.5", "uM $"])
def test_invalid_units(bad: str) -> None:
    with pytest.raises(UnitError):
        parse_unit(bad)


def test_incompatible_conversion_is_refused() -> None:
    with pytest.raises(UnitError, match="cannot convert"):
        convert(1, "uM", "s")


def test_quantity_validation() -> None:
    q = Q(5, "uM", uncertainty=0.5, valid_range=(0, 10))
    assert math.isclose(q.to_si(), 5e-3)
    converted = q.to("nM")
    assert math.isclose(converted.value, 5000)
    assert math.isclose(converted.uncertainty or 0, 500)
    assert str(Q(2, "1/s")) == "2 1/s"
    with pytest.raises(ValidationError):
        Q(11, "uM", valid_range=(0, 10))
    with pytest.raises(ValidationError):
        Q(float("nan"), "uM")
    with pytest.raises(ValidationError):
        Q(1, "uM", uncertainty=-1)
    with pytest.raises(ValidationError):
        Q(1, "parsecs")


def test_describe_dimensions() -> None:
    assert describe_dimensions(parse_unit("1/(M*s)").dimensions) == "[amount^-1 length^3 time^-1]"
    assert describe_dimensions(parse_unit("1").dimensions) == "[dimensionless]"
