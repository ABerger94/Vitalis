import pytest

from vitalis.application.parsing import parse_intervention, parse_overrides, parse_quantity
from vitalis.simulation.events import InterventionOperation


def test_parse_quantity() -> None:
    q = parse_quantity("20 1/s")
    assert (q.value, q.unit) == (20.0, "1/s")
    assert parse_quantity("1e-3", "M").unit == "M"
    with pytest.raises(ValueError):
        parse_quantity("fast")


def test_parse_overrides_separates_parameters_and_initials() -> None:
    params, initial = parse_overrides("catalysis.k = 20 1/s; S = 50 uM\nES:amount = 0 uM")
    assert set(params) == {"catalysis.k"} and params["catalysis.k"].value == 20
    assert set(initial) == {"S", "ES:amount"}
    with pytest.raises(ValueError):
        parse_overrides("catalysis.k 20")


@pytest.mark.parametrize(
    ("text", "op", "value", "unit", "time_si"),
    [
        ("add S 50 uM at 10 s", InterventionOperation.ADD, 50, "uM", 10),
        ("set E to 0 uM at 5 min", InterventionOperation.SET, 0, "uM", 300),
        ("multiply S by 0.5 at 2", InterventionOperation.MULTIPLY, 0.5, "1", 2),
    ],
)
def test_parse_intervention(text, op, value, unit, time_si) -> None:  # type: ignore[no-untyped-def]
    iv = parse_intervention(text)
    assert iv.operation is op and iv.value.value == value and iv.value.unit == unit
    assert iv.time.to_si() == pytest.approx(time_si)
    with pytest.raises(ValueError):
        parse_intervention("give S a nudge")
