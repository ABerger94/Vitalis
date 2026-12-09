"""Plain-text input used by the CLI and UI: quantities, overrides and interventions."""

from __future__ import annotations

import re

from vitalis.domain.units import Quantity
from vitalis.simulation.events import Intervention, InterventionOperation

_QTY = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*$")


def parse_quantity(text: str, default_unit: str = "1") -> Quantity:
    """``"20 1/s"`` -> Quantity(20, "1/s"); ``"5"`` -> Quantity(5, default_unit)."""
    m = _QTY.match(text)
    if not m:
        raise ValueError(f"cannot parse quantity '{text}' (expected e.g. '20 1/s')")
    return Quantity(value=float(m.group(1)), unit=m.group(2) or default_unit)


def parse_overrides(text: str) -> tuple[dict[str, Quantity], dict[str, Quantity]]:
    """Parse ``"catalysis.k = 20 1/s; S = 50 uM"`` into (parameters, initial conditions).

    References containing a dot are parameters (``binding.parameter``); others are
    initial conditions (``entity`` or ``entity:variable``).
    """
    params: dict[str, Quantity] = {}
    initial: dict[str, Quantity] = {}
    for part in filter(None, (p.strip() for p in re.split(r"[;\n]", text))):
        if "=" not in part:
            raise ValueError(f"expected 'reference = value unit', got '{part}'")
        ref, value = (s.strip() for s in part.split("=", 1))
        if not ref:
            raise ValueError(f"missing reference in '{part}'")
        q = parse_quantity(value)
        (params if "." in ref and ":" not in ref else initial)[ref] = q
    return params, initial


_IV = re.compile(
    r"^\s*(set|add|multiply)\s+(\S+)\s+(?:to\s+|by\s+)?(.+?)\s+at\s+(.+?)"
    r"(?:\s+until\s+(.+?))?\s*$",
    re.IGNORECASE,
)


def parse_intervention(text: str) -> Intervention:
    """``"add S 50 uM at 10 s"``, ``"set E 0 uM at 5 min"``, ``"multiply S by 0.5 at 2 s"``.

    A sustained change ends with ``until``: ``"set anagen_exit.hazard_multiplier to 3 at
    0 d until 90 d"``."""
    m = _IV.match(text)
    if not m:
        raise ValueError(f"cannot parse intervention '{text}' (e.g. 'add S 50 uM at 10 s')")
    op = InterventionOperation(m.group(1).lower())
    value = parse_quantity(m.group(3))
    return Intervention(
        time=parse_quantity(m.group(4), "s"),
        target=m.group(2),
        operation=op,
        value=value,
        label=text.strip(),
        until=parse_quantity(m.group(5), "s") if m.group(5) else None,
    )
