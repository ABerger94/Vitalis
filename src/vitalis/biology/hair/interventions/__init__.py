"""A8 intervention worked examples, one per disease family.

Each ``build_*_example`` returns a :class:`WorkedExampleSpec`; ``run_worked_example`` runs
baseline vs intervention vs combination through the existing experiment machinery and
``render_report`` turns the result into the A8 report (predicted effects, uncertainty,
evidence quality, off-target observables, combination interaction, and the ranking with
its mandatory written explanation; AGA carries the D11 setpoint-reading label and band).
"""

from __future__ import annotations

from collections.abc import Callable

from vitalis.biology.hair.interventions.aga import build_aga_example
from vitalis.biology.hair.interventions.areata import build_areata_example
from vitalis.biology.hair.interventions.effluvium import build_effluvium_example
from vitalis.biology.hair.interventions.worked_example import (
    WorkedExampleReport,
    WorkedExampleSpec,
    render_report,
    run_worked_example,
)

#: Builders keyed by the CLI family name.
EXAMPLES: dict[str, Callable[..., WorkedExampleSpec]] = {
    "aga": build_aga_example,
    "areata": build_areata_example,
    "effluvium": build_effluvium_example,
}


def build_example(family: str, **kwargs: object) -> WorkedExampleSpec:
    if family not in EXAMPLES:
        raise KeyError(f"unknown disease family '{family}'; choose from {sorted(EXAMPLES)}")
    return EXAMPLES[family](**kwargs)


__all__ = [
    "EXAMPLES",
    "WorkedExampleReport",
    "WorkedExampleSpec",
    "build_aga_example",
    "build_areata_example",
    "build_effluvium_example",
    "build_example",
    "render_report",
    "run_worked_example",
]
