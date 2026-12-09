"""Parameter sweeps expressed as ordinary experiments (one treatment per grid point).

Because a sweep *is* an experiment, it inherits immutability, seeds, provenance and
reproduction with no extra machinery.
"""

from __future__ import annotations

import itertools
from collections.abc import Sequence

import numpy as np

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition
from vitalis.domain.units import Quantity


def _is_parameter(ref: str) -> bool:
    return "." in ref and ":" not in ref


def sweep_values(start: float, stop: float, num: int, *, log: bool = False) -> list[float]:
    if num < 1:
        raise ValueError("num must be >= 1")
    if log:
        if start <= 0 or stop <= 0:
            raise ValueError("log sweeps need positive bounds")
        return [float(v) for v in np.geomspace(start, stop, num)]
    return [float(v) for v in np.linspace(start, stop, num)]


def _label(ref: str, q: Quantity) -> str:
    return f"{ref}={q.value:g} {q.unit}"


def make_sweep(
    base: ExperimentDefinition,
    name: str,
    axes: dict[str, Sequence[Quantity]],
) -> ExperimentDefinition:
    """Branch ``base`` into a full-factorial sweep.

    ``axes`` maps references to values: ``"<binding>.<parameter>"`` for parameters and
    ``"<entity>"`` / ``"<entity>:<variable>"`` for initial conditions. The base control is
    kept as the control; every grid point becomes a treatment.
    """
    if not axes:
        raise ValueError("a sweep needs at least one axis")
    refs = list(axes)
    treatments = []
    for combo in itertools.product(*(axes[r] for r in refs)):
        params = dict(base.control.parameter_overrides)
        initial = dict(base.control.initial_overrides)
        for ref, q in zip(refs, combo, strict=True):
            (params if _is_parameter(ref) else initial)[ref] = q
        treatments.append(
            ExperimentCondition(
                name=", ".join(_label(r, q) for r, q in zip(refs, combo, strict=True)),
                parameter_overrides=params,
                initial_overrides=initial,
                interventions=base.control.interventions,
            )
        )
    return base.branch(name, treatments=tuple(treatments))
