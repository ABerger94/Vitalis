"""Parameter sweeps expressed as ordinary experiments (one treatment per grid point).

Because a sweep *is* an experiment, it inherits immutability, seeds, provenance and
reproduction with no extra machinery. Its axes are recorded on the definition
(``ExperimentDefinition.sweep``), so analyses can lay the conditions out on the grid.
"""

from __future__ import annotations

import itertools
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING
from uuid import UUID

import numpy as np

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition, SweepAxis
from vitalis.domain.units import Quantity

if TYPE_CHECKING:
    from vitalis.application.projects import Project

#: Largest grid a sweep may have (conditions, before replicates).
MAX_GRID_POINTS = 10_000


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


_AXIS = re.compile(r"^\s*(?P<ref>[^=]+?)\s*=\s*(?P<values>\S+)\s+(?P<unit>.+?)\s*$")


def parse_axis(text: str) -> SweepAxis:
    """Parse ``REF=START:STOP:NUM[:log] UNIT`` or ``REF=V1,V2,... UNIT``.

    Examples: ``catalysis.k=1:20:5:log 1/s``, ``S=10,50,100 uM``, ``growth.mu_max=0.1:0.5:5
    1/h``. Use ``1`` as the unit of dimensionless values.
    """
    m = _AXIS.match(text)
    if not m:
        raise ValueError(
            f"invalid sweep axis '{text}'; use REF=START:STOP:NUM[:log] UNIT or REF=V1,V2 UNIT"
        )
    ref, spec, unit = m.group("ref"), m.group("values"), m.group("unit")
    log = False
    if ":" in spec:
        parts = spec.split(":")
        if len(parts) == 4 and parts[3].lower() == "log":
            log, parts = True, parts[:3]
        if len(parts) != 3:
            raise ValueError(f"invalid range '{spec}' in sweep axis '{text}'")
        try:
            start, stop, num = float(parts[0]), float(parts[1]), int(parts[2])
        except ValueError:
            raise ValueError(f"invalid range '{spec}' in sweep axis '{text}'") from None
        values = sweep_values(start, stop, num, log=log)
    else:
        try:
            values = [float(v) for v in spec.split(",") if v]
        except ValueError:
            raise ValueError(f"invalid values '{spec}' in sweep axis '{text}'") from None
    return SweepAxis(reference=ref, values=tuple(Quantity(value=v, unit=unit) for v in values),
                     log=log)  # fmt: skip


def _label(ref: str, q: Quantity) -> str:
    return f"{ref}={q.value:g} {q.unit}"


def make_sweep(
    base: ExperimentDefinition,
    name: str,
    axes: dict[str, Sequence[Quantity]] | Sequence[SweepAxis],
) -> ExperimentDefinition:
    """Branch ``base`` into a full-factorial sweep.

    ``axes`` maps references to values (or is a sequence of :class:`SweepAxis`):
    ``"<binding>.<parameter>"`` for parameters and ``"<entity>"`` / ``"<entity>:<variable>"``
    for initial conditions. The base control is kept as the control; every grid point
    becomes a treatment, in row-major order (the last axis varies fastest). Seeds are the
    base experiment's, so the control's runs can be reused from it.
    """
    if isinstance(axes, dict):
        axes = [SweepAxis(reference=r, values=tuple(v)) for r, v in axes.items()]
    axes = list(axes)
    if not axes:
        raise ValueError("a sweep needs at least one axis")
    refs = [a.reference for a in axes]
    if len(set(refs)) != len(refs):
        raise ValueError("each sweep axis must vary a different reference")
    size = math.prod(len(a.values) for a in axes)
    if size > MAX_GRID_POINTS:
        raise ValueError(f"the sweep has {size} grid points, more than {MAX_GRID_POINTS}")
    treatments = []
    for combo in itertools.product(*(a.values for a in axes)):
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
    return base.branch(name, treatments=tuple(treatments), sweep=tuple(axes))


def grid_conditions(definition: ExperimentDefinition) -> np.ndarray:
    """Condition names laid out on the sweep grid, shape ``(len(axis1), len(axis2), ...)``."""
    if not definition.sweep:
        raise ValueError(f"experiment '{definition.name}' is not a parameter sweep")
    shape = tuple(len(a.values) for a in definition.sweep)
    names = [c.name for c in definition.treatments]
    if len(names) != math.prod(shape):
        raise ValueError("sweep treatments do not match its axes")
    return np.array(names, dtype=object).reshape(shape)


@dataclass
class SweepGrid:
    """An observable over a sweep: per grid point, the mean over replicates, its standard
    error (NaN with fewer than two replicates) and the number of completed replicates."""

    experiment_id: UUID
    observable: str
    unit: str
    axes: tuple[SweepAxis, ...]
    conditions: np.ndarray  # object array of condition names, grid shape
    mean: np.ndarray
    se: np.ndarray
    n: np.ndarray  # int
    control_mean: float
    control_se: float
    control_n: int

    @property
    def complete(self) -> bool:
        return bool(np.all(self.n > 0))

    def axis_values(self, i: int) -> np.ndarray:
        return np.array([q.value for q in self.axes[i].values])

    def to_csv(self) -> str:
        refs = [a.reference for a in self.axes]
        lines = [",".join([*refs, "condition", f"mean ({self.unit})", "se", "n"])]
        for idx in np.ndindex(self.conditions.shape):
            coords = [f"{self.axes[k].values[i].value:g}" for k, i in enumerate(idx)]
            lines.append(
                ",".join(
                    [
                        *coords,
                        f'"{self.conditions[idx]}"',
                        f"{self.mean[idx]:.10g}",
                        f"{self.se[idx]:.10g}",
                        str(int(self.n[idx])),
                    ]
                )
            )
        return "\n".join(lines) + "\n"


def _stats(values: list[float]) -> tuple[float, float, int]:
    v = np.array([x for x in values if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return float("nan"), float("nan"), 0
    se = float(v.std(ddof=1) / np.sqrt(v.size)) if v.size > 1 else float("nan")
    return float(v.mean()), se, int(v.size)


def sweep_grid(project: Project, experiment_id: UUID | str, observable: str) -> SweepGrid:
    """Evaluate ``observable`` over a sweep's completed runs (values come from the
    project's observable cache once computed)."""
    from vitalis.discovery.metrics import Observable

    definition = project.load_experiment(experiment_id)
    names = grid_conditions(definition)
    by_condition: dict[str, list[float]] = {}
    unit = ""
    rows = project.observable_values(definition.id, observable)
    for record, value in rows:
        by_condition.setdefault(record.condition, []).append(value)
    if rows:
        unit = Observable.parse(observable).unit(project.load_result(rows[0][0].id))
    mean = np.full(names.shape, np.nan)
    se = np.full(names.shape, np.nan)
    n = np.zeros(names.shape, dtype=int)
    for idx in np.ndindex(names.shape):
        mean[idx], se[idx], n[idx] = _stats(by_condition.get(str(names[idx]), []))
    cm, cse, cn = _stats(by_condition.get(definition.control.name, []))
    return SweepGrid(
        experiment_id=definition.id,
        observable=str(Observable.parse(observable)),
        unit=unit,
        axes=definition.sweep or (),
        conditions=names,
        mean=mean,
        se=se,
        n=n,
        control_mean=cm,
        control_se=cse,
        control_n=cn,
    )
