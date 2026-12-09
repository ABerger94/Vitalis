"""Parameter sweeps expressed as ordinary experiments (one treatment per grid point).

Because a sweep *is* an experiment, it inherits immutability, seeds, provenance and
reproduction with no extra machinery. Its axes are recorded on the definition
(``ExperimentDefinition.sweep``), so analyses can lay the conditions out on the grid.
"""

from __future__ import annotations

import csv
import io
import itertools
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING
from uuid import UUID

import numpy as np

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition, SweepAxis
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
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


def value_labels(axis: SweepAxis) -> list[str]:
    """Shortest labels (at least 6 significant digits) that tell the axis values apart.

    Labels only name conditions; the overrides carry the exact values."""
    values = [q.value for q in axis.values]
    for digits in range(6, 18):
        labels = [f"{v:.{digits}g}" for v in values]
        if len(set(labels)) == len(labels):
            return labels
    return [repr(v) for v in values]  # pragma: no cover - distinct floats differ at 17 digits


def _check_axis(axis: SweepAxis) -> None:
    values = [q.value for q in axis.values]
    if len(set(values)) != len(values):
        raise ValueError(f"sweep axis '{axis.reference}' repeats a value")
    if len({q.unit for q in axis.values}) != 1:
        raise ValueError(f"sweep axis '{axis.reference}' mixes units")


def make_sweep(
    base: ExperimentDefinition,
    name: str,
    axes: dict[str, Sequence[Quantity]] | Sequence[SweepAxis],
    *,
    model: ModelDefinition | None = None,
    registry: MechanismRegistry | None = None,
) -> ExperimentDefinition:
    """Branch ``base`` into a full-factorial sweep.

    ``axes`` maps references to values (or is a sequence of :class:`SweepAxis`):
    ``"<binding>.<parameter>"`` for parameters and ``"<entity>"`` / ``"<entity>:<variable>"``
    for initial conditions. The base control is kept as the control; every grid point
    becomes a treatment, in row-major order (the last axis varies fastest). Seeds are the
    base experiment's, so the control's runs can be reused from it.

    With ``model`` (and ``registry``), every axis value is checked by compiling the model
    with it, so an unknown reference, a wrong unit or an invalid value is refused here
    rather than failing part-way through the runs.
    """
    if isinstance(axes, dict):
        axes = [SweepAxis(reference=r, values=tuple(v)) for r, v in axes.items()]
    axes = list(axes)
    if not axes:
        raise ValueError("a sweep needs at least one axis")
    refs = [a.reference for a in axes]
    if len(set(refs)) != len(refs):
        raise ValueError("each sweep axis must vary a different reference")
    for a in axes:
        _check_axis(a)
    size = math.prod(len(a.values) for a in axes)
    if size > MAX_GRID_POINTS:
        raise ValueError(f"the sweep has {size} grid points, more than {MAX_GRID_POINTS}")
    if model is not None:
        _validate_axes(base, axes, model, registry)
    labels = [value_labels(a) for a in axes]
    treatments = []
    for combo, names in zip(
        itertools.product(*(a.values for a in axes)), itertools.product(*labels), strict=True
    ):
        params, initial = _overrides(base, refs, combo)
        treatments.append(
            ExperimentCondition(
                name=", ".join(
                    f"{r}={label} {q.unit}" for r, q, label in zip(refs, combo, names, strict=True)
                ),
                parameter_overrides=params,
                initial_overrides=initial,
                interventions=base.control.interventions,
            )
        )
    return base.branch(name, treatments=tuple(treatments), sweep=tuple(axes))


def _overrides(
    base: ExperimentDefinition, refs: Sequence[str], values: Sequence[Quantity]
) -> tuple[dict[str, Quantity], dict[str, Quantity]]:
    params = dict(base.control.parameter_overrides)
    initial = dict(base.control.initial_overrides)
    for ref, q in zip(refs, values, strict=True):
        (params if _is_parameter(ref) else initial)[ref] = q
    return params, initial


def _validate_axes(
    base: ExperimentDefinition,
    axes: Sequence[SweepAxis],
    model: ModelDefinition,
    registry: MechanismRegistry | None,
) -> None:
    """Compile the model with each axis value (others at their base value) and with the
    grid's corners; raise ValueError listing what fails."""
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.validation import ModelValidationError
    from vitalis.simulation.factory import compile_for

    registry = registry or default_registry()
    probes: list[tuple[list[str], list[Quantity]]] = []
    for a in axes:
        probes += [([a.reference], [q]) for q in a.values]
    refs = [a.reference for a in axes]
    for corner in itertools.product(*((a.values[0], a.values[-1]) for a in axes)):
        probes.append((refs, list(corner)))
    problems: list[str] = []
    for prefs, pvalues in probes:
        params, initial = _overrides(base, prefs, pvalues)
        try:
            compile_for(
                model,
                registry,
                base.representation,
                parameter_overrides=params,
                initial_overrides=initial,
            )
        except ModelValidationError as exc:
            where = ", ".join(
                f"{r}={q.value:g} {q.unit}" for r, q in zip(prefs, pvalues, strict=True)
            )
            errors = [str(i) for i in exc.report.errors] or [str(exc)]
            message = f"{where}: {errors[0]}"
            if message not in problems:
                problems.append(message)
    if problems:
        shown = "; ".join(problems[:5]) + (
            f" (and {len(problems) - 5} more)" if len(problems) > 5 else ""
        )
        raise ValueError(f"invalid sweep: {shown}")


def grid_conditions(definition: ExperimentDefinition) -> np.ndarray:
    """Condition names laid out on the sweep grid, shape ``(len(axis1), len(axis2), ...)``."""
    if not definition.sweep:
        raise ValueError(f"experiment '{definition.name}' is not a parameter sweep")
    shape = tuple(len(a.values) for a in definition.sweep)
    names = [c.name for c in definition.treatments]
    if len(names) != math.prod(shape):
        raise ValueError("sweep treatments do not match its axes")
    # the layout is positional: check every grid point really carries its coordinates
    refs = [a.reference for a in definition.sweep]
    for treatment, combo in zip(
        definition.treatments,
        itertools.product(*(a.values for a in definition.sweep)),
        strict=True,
    ):
        for ref, q in zip(refs, combo, strict=True):
            table = (
                treatment.parameter_overrides if _is_parameter(ref) else treatment.initial_overrides
            )
            if table.get(ref) != q:
                raise ValueError(
                    f"sweep condition '{treatment.name}' does not set {ref} to its grid value"
                )
    return np.array(names, dtype=object).reshape(shape)


@dataclass
class SweepGrid:
    """An observable over a sweep.

    Per grid point: the mean over the replicates where the observable is defined, its
    standard error (NaN with fewer than two values) and three counts that together account
    for every planned replicate:

    * ``n``: completed runs where the observable is defined (used in mean and SE);
    * ``n_undefined``: completed runs where it is not (e.g. ``time_to`` when the variable
      does not change); they are excluded, never imputed, and reported so that a mean
      over a biased subset is visible;
    * ``n_failed``: runs that failed. Planned runs not yet executed make up the rest.

    Replicate ``r`` uses the same seed in every condition (common random numbers), so grid
    points are positively correlated; the SE describes each point on its own.
    """

    experiment_id: UUID
    observable: str
    unit: str
    axes: tuple[SweepAxis, ...]
    conditions: np.ndarray  # object array of condition names, grid shape
    mean: np.ndarray
    se: np.ndarray
    n: np.ndarray  # int
    n_undefined: np.ndarray  # int
    n_failed: np.ndarray  # int
    replicates: int
    control_mean: float
    control_se: float
    control_n: int

    @property
    def complete(self) -> bool:
        """Every planned run of every grid point completed with a defined value."""
        return bool(np.all(self.n == self.replicates))

    @property
    def n_missing(self) -> np.ndarray:
        """Planned runs that have not been executed."""
        return np.asarray(self.replicates - self.n - self.n_undefined - self.n_failed)

    def incomplete(self, idx: tuple[int, ...]) -> bool:
        """Whether the grid point's mean rests on fewer than all planned replicates."""
        return int(self.n[idx]) < self.replicates

    def caveats(self) -> list[str]:
        """What a reader of this grid must know to interpret it correctly."""
        notes = []
        for label, counts in (
            ("where the observable is undefined (excluded from the mean)", self.n_undefined),
            ("that failed", self.n_failed),
            ("not yet executed", self.n_missing),
        ):
            total = int(counts.sum())
            if total:
                points = int((counts > 0).sum())
                notes.append(f"{total} run(s) at {points} grid point(s) {label}")
        if self.observable.startswith("time_to"):
            notes.append(
                "time_to is measured against each run's own start and end values; where a "
                "run has not settled by the end, it depends on the run's duration"
            )
        if self.replicates > 1:
            notes.append(
                "replicates share seeds across grid points (common random numbers): "
                "differences between points are more precise than their separate SEs suggest"
            )
        return notes

    def axis_values(self, i: int) -> np.ndarray:
        return np.array([q.value for q in self.axes[i].values])

    def to_csv(self) -> str:
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(
            [
                *(a.reference for a in self.axes),
                "condition",
                f"mean ({self.unit})",
                "se",
                "n",
                "n_undefined",
                "n_failed",
                "n_missing",
            ]
        )
        missing = self.n_missing
        for idx in np.ndindex(self.conditions.shape):
            w.writerow(
                [
                    *(repr(self.axes[k].values[i].value) for k, i in enumerate(idx)),
                    self.conditions[idx],
                    f"{self.mean[idx]:.10g}",
                    f"{self.se[idx]:.10g}",
                    int(self.n[idx]),
                    int(self.n_undefined[idx]),
                    int(self.n_failed[idx]),
                    int(missing[idx]),
                ]
            )
        return buf.getvalue()


def _stats(values: list[float]) -> tuple[float, float, int, int]:
    """Mean, SE, number of defined values and number of undefined (non-finite) ones."""
    v = np.array([x for x in values if np.isfinite(x)], dtype=float)
    undefined = len(values) - int(v.size)
    if v.size == 0:
        return float("nan"), float("nan"), 0, undefined
    se = float(v.std(ddof=1) / np.sqrt(v.size)) if v.size > 1 else float("nan")
    return float(v.mean()), se, int(v.size), undefined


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
    failed: dict[str, int] = {}
    for record in project.list_runs(definition.id):
        if record.status != "completed":
            failed[record.condition] = failed.get(record.condition, 0) + 1
    if rows:
        unit = Observable.parse(observable).unit(project.load_result(rows[0][0].id))
    mean = np.full(names.shape, np.nan)
    se = np.full(names.shape, np.nan)
    n = np.zeros(names.shape, dtype=int)
    n_undefined = np.zeros(names.shape, dtype=int)
    n_failed = np.zeros(names.shape, dtype=int)
    for idx in np.ndindex(names.shape):
        name = str(names[idx])
        mean[idx], se[idx], n[idx], n_undefined[idx] = _stats(by_condition.get(name, []))
        n_failed[idx] = failed.get(name, 0)
    cm, cse, cn, _ = _stats(by_condition.get(definition.control.name, []))
    return SweepGrid(
        experiment_id=definition.id,
        observable=str(Observable.parse(observable)),
        unit=unit,
        axes=definition.sweep or (),
        conditions=names,
        mean=mean,
        se=se,
        n=n,
        n_undefined=n_undefined,
        n_failed=n_failed,
        replicates=definition.replicates,
        control_mean=cm,
        control_se=cse,
        control_n=cn,
    )
