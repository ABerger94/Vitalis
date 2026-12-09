"""Local sensitivity analysis by central finite differences.

The normalized (logarithmic) sensitivity coefficient of observable Y with respect to
parameter p is  S = d ln Y / d ln p = (p / Y) dY/dp,  estimated as

    S ~= [Y(p (1+h)) - Y(p (1-h))] / (2 h Y(p))

Stochastic models (discrete counts, cell populations) are evaluated over R replicate
seeds with common random numbers: replicate r uses the same seed for its baseline, up
and down runs, so most noise cancels in the difference. The derivative is estimated per
replicate and averaged. The normalized coefficient is a ratio of two replicate means,
S = p * mean(dY/dp) / mean(Y), and both are noisy and correlated; its standard error is
the delta-method (linearized ratio) estimate from the paired per-seed values

    z_r = (p / mean(Y)) * (d_r - S/p * Y_r),    SE(S) = sd(z) / sqrt(R)

which includes baseline variability and its covariance with the derivative. A larger default
step (5%) is used for stochastic models, because tiny steps in a discrete-event model
mostly measure noise (a change can reorder events). Results remain estimates.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

import numpy as np
from pydantic import BaseModel, Field

from vitalis.discovery.metrics import Observable
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity
from vitalis.simulation.events import Intervention
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers.base import SolverConfiguration


class SensitivityEntry(BaseModel):
    parameter: str
    value: float
    unit: str
    observable: str
    baseline: float
    normalized: float  # d ln Y / d ln p
    absolute: float  # dY/dp in observable units per parameter unit
    #: Standard error of ``normalized`` over replicates (None for a single run).
    normalized_se: float | None = None


#: Default relative steps: deterministic models vs stochastic (discrete-event) models.
DETERMINISTIC_STEP = 1e-3
STOCHASTIC_STEP = 0.05
STOCHASTIC_REPRESENTATIONS = frozenset(
    {Representation.COUNT, Representation.CELL_POPULATION, Representation.UNIT_POPULATION}
)


class SensitivityReport(BaseModel):
    observables: list[str]
    relative_step: float
    entries: list[SensitivityEntry]
    seeds: list[int] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)

    def ranked(self, observable: str) -> list[SensitivityEntry]:
        rows = [e for e in self.entries if e.observable == observable]
        return sorted(rows, key=lambda e: -abs(e.normalized) if math.isfinite(e.normalized) else 0)


def model_parameters(model: ModelDefinition) -> dict[str, Quantity]:
    """Every overridable parameter: ``<binding>.<parameter>`` for mechanisms and
    ``<bridge label>.<parameter>`` for scale-bridge mappings."""
    params = {
        f"{b.ref}.{name}": q
        for b in sorted(model.bindings.values(), key=lambda b: b.ref)
        for name, q in b.parameters.items()
    }
    for bridge in sorted(model.bridges.values(), key=lambda b: b.label):
        for name, q in bridge.mapping.parameters.items():
            params[f"{bridge.label}.{name}"] = q
    return params


def initial_values(model: ModelDefinition) -> dict[str, Quantity]:
    """Every initial value as ``<entity name>:<variable>``. Local sensitivity takes these
    as targets when they are named explicitly (they are not in the default set)."""
    out: dict[str, Quantity] = {}
    for ic in model.initial_conditions:
        if model.graph.has_entity(ic.entity_id):
            out[f"{model.graph.get_entity(ic.entity_id).name}:{ic.variable}"] = ic.value
    return out


def ratio_sensitivity(
    derivatives: np.ndarray, baselines: np.ndarray, value: float
) -> tuple[float, float | None]:
    """Normalized sensitivity ``value * mean(d) / mean(y)`` from paired per-replicate
    derivatives ``d`` and baselines ``y``, with its delta-method standard error (None for
    a single replicate). Returns NaN when the mean baseline is zero."""
    d = np.asarray(derivatives, dtype=float)
    y = np.asarray(baselines, dtype=float)
    if d.shape != y.shape or d.ndim != 1 or d.size == 0:
        raise ValueError("derivatives and baselines must be equal-length 1-D arrays")
    y_mean = float(y.mean())
    if y_mean == 0:
        return float("nan"), None
    d_mean = float(d.mean())
    normalized = value * d_mean / y_mean
    if d.size < 2:
        return normalized, None
    z = (value / y_mean) * (d - (d_mean / y_mean) * y)
    return normalized, float(z.std(ddof=1) / math.sqrt(d.size))


def default_step(representation: Representation) -> float:
    return STOCHASTIC_STEP if representation in STOCHASTIC_REPRESENTATIONS else DETERMINISTIC_STEP


def local_sensitivity(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation,
    solver: SolverConfiguration,
    observables: list[str],
    *,
    parameters: list[str] | None = None,
    base_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
    interventions: tuple[Intervention, ...] = (),
    relative_step: float | None = None,
    seed: int = 0,
    seeds: Sequence[int] | None = None,
) -> SensitivityReport:
    """Normalized local sensitivities. ``seeds`` (replicates with common random numbers)
    takes precedence over ``seed``; the step defaults by representation. ``parameters``
    may also name initial values (``<entity>:<variable>``, see :func:`initial_values`)."""
    step = default_step(representation) if relative_step is None else relative_step
    if not 0 < step < 0.5:
        raise ValueError("relative_step must be in (0, 0.5)")
    seed_list = [int(x) for x in seeds] if seeds else [int(seed)]
    obs = [Observable.parse(o) for o in observables]
    base_params = {**model_parameters(model), **(base_overrides or {})}
    base_initial = {**initial_values(model), **(initial_overrides or {})}
    targets = parameters or list(base_params)
    unknown = [p for p in targets if p not in base_params and p not in base_initial]
    if unknown:
        raise KeyError(f"unknown parameters: {unknown}")

    def evaluate(overrides: dict[str, Quantity]) -> np.ndarray:
        """Observables per replicate: array (n_seeds, n_observables)."""
        params = {k: q for k, q in overrides.items() if k not in base_initial}
        initial = {
            **dict(initial_overrides or {}),
            **{k: q for k, q in overrides.items() if k in base_initial},
        }
        compiled = compile_for(
            model,
            registry,
            representation,
            parameter_overrides=params,
            initial_overrides=initial or None,
        )
        rows = []
        for sd in seed_list:
            result = create_simulation(compiled, solver, seed=sd, interventions=interventions).run()
            if result.status is not SimulationStatus.COMPLETED:
                raise RuntimeError(f"sensitivity evaluation failed: {result.validation}")
            rows.append([o.evaluate(result) for o in obs])
        return np.array(rows, dtype=float)

    base_overrides_all = dict(base_overrides or {})
    baseline = evaluate(base_overrides_all)
    y0_mean = baseline.mean(axis=0)
    entries: list[SensitivityEntry] = []
    for ref in targets:
        q = base_params[ref] if ref in base_params else base_initial[ref]
        if q.value == 0:
            for j, o in enumerate(obs):
                entries.append(
                    SensitivityEntry(
                        parameter=ref,
                        value=0.0,
                        unit=q.unit,
                        observable=str(o),
                        baseline=float(y0_mean[j]),
                        normalized=float("nan"),
                        absolute=float("nan"),
                    )
                )
            continue
        up = evaluate(
            {**base_overrides_all, ref: q.model_copy(update={"value": q.value * (1 + step)})}
        )
        down = evaluate(
            {**base_overrides_all, ref: q.model_copy(update={"value": q.value * (1 - step)})}
        )
        derivatives = (up - down) / (2 * step * q.value)  # per replicate
        for j, o in enumerate(obs):
            y0 = float(y0_mean[j])
            absolute = float(derivatives[:, j].mean())
            normalized, se = ratio_sensitivity(derivatives[:, j], baseline[:, j], q.value)
            entries.append(
                SensitivityEntry(
                    parameter=ref,
                    value=q.value,
                    unit=q.unit,
                    observable=str(o),
                    baseline=y0,
                    normalized=normalized,
                    absolute=absolute,
                    normalized_se=se,
                )
            )
    r = len(seed_list)
    notes = [f"central differences with relative step {step:g}"]
    if representation in STOCHASTIC_REPRESENTATIONS:
        notes.append(
            f"stochastic model: {r} replicate(s) with common random numbers"
            + (
                "; delta-method standard error includes baseline noise"
                if r > 1
                else "; no standard error from a single replicate"
            )
        )
    return SensitivityReport(
        observables=[str(o) for o in obs],
        relative_step=step,
        entries=entries,
        seeds=seed_list,
        notes=notes,
    )


def sensitivity_for_experiment(
    project_root: str,
    experiment_id: str,
    observables: list[str],
    relative_step: float | None = None,
    parameters: list[str] | None = None,
    replicates: int | None = None,
) -> SensitivityReport:
    """Sensitivity around an experiment's control condition (worker-process entry point).

    Stochastic experiments use the experiment's replicate seeds (``replicates`` overrides
    how many, drawn from the same base seed)."""
    from vitalis.application.projects import Project

    with Project.open(project_root) as project:
        definition = project.load_experiment(experiment_id)
        if replicates is not None:
            definition = definition.model_copy(update={"replicates": replicates})
        model = project.load_model(definition.model_id, definition.model_version)
        control = definition.control
        return local_sensitivity(
            model,
            project.registry,
            definition.representation,
            definition.solver,
            observables,
            base_overrides=control.parameter_overrides,
            initial_overrides=control.initial_overrides,
            interventions=control.interventions,
            relative_step=relative_step,
            parameters=parameters,
            seeds=(
                definition.replicate_seeds()
                if definition.representation in STOCHASTIC_REPRESENTATIONS
                else definition.replicate_seeds()[:1]
            ),
        )
