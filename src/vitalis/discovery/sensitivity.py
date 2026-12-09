"""Local sensitivity analysis by central finite differences.

The normalized (logarithmic) sensitivity coefficient of observable Y with respect to
parameter p is  S = d ln Y / d ln p = (p / Y) dY/dp,  estimated as

    S ~= [Y(p (1+h)) - Y(p (1-h))] / (2 h Y(p))

Stochastic models are evaluated with common random numbers (the same seed for every
perturbation) to reduce estimator variance; results remain estimates.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from pydantic import BaseModel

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


class SensitivityReport(BaseModel):
    observables: list[str]
    relative_step: float
    entries: list[SensitivityEntry]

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
    relative_step: float = 1e-3,
    seed: int = 0,
) -> SensitivityReport:
    if not 0 < relative_step < 0.5:
        raise ValueError("relative_step must be in (0, 0.5)")
    obs = [Observable.parse(o) for o in observables]
    base_params = {**model_parameters(model), **(base_overrides or {})}
    targets = parameters or list(base_params)
    unknown = [p for p in targets if p not in base_params]
    if unknown:
        raise KeyError(f"unknown parameters: {unknown}")

    def evaluate(overrides: dict[str, Quantity]) -> list[float]:
        compiled = compile_for(
            model,
            registry,
            representation,
            parameter_overrides=overrides,
            initial_overrides=initial_overrides,
        )
        result = create_simulation(compiled, solver, seed=seed, interventions=interventions).run()
        if result.status is not SimulationStatus.COMPLETED:
            raise RuntimeError(f"sensitivity evaluation failed: {result.validation}")
        return [o.evaluate(result) for o in obs]

    base_overrides_all = dict(base_overrides or {})
    baseline = evaluate(base_overrides_all)
    entries: list[SensitivityEntry] = []
    for ref in targets:
        q = base_params[ref]
        if q.value == 0:
            for o, y0 in zip(obs, baseline, strict=True):
                entries.append(
                    SensitivityEntry(
                        parameter=ref,
                        value=0.0,
                        unit=q.unit,
                        observable=str(o),
                        baseline=y0,
                        normalized=float("nan"),
                        absolute=float("nan"),
                    )
                )
            continue
        up = evaluate(
            {
                **base_overrides_all,
                ref: q.model_copy(update={"value": q.value * (1 + relative_step)}),
            }
        )
        down = evaluate(
            {
                **base_overrides_all,
                ref: q.model_copy(update={"value": q.value * (1 - relative_step)}),
            }
        )
        for o, y0, yu, yd in zip(obs, baseline, up, down, strict=True):
            absolute = (yu - yd) / (2 * relative_step * q.value)
            normalized = absolute * q.value / y0 if y0 != 0 else float("nan")
            entries.append(
                SensitivityEntry(
                    parameter=ref,
                    value=q.value,
                    unit=q.unit,
                    observable=str(o),
                    baseline=y0,
                    normalized=normalized,
                    absolute=absolute,
                )
            )
    return SensitivityReport(
        observables=[str(o) for o in obs], relative_step=relative_step, entries=entries
    )


def sensitivity_for_experiment(
    project_root: str, experiment_id: str, observables: list[str], relative_step: float = 1e-3
) -> SensitivityReport:
    """Sensitivity around an experiment's control condition (worker-process entry point)."""
    from vitalis.application.projects import Project

    with Project.open(project_root) as project:
        definition = project.load_experiment(experiment_id)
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
            seed=definition.replicate_seeds()[0],
        )
