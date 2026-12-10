"""A thin evaluator that turns a model + solver into a ``predict`` callable.

The A8 discovery algorithms (global sensitivity, uncertainty propagation, robustness, …)
are written against a pure ``predict`` abstraction — a function from a point in parameter
space to a dict of observable values — so they can be tested with cheap analytic
surrogates and reused unchanged on the real model. :class:`ModelEvaluator` is the bridge
to the real model: it compiles the model once per point and averages observables over
replicate seeds with common random numbers, exactly as the sensitivity module does.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

from vitalis.discovery.metrics import Observable
from vitalis.discovery.sensitivity import initial_values, model_parameters
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity
from vitalis.simulation.events import Intervention
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers.base import SolverConfiguration

#: A point in parameter space is ``{handle: float}`` (handles as in model_parameters /
#: initial_values); the evaluator maps it to ``{observable: float}``.
Point = Mapping[str, float]
Prediction = dict[str, float]


@dataclass(frozen=True)
class ModelEvaluator:
    """Evaluate observables at a point in parameter space, averaged over seeds."""

    model: ModelDefinition
    registry: MechanismRegistry
    representation: Representation
    solver: SolverConfiguration
    observables: tuple[str, ...]
    base_overrides: Mapping[str, Quantity] = ()  # type: ignore[assignment]
    initial_overrides: Mapping[str, Quantity] = ()  # type: ignore[assignment]
    interventions: tuple[Intervention, ...] = ()
    seeds: tuple[int, ...] = (0,)

    def _base_params(self) -> dict[str, Quantity]:
        return {**model_parameters(self.model), **dict(self.base_overrides)}

    def _base_initial(self) -> dict[str, Quantity]:
        return {**initial_values(self.model), **dict(self.initial_overrides)}

    def predict(self, point: Point | None = None) -> Prediction:
        """Observable means at ``point`` (a subset of handles; the rest keep their
        model/base value). Unknown handles raise ``KeyError``."""
        point = dict(point or {})
        base_params = self._base_params()
        base_initial = self._base_initial()
        unknown = [h for h in point if h not in base_params and h not in base_initial]
        if unknown:
            raise KeyError(f"unknown parameter handles: {unknown}")
        params = dict(self.base_overrides)
        initial = dict(self.initial_overrides)
        for handle, value in point.items():
            ref = base_params.get(handle, base_initial.get(handle))
            assert ref is not None
            updated = ref.model_copy(update={"value": float(value)})
            if handle in base_params:
                params[handle] = updated
            else:
                initial[handle] = updated
        compiled = compile_for(
            self.model,
            self.registry,
            self.representation,
            parameter_overrides=params or None,
            initial_overrides=initial or None,
        )
        obs = [Observable.parse(o) for o in self.observables]
        rows = []
        for sd in self.seeds:
            result = create_simulation(
                compiled, self.solver, seed=sd, interventions=self.interventions
            ).run()
            if result.status is not SimulationStatus.COMPLETED:
                raise RuntimeError(f"evaluation failed at seed {sd}: {result.validation}")
            rows.append([o.evaluate(result) for o in obs])
        means = np.asarray(rows, dtype=float).mean(axis=0)
        return {str(o): float(m) for o, m in zip(obs, means, strict=True)}

    def nominal(self) -> dict[str, float]:
        """The nominal value of every overridable parameter handle (not initial values)."""
        return {h: q.value for h, q in self._base_params().items()}


def sample_seeds(base_seed: int, n: int) -> tuple[int, ...]:
    """Deterministic replicate seeds (common-random-number style) from a base seed."""
    children = np.random.SeedSequence(base_seed).spawn(n)
    return tuple(int(c.generate_state(1, dtype=np.uint64)[0] >> np.uint64(1)) for c in children)


__all__ = ["ModelEvaluator", "Point", "Prediction", "sample_seeds"]
