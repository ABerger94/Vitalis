"""Choose the compiler and engine for a model's representation.

Molecular representations (continuous concentration, discrete count) compile to a
:class:`CompiledModel` run by :class:`Simulation`; the cell-population representation
compiles to a :class:`CompiledPopulation` run by :class:`PopulationSimulation`.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from uuid import UUID

from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity
from vitalis.simulation.agents.compiler import CompiledPopulation, compile_population_model
from vitalis.simulation.agents.engine import PopulationSimulation
from vitalis.simulation.compiler import CompiledModel, compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.events import Intervention
from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

#: Solver kinds that can execute each representation.
COMPATIBLE_SOLVERS: dict[Representation, frozenset[SolverKind]] = {
    Representation.CONCENTRATION: frozenset({SolverKind.ODE}),
    Representation.COUNT: frozenset({SolverKind.STOCHASTIC_SSA}),
    Representation.CELL_POPULATION: frozenset({SolverKind.AGENT_BASED}),
}

DEFAULT_SOLVER: dict[Representation, SolverKind] = {
    Representation.CONCENTRATION: SolverKind.ODE,
    Representation.COUNT: SolverKind.STOCHASTIC_SSA,
    Representation.CELL_POPULATION: SolverKind.AGENT_BASED,
}


def compile_for(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> CompiledModel | CompiledPopulation:
    """Compile for ``representation`` or raise :class:`ModelValidationError`."""
    if representation is Representation.CELL_POPULATION:
        report, compiled = compile_population_model(
            model,
            registry,
            parameter_overrides=parameter_overrides,
            initial_overrides=initial_overrides,
        )
        report.raise_if_invalid(f"model '{model.name}' v{model.version}")
        assert compiled is not None
        return compiled
    return compile_model(
        model,
        registry,
        representation,
        parameter_overrides=parameter_overrides,
        initial_overrides=initial_overrides,
    )


def create_simulation(
    compiled: CompiledModel | CompiledPopulation,
    configuration: SolverConfiguration,
    *,
    seed: int | None = None,
    simulation_id: UUID | None = None,
    interventions: Sequence[Intervention] = (),
) -> Simulation | PopulationSimulation:
    if configuration.kind not in COMPATIBLE_SOLVERS[compiled.representation]:
        raise ValueError(
            f"solver '{configuration.kind.value}' cannot run the "
            f"'{compiled.representation.value}' representation"
        )
    if isinstance(compiled, CompiledPopulation):
        return PopulationSimulation(
            compiled,
            configuration,
            seed=seed,
            simulation_id=simulation_id,
            interventions=interventions,
        )
    return Simulation(
        compiled, configuration, seed=seed, simulation_id=simulation_id, interventions=interventions
    )
