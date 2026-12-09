"""Choose the compiler and engine for a model's representation.

Molecular representations (continuous concentration, discrete count) compile to a
:class:`CompiledModel` run by :class:`Simulation`; the cell-population representation
compiles to a :class:`CompiledPopulation` run by :class:`PopulationSimulation`; the
unit-population representation compiles to a :class:`CompiledUnitPopulation` run by
:class:`UnitSimulation`.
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
from vitalis.simulation.units.compiler import CompiledUnitPopulation, compile_unit_model
from vitalis.simulation.units.engine import UnitSimulation

#: Solver kinds that can execute each representation.
COMPATIBLE_SOLVERS: dict[Representation, frozenset[SolverKind]] = {
    Representation.CONCENTRATION: frozenset({SolverKind.ODE}),
    Representation.COUNT: frozenset({SolverKind.STOCHASTIC_SSA}),
    Representation.CELL_POPULATION: frozenset({SolverKind.AGENT_BASED}),
    Representation.UNIT_POPULATION: frozenset({SolverKind.UNIT_EVENTS}),
}

DEFAULT_SOLVER: dict[Representation, SolverKind] = {
    Representation.CONCENTRATION: SolverKind.ODE,
    Representation.COUNT: SolverKind.STOCHASTIC_SSA,
    Representation.CELL_POPULATION: SolverKind.AGENT_BASED,
    Representation.UNIT_POPULATION: SolverKind.UNIT_EVENTS,
}


def suggested_representation(model: ModelDefinition) -> Representation:
    """The representation a model's structure calls for: unit population when an entity
    declares a categorical state, cell population when it has a population, otherwise
    continuous concentrations. A suggestion only; the user chooses."""
    from vitalis.domain.entities import EntityType, StateKind

    entities = list(model.graph.entities)
    if any(
        spec.kind is StateKind.CATEGORICAL for e in entities for spec in e.state_schema.values()
    ):
        return Representation.UNIT_POPULATION
    if any(e.entity_type == EntityType.POPULATION for e in entities):
        return Representation.CELL_POPULATION
    return Representation.CONCENTRATION


def compile_for(
    model: ModelDefinition,
    registry: MechanismRegistry,
    representation: Representation,
    *,
    parameter_overrides: Mapping[str, Quantity] | None = None,
    initial_overrides: Mapping[str, Quantity] | None = None,
) -> CompiledModel | CompiledPopulation | CompiledUnitPopulation:
    """Compile for ``representation`` or raise :class:`ModelValidationError`."""
    if representation is Representation.UNIT_POPULATION:
        report, units = compile_unit_model(
            model,
            registry,
            parameter_overrides=parameter_overrides,
            initial_overrides=initial_overrides,
        )
        report.raise_if_invalid(f"model '{model.name}' v{model.version}")
        assert units is not None
        return units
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
    compiled: CompiledModel | CompiledPopulation | CompiledUnitPopulation,
    configuration: SolverConfiguration,
    *,
    seed: int | None = None,
    simulation_id: UUID | None = None,
    interventions: Sequence[Intervention] = (),
) -> Simulation | PopulationSimulation | UnitSimulation:
    if configuration.kind not in COMPATIBLE_SOLVERS[compiled.representation]:
        raise ValueError(
            f"solver '{configuration.kind.value}' cannot run the "
            f"'{compiled.representation.value}' representation"
        )
    if isinstance(compiled, CompiledUnitPopulation):
        return UnitSimulation(
            compiled,
            configuration,
            seed=seed,
            simulation_id=simulation_id,
            interventions=interventions,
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
