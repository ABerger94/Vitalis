"""Unit tests for scale bridges, population compilation and their persistence."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from vitalis.application.model_diff import diff_models
from vitalis.biology.cellular.examples import (
    DEATH,
    GROWTH,
    UPTAKE,
    build_resource_limited_population,
    cellular,
    population_scaffold,
    species,
)
from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
from vitalis.data.results_store import (
    ResultIntegrityError,
    companion_path,
    read_result,
    write_result,
)
from vitalis.discovery.sensitivity import model_parameters
from vitalis.domain.bridges import (
    BridgeAggregation,
    BridgeMapping,
    CompiledMapping,
    MappingKind,
    ScaleBridge,
)
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model, validate_model
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.solvers.base import (
    AGENT_DEFAULT_METHOD,
    SolverConfiguration,
    SolverKind,
)

POP = Representation.CELL_POPULATION


def codes(model: ModelDefinition) -> set[str]:
    return validate_model(model, default_registry(), POP).codes()


def hill(**overrides: object) -> BridgeMapping:
    params = {"baseline": Q(0, "1/h"), "amplitude": Q(1, "1/h"), "K": Q(1, "mM"), "n": Q(2, "1")}
    params.update(overrides)  # type: ignore[arg-type]
    return BridgeMapping(kind=MappingKind.HILL, parameters=params)


# -- mappings -------------------------------------------------------------------------------
def test_hill_mappings_are_exact() -> None:
    m = CompiledMapping(hill())
    x = np.array([0.0, 1.0, 3.0])  # SI (mol/m^3): 0, 1, 3 mM
    np.testing.assert_allclose(m(x) * 3600, [0.0, 0.5, 0.9])
    rep = CompiledMapping(
        BridgeMapping(kind=MappingKind.HILL_REPRESSION, parameters=hill().parameters)
    )
    np.testing.assert_allclose(rep(x) * 3600, [1.0, 0.5, 0.1])
    lin = CompiledMapping(
        BridgeMapping(
            kind=MappingKind.LINEAR,
            parameters={"intercept": Q(1, "1/s"), "slope": Q(2, "1/(mM*s)")},
        )
    )
    np.testing.assert_allclose(lin(np.array([0.0, 2.0])), [1.0, 5.0])


@pytest.mark.parametrize(
    "params",
    [
        {"n": Q(-1, "1")},
        {"K": Q(0, "mM")},
        {"n": Q(2, "mM")},
    ],
)
def test_invalid_mapping_parameters_are_rejected(params: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        hill(**params)


def test_mapping_requires_its_parameters() -> None:
    with pytest.raises(ValueError):
        BridgeMapping(kind=MappingKind.HILL, parameters={"K": Q(1, "mM")})


# -- compilation and validation -------------------------------------------------------------
def test_reference_population_model_compiles() -> None:
    model = build_resource_limited_population()
    report = validate_model(model, default_registry(), POP)
    assert report.is_valid, report
    compiled = compile_for(model, default_registry(), POP)
    assert compiled.initial_cells == 20  # type: ignore[union-attr]
    assert len(compiled.bridges) == 2  # type: ignore[union-attr]


def test_population_model_is_not_a_molecular_model() -> None:
    model = build_resource_limited_population()
    assert (
        "bridge.unsupported_representation"
        in validate_model(model, default_registry(), Representation.CONCENTRATION).codes()
    )
    with pytest.raises(ValueError):
        compile_model(model, default_registry(), POP)


def test_missing_cell_count_is_reported() -> None:
    model, _pop, cell, _env = population_scaffold("x", environment=None)
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    assert "initial.missing" in codes(model)


def test_bridge_to_a_fixed_parameter_is_rejected() -> None:
    model = build_resource_limited_population()
    uptake = next(b for b in model.bindings.values() if b.label == "uptake")
    atp = model.graph.resolve_entity("ATP")
    model.add_bridge(
        ScaleBridge(
            label="ATP -> km",
            source=PortBinding(entity_id=atp.id),
            target_binding_id=uptake.id,
            target_parameter="km",
            mapping=BridgeMapping(
                kind=MappingKind.HILL,
                parameters={
                    "baseline": Q(0.1, "mM"),
                    "amplitude": Q(1, "mM"),
                    "K": Q(1, "mM"),
                    "n": Q(1, "1"),
                },
            ),
        )
    )
    assert "bridge.target_not_bridgeable" in codes(model)


def test_bridge_and_value_for_the_same_parameter_conflict() -> None:
    model = build_resource_limited_population()
    growth = next(b for b in model.bindings.values() if b.label == "growth")
    growth.parameters["mu_max"] = Q(1, "1/h")
    assert "bridge.parameter_conflict" in codes(model)


def test_bridge_units_must_match_the_source() -> None:
    model = build_resource_limited_population()
    br = next(b for b in model.bridges.values() if b.label == "ATP -> growth rate")
    model.bridges[br.id] = br.model_copy(update={"mapping": hill(K=Q(1, "fL"))})
    assert "bridge.units" in codes(model)


def test_shared_aggregation_requires_an_environment_source() -> None:
    model = build_resource_limited_population()
    br = next(b for b in model.bridges.values() if b.label == "ATP -> growth rate")
    model.bridges[br.id] = br.model_copy(update={"aggregation": BridgeAggregation.SHARED})
    assert "bridge.aggregation" in codes(model)


def test_cell_rule_ports_must_be_in_the_right_compartment() -> None:
    model, pop, cell, env = population_scaffold("x")
    assert env is not None
    out, inside = species(model, env, "S"), species(model, cell, "S_in")
    model.add_binding(
        cellular(
            "uptake",
            UPTAKE,
            {
                "external": [PortBinding(entity_id=inside.id)],
                "internal": [PortBinding(entity_id=out.id)],
            },
            vmax=Q(1, "mM/h"),
            km=Q(1, "mM"),
        )
    )
    model.set_initial(pop.id, Q(1, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    model.set_initial(out.id, Q(1, "mM"))
    model.set_initial(inside.id, Q(0, "mM"))
    assert "population.port_location" in codes(model)


def test_growth_needs_a_volume_port() -> None:
    model, pop, cell, _env = population_scaffold("x", environment=None)
    s = species(model, cell, "S")
    model.add_binding(
        cellular(
            "growth",
            GROWTH,
            {"cell": [PortBinding(entity_id=s.id)]},
            mu_max=Q(1, "1/h"),
            ks=Q(1, "mM"),
            cost=Q(0, "mM"),
        )
    )
    model.set_initial(pop.id, Q(1, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    model.set_initial(s.id, Q(1, "mM"))
    assert "mechanism.port_entity_type" in codes(model)


# -- solver configuration -------------------------------------------------------------------
def test_agent_runs_default_to_an_explicit_integrator() -> None:
    cfg = SolverConfiguration(kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=1)
    assert cfg.method == AGENT_DEFAULT_METHOD
    assert "max_agents" not in cfg.model_dump()
    explicit = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=1, method="LSODA"
    )
    assert explicit.method == "LSODA"
    assert (
        SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1).method == "LSODA"
    )


def test_max_agents_stops_runaway_growth() -> None:
    model, pop, cell, _env = population_scaffold("x", environment=None)
    vol = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(
        cellular(
            "growth", GROWTH, {"cell": vol}, mu_max=Q(2, "1/h"), ks=Q(1, "mM"), cost=Q(0, "mM")
        )
    )
    from vitalis.biology.cellular.examples import DIVISION

    model.add_binding(
        cellular(
            "division",
            DIVISION,
            {"cell": vol},
            volume_threshold=Q(100, "fL"),
            partition_cv=Q(0, "1"),
        )
    )
    model.set_initial(pop.id, Q(4, "cells"), "count")
    model.set_initial(cell.id, Q(60, "fL"), "volume")
    compiled = compile_for(model, default_registry(), POP)
    cfg = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=10, observation_interval=1, time_unit="h", max_agents=50
    )
    result = create_simulation(compiled, cfg, seed=1).run()
    assert result.status.value == "failed"
    assert "solver.failed" in result.validation.codes()


# -- documents, diff, sensitivity, storage --------------------------------------------------
def test_models_without_bridges_keep_their_document_and_hash() -> None:
    model = build_enzyme_kinetics_model()
    assert "bridges" not in model.to_document()
    copy = ModelDefinition.from_document(model.to_document())
    assert copy.content_hash() == model.content_hash()


def test_bridges_round_trip_through_documents() -> None:
    model = build_resource_limited_population()
    copy = ModelDefinition.from_document(model.to_document())
    assert copy.content_hash() == model.content_hash()
    assert {b.label for b in copy.bridges.values()} == {b.label for b in model.bridges.values()}


def test_diff_reports_bridge_changes() -> None:
    old = build_resource_limited_population()
    new = old.next_version()
    br = next(b for b in new.bridges.values() if b.label == "ATP -> growth rate")
    new.bridges[br.id] = br.model_copy(update={"mapping": hill(K=Q(2, "mM"))})
    changes = [c for c in diff_models(old, new).changes if c.section == "bridge"]
    assert len(changes) == 1 and changes[0].kind == "changed"
    assert "'ATP -> growth rate'" in changes[0].subject


def test_bridge_parameters_are_sensitivity_parameters() -> None:
    params = model_parameters(build_resource_limited_population())
    assert "ATP -> growth rate.amplitude" in params
    assert "glycolysis.k" in params


def test_unique_bridge_labels() -> None:
    model = build_resource_limited_population()
    br = next(iter(model.bridges.values()))
    with pytest.raises(ValueError):
        model.add_bridge(br.model_copy(update={"id": __import__("uuid").uuid4()}))


def test_per_cell_data_is_stored_and_verified(tmp_path: Path) -> None:
    model, pop, cell, _env = population_scaffold("x", environment=None)
    vol = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(cellular("death", DEATH, {"cell": vol}, hazard=Q(0.5, "1/h")))
    model.set_initial(pop.id, Q(30, "cells"), "count")
    model.set_initial(cell.id, Q(60, "fL"), "volume")
    compiled = compile_for(model, default_registry(), POP)
    cfg = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=4, observation_interval=1, time_unit="h"
    )
    result = create_simulation(compiled, cfg, seed=2).run()
    path = tmp_path / "run.parquet"
    write_result(path, result)
    loaded = read_result(path)
    assert loaded.data_hash() == result.data_hash()
    assert loaded.agents is not None
    assert list(loaded.agents.lineage["fate"]) == list(result.agents.lineage["fate"])  # type: ignore[union-attr]
    companion_path(path, "lineage").unlink()
    with pytest.raises(ResultIntegrityError):
        read_result(path)


@pytest.mark.parametrize(
    ("override", "hint"),
    [("Cells", "'Cells:count'"), ("Cells:bogus", "'Cells:count'"), ("Medium:volume", "none")],
)
def test_population_initial_override_must_name_a_state_variable(override: str, hint: str) -> None:
    """Previously ignored without error, so an experiment condition with a typo silently ran
    the unmodified model."""
    from vitalis.domain.validation import ModelValidationError

    with pytest.raises(ModelValidationError, match=rf"override\.unknown_variable.*{hint}"):
        compile_for(
            build_resource_limited_population(),
            default_registry(),
            Representation.CELL_POPULATION,
            initial_overrides={override: Q(5, "cells")},
        )
