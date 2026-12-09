"""Benchmarks for Hill-regulated synthesis and passive membrane transport."""

from __future__ import annotations

import numpy as np
import pytest

from vitalis.biology.cellular.examples import (
    PASSIVE,
    cellular,
    hill_synthesis,
    mass_action,
    population_scaffold,
    species,
)
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model, validate_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific


def gene_model(
    mode: str,
    regulator: float,
    unit: str,
    *,
    basal: float,
    vmax: float,
    K: float,
    n: float,
    kd: float,
    time: str = "s",
) -> ModelDefinition:
    model = ModelDefinition(f"hill {mode}")
    r = model.graph.add_entity(BiologicalEntity(entity_type=EntityType.PROTEIN, name="R"))
    p = model.graph.add_entity(BiologicalEntity(entity_type=EntityType.PROTEIN, name="P"))
    rate_unit = f"{unit}/{time}"
    model.add_binding(
        hill_synthesis(
            "expression",
            mode,
            product=p,
            regulator=r,
            basal=Q(basal, rate_unit),
            vmax=Q(vmax, rate_unit),
            K=Q(K, unit),
            n=Q(n, "1"),
        )
    )
    model.add_binding(mass_action("decay", [(p, 1)], [], Q(kd, f"1/{time}")))
    model.set_initial(r.id, Q(regulator, unit))
    model.set_initial(p.id, Q(0, unit))
    return model


def hill(x: float, K: float, n: float, mode: str) -> float:
    a = x**n / (K**n + x**n)
    return a if mode == "activation" else 1 - a


@pytest.mark.parametrize("mode", ["activation", "repression"])
@pytest.mark.parametrize("x", [0.0, 0.5, 2.0])
def test_hill_synthesis_relaxes_to_its_analytic_steady_state(mode: str, x: float) -> None:
    basal, vmax, K, n, kd = 0.1, 2.0, 1.0, 2.5, 0.5
    model = gene_model(mode, x, "uM", basal=basal, vmax=vmax, K=K, n=n, kd=kd)
    compiled = compile_model(model, default_registry(), Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5)
    res = Simulation(compiled, cfg, seed=0).run()
    assert res.status is SimulationStatus.COMPLETED, res.validation
    p_ss = (basal + vmax * hill(x, K, n, mode)) / kd
    np.testing.assert_allclose(
        res.series("P"), p_ss * (1 - np.exp(-kd * res.times)), rtol=1e-6, atol=1e-9
    )


def test_repressed_gene_copy_number_is_poisson() -> None:
    """Constant repressor: synthesis is a Poisson process, so P ~ Poisson(v / kd)."""
    x, K, n, basal, vmax, kd = 20.0, 10.0, 2.0, 0.2, 5.0, 0.1
    mean = (basal + vmax * hill(x, K, n, "repression")) / kd  # = 12
    model = gene_model("repression", x, "molecules", basal=basal, vmax=vmax, K=K, n=n, kd=kd)
    compiled = compile_model(model, default_registry(), Representation.COUNT)
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=80, observation_interval=80)
    finals = np.array([Simulation(compiled, cfg, seed=s).run().final("P") for s in range(400)])
    assert abs(finals.mean() - mean) < 4 * np.sqrt(mean / finals.size)
    assert 0.8 < finals.var(ddof=1) / finals.mean() < 1.25


def test_hill_units_are_checked() -> None:
    model = gene_model("activation", 1.0, "uM", basal=0.1, vmax=1, K=1, n=2, kd=1)
    binding = next(b for b in model.bindings.values() if b.label == "expression")
    binding.parameters["K"] = Q(1, "1/s")
    codes = validate_model(model, default_registry(), Representation.CONCENTRATION).codes()
    assert "units.inconsistent_rate_law" in codes


def test_vectorized_fluxes_equal_scalar_fluxes() -> None:
    model = gene_model("activation", 1.0, "uM", basal=0.1, vmax=2, K=0.7, n=2.3, kd=1)
    compiled = compile_model(model, default_registry(), Representation.CONCENTRATION)
    mech = next(m for m in compiled.mechanisms if m.setup.binding_ref == "expression")
    X = np.random.default_rng(1).uniform(0, 3e-3, size=(50, len(compiled.variables)))
    batched = mech.flux_batch(X)
    np.testing.assert_array_equal(batched, [mech.flux(row) for row in X])


def test_passive_transport_equilibrates_exactly_and_conserves_amount() -> None:
    """d(out - in)/dt = -k (1 + V_cells/V_env) (out - in); amount is conserved."""
    k, n, v_cell, v_env = 0.8, 10, 50.0, 2000.0  # 1/h, cells, fL, fL
    model, pop, cell, env = population_scaffold("transport", environment_volume=Q(v_env, "fL"))
    assert env is not None
    out, inside = species(model, env, "Drug"), species(model, cell, "Drug_in")
    model.add_binding(
        cellular(
            "diffusion",
            PASSIVE,
            {
                "external": [PortBinding(entity_id=out.id)],
                "internal": [PortBinding(entity_id=inside.id)],
            },
            rate=Q(k, "1/h"),
        )
    )
    model.set_initial(pop.id, Q(n, "cells"), "count")
    model.set_initial(cell.id, Q(v_cell, "fL"), "volume")
    model.set_initial(out.id, Q(1, "mM"))
    model.set_initial(inside.id, Q(0, "mM"))
    compiled = compile_for(model, default_registry(), Representation.CELL_POPULATION)
    cfg = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=5, observation_interval=0.25, time_unit="h"
    )
    res = create_simulation(compiled, cfg, seed=0).run()
    assert res.status is SimulationStatus.COMPLETED, res.validation
    o, i = res.series("Drug"), res.series("Drug_in (mean)")
    ratio = n * v_cell / v_env
    np.testing.assert_allclose(o - i, np.exp(-k * (1 + ratio) * res.times), rtol=1e-6)
    np.testing.assert_allclose(o * v_env + i * n * v_cell, v_env, rtol=1e-9)
    lam = k * (1 + ratio)
    np.testing.assert_allclose(o, (1 + ratio * np.exp(-lam * res.times)) / (1 + ratio), rtol=1e-6)
