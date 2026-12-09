"""Performance baseline for the simulation core.

Random mass-action networks (1-2 reactants, 1-2 products per reaction; rate constants
log-uniform) are compiled and run with both molecular solvers. Reports compile time, RHS
evaluation cost, ODE wall time and SSA event throughput.

The agent-based engine is measured on the reference cell population (48 h), with the
medium's glucose scaled so that the population peaks at different sizes.

    python scripts/benchmarks/simulation_baseline.py [--sizes 10 100 1000]
        [--glucose 0.5 1 2] [--coupling 0 0.5] [--json out.json]

``--coupling 0`` is the coupled agent engine; a positive value is the operator-split
engine with that coupling step (hours).
"""

from __future__ import annotations

import argparse
import json
import platform
import time

import numpy as np

from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind


def random_network(n_reactions: int, *, counts: bool, seed: int = 0) -> ModelDefinition:
    rng = np.random.default_rng(seed)
    n_species = max(4, n_reactions // 2)
    model = ModelDefinition(f"random-{n_reactions}")
    species = [
        model.graph.add_entity(BiologicalEntity(entity_type="molecule", name=f"X{i}"))
        for i in range(n_species)
    ]
    for s in species:
        model.set_initial(
            s.id,
            Q(float(rng.integers(50, 200)), "molecules")
            if counts
            else Q(float(rng.uniform(1, 10)), "uM"),
        )
    for j in range(n_reactions):
        n_r, n_p = int(rng.integers(1, 3)), int(rng.integers(1, 3))
        picks = rng.choice(n_species, n_r + n_p, replace=False)
        reactants, products = picks[:n_r], picks[n_r:]
        k = float(10 ** rng.uniform(-3, -1))
        if counts:
            unit = "1/s"
        else:
            unit = "1/s" if n_r == 1 else "1/(uM*s)"
            if n_r == 2:
                unit = "1/(M*s)"
                k *= 1e6
        model.add_binding(
            MechanismBinding(
                label=f"r{j}",
                mechanism_key="vitalis.kinetics.mass_action",
                mechanism_version="1.0.0",
                ports={
                    "reactants": [PortBinding(entity_id=species[i].id) for i in reactants],
                    "products": [PortBinding(entity_id=species[i].id) for i in products],
                },
                parameters={"k": Q(k, unit)},
            )
        )
    return model


def bench(n: int) -> dict[str, float]:
    registry = default_registry()
    out: dict[str, float] = {"reactions": n}
    model = random_network(n, counts=False)
    t0 = time.perf_counter()
    compiled = compile_model(model, registry, Representation.CONCENTRATION)
    out["compile_s"] = time.perf_counter() - t0
    y = compiled.y0
    reps = max(20, 20000 // n)
    t0 = time.perf_counter()
    for _ in range(reps):
        compiled.rhs(0.0, y)
    out["rhs_us"] = (time.perf_counter() - t0) / reps * 1e6
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=1, rtol=1e-6)
    t0 = time.perf_counter()
    res = Simulation(compiled, cfg, seed=0).run()
    out["ode_run_s"] = time.perf_counter() - t0
    out["ode_rhs_evals"] = float(res.metadata["solver_statistics"]["rhs_evaluations"])

    cmodel = compile_model(random_network(n, counts=True), registry, Representation.COUNT)
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=1.0, observation_interval=1.0)
    t0 = time.perf_counter()
    res = Simulation(cmodel, cfg, seed=0).run()
    elapsed = time.perf_counter() - t0
    events = res.metadata["solver_statistics"]["events"]
    out["ssa_events"] = float(events)
    out["ssa_events_per_s"] = events / elapsed if elapsed else float("nan")
    return out


def bench_population(glucose_mM: float, coupling: float = 0.0) -> dict[str, float]:
    from vitalis.biology.cellular.examples import build_resource_limited_population
    from vitalis.simulation.factory import compile_for, create_simulation

    model = build_resource_limited_population()
    t0 = time.perf_counter()
    compiled = compile_for(
        model,
        default_registry(),
        Representation.CELL_POPULATION,
        initial_overrides={"Glucose": Q(glucose_mM, "mM")},
    )
    compile_s = time.perf_counter() - t0
    cfg = SolverConfiguration(
        kind=SolverKind.AGENT_BASED,
        t_end=48,
        observation_interval=0.5,
        time_unit="h",
        coupling_step=coupling or None,
    )
    t0 = time.perf_counter()
    res = create_simulation(compiled, cfg, seed=1).run()
    elapsed = time.perf_counter() - t0
    stats = res.metadata["solver_statistics"]
    events = res.final("Cells.divisions") + res.final("Cells.deaths")
    return {
        "glucose_mM": glucose_mM,
        "coupling_h": coupling,
        "compile_s": compile_s,
        "peak_cells": float(res.series("Cells.count").max()),
        "cell_events": events,
        "run_s": elapsed,
        "events_per_s": events / elapsed if elapsed else float("nan"),
        "rhs_evals": float(stats["rhs_evaluations"]),
        "restarts": float(stats["integrator_restarts"]),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[10, 100, 1000])
    ap.add_argument("--glucose", type=float, nargs="+", default=[0.5, 1.0, 2.0])
    ap.add_argument("--coupling", type=float, nargs="+", default=[0.0])
    ap.add_argument("--json")
    args = ap.parse_args()
    rows = [bench(n) for n in args.sizes]
    pop_rows = [bench_population(g, c) for c in args.coupling for g in args.glucose]
    print(f"platform: {platform.platform()} python {platform.python_version()}")
    print(
        f"{'reactions':>9} {'compile s':>10} {'rhs us':>10} {'ode s':>8} {'rhs evals':>10} "
        f"{'ssa events':>11} {'events/s':>10}"
    )
    for r in rows:
        print(
            f"{r['reactions']:>9.0f} {r['compile_s']:>10.3f} {r['rhs_us']:>10.1f} "
            f"{r['ode_run_s']:>8.2f} {r['ode_rhs_evals']:>10.0f} {r['ssa_events']:>11.0f} "
            f"{r['ssa_events_per_s']:>10.0f}"
        )
    print(
        f"\n{'coupling h':>10} {'glucose mM':>10} {'peak cells':>10} {'events':>8} {'run s':>7} "
        f"{'events/s':>9} {'rhs evals':>10} {'restarts':>9}"
    )
    for r in pop_rows:
        print(
            f"{r['coupling_h'] or 'coupled':>10} {r['glucose_mM']:>10g} "
            f"{r['peak_cells']:>10.0f} {r['cell_events']:>8.0f} "
            f"{r['run_s']:>7.2f} {r['events_per_s']:>9.0f} {r['rhs_evals']:>10.0f} "
            f"{r['restarts']:>9.0f}"
        )
    if args.json:
        with open(args.json, "w") as fh:
            json.dump({"molecular": rows, "agent_based": pop_rows}, fh, indent=2)


if __name__ == "__main__":
    main()
