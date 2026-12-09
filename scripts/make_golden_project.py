"""Regenerate the golden project used by tests/integration/test_golden_project.py.

The golden project is a small saved project, frozen in the repository, that later versions
must still open, verify and reproduce. Regenerate it ONLY for a deliberate, documented
change to numerical results or storage format (record why in the sprint plan); otherwise
the compatibility test is meaningless.

    python scripts/make_golden_project.py tests/data/golden_project
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition
from vitalis.application.projects import Project
from vitalis.biology.cellular.examples import build_stress_response_population
from vitalis.biology.molecular.examples import build_birth_death_model, build_enzyme_kinetics_model
from vitalis.domain.provenance import numpy_simd_dispatch
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.events import Intervention
from vitalis.simulation.solvers import SolverConfiguration, SolverKind


def build(root: Path) -> None:
    if root.exists():
        shutil.rmtree(root)
    with Project.create(root, "golden") as project:
        enzyme = build_enzyme_kinetics_model()
        project.save_model(enzyme)
        ode = ExperimentDefinition.for_model(
            enzyme,
            name="golden ODE",
            representation=Representation.CONCENTRATION,
            solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5),
            treatments=(
                ExperimentCondition(name="fast", parameter_overrides={"catalysis.k": Q(20, "1/s")}),
            ),
            base_seed=1,
        )
        project.save_experiment(ode)
        project.run_experiment(ode.id)

        bd = build_birth_death_model()
        project.save_model(bd)
        ssa = ExperimentDefinition.for_model(
            bd,
            name="golden SSA",
            representation=Representation.COUNT,
            solver=SolverConfiguration(
                kind=SolverKind.STOCHASTIC_SSA, t_end=50, observation_interval=1
            ),
            replicates=2,
            base_seed=99,
        )
        project.save_experiment(ssa)
        project.run_experiment(ssa.id)

        stress = build_stress_response_population()
        project.save_model(stress)
        shock = Intervention(time=Q(2, "h"), target="Toxin", operation="add", value=Q(2, "mM"))
        cells = ExperimentDefinition.for_model(
            stress,
            name="golden cells",
            representation=Representation.CELL_POPULATION,
            solver=SolverConfiguration(
                kind=SolverKind.AGENT_BASED, t_end=8, observation_interval=1, time_unit="h"
            ),
            treatments=(ExperimentCondition(name="toxin", interventions=(shock,)),),
            base_seed=5,
        )
        project.save_experiment(cells)
        project.run_experiment(cells.id)
    # NumPy's SIMD kernels differ in the last bit between instruction-set targets: the
    # compatibility test demands bit-for-bit reproduction only on the same targets.
    (root.parent / "golden_environment.json").write_text(
        json.dumps(
            {
                "numpy_simd_dispatch": numpy_simd_dispatch(),
                "note": "SIMD targets of the machine that recorded tests/data/golden_project; "
                "written by scripts/make_golden_project.py",
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]))
