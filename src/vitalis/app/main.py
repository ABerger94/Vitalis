"""VITALIS command-line interface (headless workflows; the Qt shell arrives in Sprint 2)."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np

from vitalis import __version__

SPARK = " .:-=+*#%@"


def _sparkline(values: np.ndarray, width: int = 40) -> str:
    if values.size == 0:
        return ""
    idx = np.linspace(0, values.size - 1, min(width, values.size)).astype(int)
    v = values[idx]
    lo, hi = float(v.min()), float(v.max())
    if hi - lo <= 1e-300:
        return SPARK[len(SPARK) // 2] * len(v)
    return "".join(SPARK[int((x - lo) / (hi - lo) * (len(SPARK) - 1))] for x in v)


def _print_result(result) -> None:  # type: ignore[no-untyped-def]
    print(
        f"  status={result.status.value} seed={result.seed} "
        f"t=[{result.times[0]:g}, {result.times[-1]:g}] {result.time_unit}"
    )
    for row in result.summary():
        series = result.series(row["variable"])
        print(
            f"  {row['variable']:>12} {row['initial']:>11.4g} -> {row['final']:<11.4g} "
            f"{row['unit']:<10} |{_sparkline(series)}|"
        )
    for issue in result.validation.issues:
        print(f"  ! {issue}")


def cmd_demo(args: argparse.Namespace) -> int:
    from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition, summarize
    from vitalis.application.projects import Project
    from vitalis.biology.molecular.examples import (
        build_birth_death_model,
        build_enzyme_kinetics_model,
    )
    from vitalis.domain.representation import Representation
    from vitalis.domain.units import Q
    from vitalis.simulation.solvers import SolverConfiguration, SolverKind

    project = Project.create(args.project, "VITALIS demo")
    print(f"Created project {project.name} at {project.root}")

    enzyme = build_enzyme_kinetics_model()
    project.save_model(enzyme)
    exp = ExperimentDefinition.for_model(
        enzyme,
        name="Catalytic rate doubling",
        hypothesis="Doubling kcat roughly halves the time to convert substrate to product.",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=30, observation_interval=0.5),
        treatments=(
            ExperimentCondition(name="kcat x2", parameter_overrides={"catalysis.k": Q(20, "1/s")}),
        ),
        base_seed=20261209,
    )
    project.save_experiment(exp)
    print(f"\nExperiment '{exp.name}' (ODE, {len(exp.conditions)} conditions)")
    for o in project.run_experiment(exp.id):
        print(f"- run {str(o.record.id)[:8]} condition={o.record.condition}")
        _print_result(o.result)

    bd = build_birth_death_model()
    project.save_model(bd)
    exp2 = ExperimentDefinition.for_model(
        bd,
        name="mRNA copy-number noise",
        representation=Representation.COUNT,
        solver=SolverConfiguration(
            kind=SolverKind.STOCHASTIC_SSA, t_end=200, observation_interval=1
        ),
        replicates=args.replicates,
        base_seed=7,
    )
    project.save_experiment(exp2)
    outcomes = project.run_experiment(exp2.id)
    stats = summarize(outcomes, "mRNA")["control"]
    print(f"\nExperiment '{exp2.name}' (stochastic SSA, {exp2.replicates} replicates)")
    print(
        f"  final mRNA: mean={stats['mean']:.2f} sd={stats['std']:.2f} "
        f"(theory: Poisson mean=sd^2=10)"
    )

    run_id = outcomes[0].record.id
    report = project.reproduce(run_id)
    print(
        f"\nReproduce run {str(run_id)[:8]}: reproduced={report.reproduced} "
        f"(hash {report.original_hash[:12]})"
    )
    project.close()
    return 0 if report.reproduced else 1


def cmd_runs(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        names = {e["id"]: e["name"] for e in project.list_experiments()}
        for r in project.list_runs():
            print(
                f"{r.id}  {r.status:<10} {names.get(str(r.experiment_id), '?')!s:<28} "
                f"{r.condition:<12} rep={r.replicate} seed={r.seed}"
            )
    return 0


def cmd_show(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        record = project.get_run(args.run)
        print(
            f"run {record.id} | model {record.model_id} v{record.model_version} "
            f"(hash {record.model_hash[:12]}) | {record.representation}"
        )
        for mv in record.mechanism_versions:
            print(f"  mechanism {mv.binding_ref}: {mv.key}@{mv.version}")
        _print_result(project.load_result(record.id))
    return 0


def cmd_reproduce(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        report = project.reproduce(args.run)
    print(report.model_dump_json(indent=2))
    return 0 if report.reproduced else 1


def cmd_validate(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project
    from vitalis.domain.representation import Representation
    from vitalis.simulation.compiler import validate_model

    with Project.open(args.project) as project:
        model = project.load_model(args.model)
        report = validate_model(model, project.registry, Representation(args.representation))
    print(report)
    return 0 if report.is_valid else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="vitalis", description=__doc__)
    p.add_argument("--version", action="version", version=f"vitalis {__version__}")
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)

    d = sub.add_parser("demo", help="create a demo project, run experiments, reproduce a run")
    d.add_argument("project", type=Path)
    d.add_argument("--replicates", type=int, default=20)
    d.set_defaults(func=cmd_demo)

    r = sub.add_parser("runs", help="list runs in a project")
    r.add_argument("project", type=Path)
    r.set_defaults(func=cmd_runs)

    s = sub.add_parser("show", help="inspect a run: provenance and observations")
    s.add_argument("project", type=Path)
    s.add_argument("run", help="run id or unique prefix")
    s.set_defaults(func=cmd_show)

    rp = sub.add_parser("reproduce", help="re-execute a run and verify bitwise equality")
    rp.add_argument("project", type=Path)
    rp.add_argument("run", help="run id or unique prefix")
    rp.set_defaults(func=cmd_reproduce)

    v = sub.add_parser("validate", help="validate a saved model")
    v.add_argument("project", type=Path)
    v.add_argument("model", help="model id")
    v.add_argument(
        "--representation",
        default="continuous_concentration",
        choices=["continuous_concentration", "discrete_count"],
    )
    v.set_defaults(func=cmd_validate)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
