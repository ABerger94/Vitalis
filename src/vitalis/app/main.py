"""VITALIS command-line interface (headless workflows; ``vitalis gui`` opens the desktop shell)."""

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
            f"  {row['variable']:>20} {row['initial']:>11.4g} -> {row['final']:<11.4g} "
            f"{row['unit']:<10} |{_sparkline(series)}|"
        )
    for issue in result.validation.issues:
        print(f"  ! {issue}")


def cmd_demo(args: argparse.Namespace) -> int:
    from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition, summarize
    from vitalis.application.projects import Project
    from vitalis.biology.cellular.examples import (
        build_resource_limited_population,
        build_stress_response_population,
    )
    from vitalis.biology.molecular.examples import (
        build_birth_death_model,
        build_enzyme_kinetics_model,
    )
    from vitalis.domain.representation import Representation
    from vitalis.domain.units import Q
    from vitalis.simulation.events import Intervention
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

    cells = build_resource_limited_population()
    project.save_model(cells)
    exp3 = ExperimentDefinition.for_model(
        cells,
        name="Energy metabolism and population fate",
        hypothesis=(
            "Impaired glycolysis lowers ATP and, through the ATP -> growth bridge, slows "
            "growth, so the population peaks later. It also burns less glucose per cell, "
            "so the medium may support more cells (a rate-yield trade-off). More glucose "
            "supports more cells."
        ),
        representation=Representation.CELL_POPULATION,
        solver=SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=48, observation_interval=0.5, time_unit="h"
        ),
        treatments=(
            ExperimentCondition(
                name="impaired glycolysis", parameter_overrides={"glycolysis.k": Q(0.4, "1/h")}
            ),
            ExperimentCondition(name="high glucose", initial_overrides={"Glucose": Q(4, "mM")}),
        ),
        base_seed=11,
    )
    project.save_experiment(exp3)
    print(f"\nExperiment '{exp3.name}' (agent-based cells, {len(exp3.conditions)} conditions)")
    cell_outcomes = project.run_experiment(exp3.id)
    for o in cell_outcomes:
        count = o.result.series("Cells.count")
        peak = int(count.argmax())
        print(
            f"- {o.record.condition:<20} peak {count[peak]:.0f} cells at "
            f"{o.result.times[peak]:g} h, {o.result.final('Cells.divisions'):.0f} divisions, "
            f"{o.result.final('Cells.deaths'):.0f} deaths  |{_sparkline(count)}|"
        )

    stress = build_stress_response_population()
    project.save_model(stress)
    shock = Intervention(time=Q(6, "h"), target="Toxin", operation="add", value=Q(2, "mM"))
    exp4 = ExperimentDefinition.for_model(
        stress,
        name="Toxin stress response",
        hypothesis=(
            "A toxin pulse induces the protective enzyme; cells that cannot induce it "
            "(basal expression only) or lack the gene entirely die of toxicity, while "
            "induced cells survive but pay for detoxification in ATP."
        ),
        representation=Representation.CELL_POPULATION,
        solver=SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=36, observation_interval=0.5, time_unit="h"
        ),
        treatments=(
            ExperimentCondition(name="toxin at 6 h", interventions=(shock,)),
            ExperimentCondition(
                name="toxin, induction off",
                parameter_overrides={"stress response.vmax": Q(0, "mM/h")},
                interventions=(shock,),
            ),
            ExperimentCondition(
                name="toxin, gene knocked out",
                parameter_overrides={
                    "stress response.basal": Q(0, "mM/h"),
                    "stress response.vmax": Q(0, "mM/h"),
                },
                interventions=(shock,),
            ),
        ),
        base_seed=13,
    )
    project.save_experiment(exp4)
    print(f"\nExperiment '{exp4.name}' (agent-based cells, {len(exp4.conditions)} conditions)")
    for o in project.run_experiment(exp4.id):
        r = o.result
        count = r.series("Cells.count")
        print(
            f"- {o.record.condition:<24} peak {count.max():.0f} cells, deaths: "
            f"{r.final('Cells.deaths (toxicity)'):.0f} toxicity, "
            f"{r.final('Cells.deaths (starvation)'):.0f} starvation  |{_sparkline(count)}|"
        )

    ok = True
    for run_id in (outcomes[0].record.id, cell_outcomes[0].record.id):
        report = project.reproduce(run_id)
        ok = ok and report.reproduced
        print(
            f"\nReproduce run {str(run_id)[:8]}: reproduced={report.reproduced} "
            f"(hash {report.original_hash[:12]})"
        )
    project.close()
    return 0 if ok else 1


def cmd_hair_demo(args: argparse.Namespace) -> int:
    """Healthy scalp follicle cycle and a telogen-effluvium trigger (Sprint A2)."""
    from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition
    from vitalis.application.projects import Project
    from vitalis.biology.hair.cycle import R2_ANAGEN, R2_LATENCY, telogen_moments
    from vitalis.biology.hair.telogen_effluvium import (
        build_telogen_effluvium,
        shedding_response,
        trigger,
    )
    from vitalis.discovery.metrics import Observable
    from vitalis.domain.representation import Representation
    from vitalis.domain.units import Q
    from vitalis.simulation.solvers import SolverConfiguration, SolverKind

    project = Project.create(args.project, "VITALIS hair cycle")
    print(f"Created project {project.name} at {project.root}")
    model = build_telogen_effluvium(follicles=args.follicles)
    project.save_model(model)
    onset = Q(365, "day")
    exp = ExperimentDefinition.for_model(
        model,
        name="Telogen effluvium after a transient trigger",
        hypothesis=(
            "A transient rise in the anagen exit hazard is followed, after about the "
            "calibrated catagen + telogen duration, by excess shedding; phase fractions "
            "then return toward baseline."
        ),
        representation=Representation.UNIT_POPULATION,
        solver=SolverConfiguration(
            kind=SolverKind.UNIT_EVENTS, t_end=1095, observation_interval=7, time_unit="day"
        ),
        treatments=(
            ExperimentCondition(name="trigger at day 365", interventions=(trigger(onset),)),
        ),
        replicates=args.replicates,
        base_seed=2000,
    )
    project.save_experiment(exp)
    print(f"\nExperiment '{exp.name}' ({args.follicles} follicles, {args.replicates} replicates)")
    t_mean, _ = telogen_moments()
    d = [R2_ANAGEN[0], 0.5, t_mean, R2_LATENCY[0]]
    oracle = [x / sum(d) for x in d]
    outcomes = project.run_experiment(exp.id)
    for o in outcomes:
        r = o.result
        fractions = [
            Observable.parse(f"fraction:Scalp follicles.{p}").evaluate(r)
            for p in ("anagen", "catagen", "telogen", "latency")
        ]
        line = ", ".join(f"{f:.3f}" for f in fractions)
        text = f"- {o.record.condition:<20} rep {o.record.replicate}: fractions {line}"
        if o.record.condition != "control":
            resp = shedding_response(r, onset)
            text += (
                f" | excess shedding {resp.excess_fraction:.1%} of follicles, mean lag "
                f"{resp.mean_lag_days:.0f} d, peak {resp.peak_lag_days:.0f} d"
            )
        print(text)
    print("  renewal oracle (control): " + ", ".join(f"{f:.3f}" for f in oracle))
    print(
        "  Simulation output only: not reviewed, not a clinical prediction. Held-out lag "
        "targets: docs/research/alopecia/validation-targets.md (H1-H3)."
    )
    project.close()
    return 0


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
        model = project.load_model(record.model_id, record.model_version)
        current = project.review_status(model)
        recorded = record.review.release_label if record.review else "not recorded"
        print(f"  review: {current.release_label} now; {recorded} when recorded")
        if current.speculative:
            print(f"  speculative components: {', '.join(current.speculative)}")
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


def _resolve(rows: list[dict[str, object]], ref: str, kind: str) -> str:
    """Resolve ``ref`` as an id prefix, an exact name, or a unique name fragment."""
    ids = sorted({str(r["id"]) for r in rows if str(r["id"]).startswith(ref)})
    if not ids:
        ids = sorted({str(r["id"]) for r in rows if r["name"] == ref})
    if not ids:
        ids = sorted({str(r["id"]) for r in rows if ref.lower() in str(r["name"]).lower()})
    if len(ids) != 1:
        raise SystemExit(f"{kind} {ref!r} matches {len(ids)} {kind}s")
    return ids[0]


def _find_experiment(project, ref: str) -> str:  # type: ignore[no-untyped-def]
    return _resolve(project.list_experiments(), ref, "experiment")


def _find_model(project, ref: str) -> str:  # type: ignore[no-untyped-def]
    return _resolve(project.list_models(), ref, "model")


def cmd_experiments(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        for e in project.list_experiments():
            missing = len(project.missing_runs(e["id"]))
            print(f"{e['id']}  {e['name']:<32} missing runs: {missing}")
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    """Execute the experiment's missing runs (resuming from checkpoints when sequential)."""
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        exp = _find_experiment(project, args.experiment)
        if args.workers > 1:
            outcomes = project.run_experiment(
                exp, workers=args.workers, only_missing=True, reuse=not args.no_reuse
            )
        else:

            def show(event: dict[str, object]) -> None:
                if event["kind"] == "run_started":
                    resumed = event.get("resumed_from_s")
                    note = f" (resuming at t={resumed:g} s)" if resumed is not None else ""
                    index = int(str(event["index"])) + 1
                    print(
                        f"[{index}/{event['total']}] "
                        f"{event['condition']} #{event['replicate']}{note}"
                    )
                elif event["kind"] == "run_finished" and event.get("reused_from"):
                    print(
                        f"  reused {event['condition']} #{event['replicate']} "
                        f"from run {str(event['reused_from'])[:8]}"
                    )

            outcomes = project.execute_runs(
                exp,
                checkpoint_every=args.checkpoint_every,
                on_event=show,
                reuse=not args.no_reuse,
            )
        failed = [o for o in outcomes if o.record.status != "completed"]
        reused = sum(1 for o in outcomes if o.record.reused_from is not None)
        print(
            f"recorded {len(outcomes)} runs ({reused} reused, {len(failed)} failed); "
            f"{len(project.missing_runs(exp))} still missing"
        )
    return 1 if failed else 0


def cmd_versions(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        model_id = _find_model(project, args.model)
        for v in project.list_model_versions(model_id):
            m = project.load_model(model_id, v)
            origin = f" derived from v{m.derived_from['version']}" if m.derived_from else ""
            print(f"v{v}  {m.content_hash()[:12]}  {m.name}{origin}")
    return 0


def cmd_diff(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project

    with Project.open(args.project) as project:
        model_id = _find_model(project, args.model)
        versions = project.list_model_versions(model_id)
        new = args.new if args.new is not None else versions[-1]
        old = args.old if args.old is not None else new - 1
        print(project.diff_model_versions(model_id, old, new))
    return 0


def cmd_sensitivity(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project
    from vitalis.discovery.sensitivity import sensitivity_for_experiment

    with Project.open(args.project) as project:
        exp = _find_experiment(project, args.experiment)
    report = sensitivity_for_experiment(
        str(args.project),
        exp,
        args.observable,
        relative_step=args.step,
        parameters=args.parameter,
        replicates=args.replicates,
    )
    print("; ".join(report.notes))
    for observable in report.observables:
        print(f"\n{observable}  (normalized sensitivity d ln Y / d ln p)")
        for e in report.ranked(observable):
            bar = "#" * min(40, round(abs(e.normalized) * 20)) if np.isfinite(e.normalized) else ""
            se = f" ± {e.normalized_se:.4f}" if e.normalized_se is not None else ""
            print(f"  {e.parameter:<32} {e.normalized:+9.4f}{se:<11}  {bar}")
    return 0


def cmd_sweep(args: argparse.Namespace) -> int:
    """Create a sweep experiment from a base experiment (it is not run)."""
    from vitalis.application.projects import Project
    from vitalis.discovery.sweeps import make_sweep, parse_axis

    try:
        axes = [parse_axis(a) for a in args.axis]
    except ValueError as exc:
        print(f"error: {exc}")
        return 2
    with Project.open(args.project) as project:
        base = project.load_experiment(_find_experiment(project, args.base))
        try:
            model = project.load_model(base.model_id, base.model_version)
            sweep = make_sweep(base, args.name, axes, model=model, registry=project.registry)
        except ValueError as exc:
            print(f"error: {exc}")
            return 2
        project.save_experiment(sweep)
        shape = " x ".join(str(len(a.values)) for a in axes)
        print(
            f"created sweep '{sweep.name}' ({sweep.id}): {shape} grid, "
            f"{len(sweep.treatments)} treatments + control, "
            f"{len(project.missing_runs(sweep.id))} runs to execute"
        )
        print(f"next: vitalis run {args.project} {sweep.id}")
    return 0


def _fmt(value: float, se: float) -> str:
    if not np.isfinite(value):
        return "-"
    return f"{value:.4g}" + (f"±{se:.2g}" if np.isfinite(se) else "")


def cmd_sweep_map(args: argparse.Namespace) -> int:
    """Print (or export) an observable over a sweep's grid."""
    from vitalis.application.projects import Project
    from vitalis.discovery.sweeps import sweep_grid, value_labels

    with Project.open(args.project) as project:
        try:
            grid = sweep_grid(project, _find_experiment(project, args.sweep), args.observable)
        except ValueError as exc:
            print(f"error: {exc}")
            return 2
    if args.csv is not None:
        Path(args.csv).write_text(grid.to_csv())
        print(f"wrote {args.csv}")
        return 0
    print(
        f"{grid.observable} ({grid.unit or '?'}); "
        f"control {_fmt(grid.control_mean, grid.control_se)}"
    )

    def cell(idx: tuple[int, ...]) -> str:
        text = _fmt(float(grid.mean[idx]), float(grid.se[idx]))
        return text + ("*" if grid.incomplete(idx) else "")

    if len(grid.axes) == 2:
        rows, cols = grid.axes
        row_labels, col_labels = value_labels(rows), value_labels(cols)
        width = max(14, *(len(c) + 2 for c in col_labels))
        lead = max(len(rows.reference + " \\ " + cols.reference), *map(len, row_labels)) + 2
        print(f"{rows.reference + ' \\ ' + cols.reference:<{lead}}"
              + "".join(f"{c:>{width}}" for c in col_labels))  # fmt: skip
        for i, label in enumerate(row_labels):
            cells = "".join(f"{cell((i, j)):>{width}}" for j in range(len(col_labels)))
            print(f"{label:<{lead}}{cells}")
    else:
        for idx in np.ndindex(grid.conditions.shape):
            print(f"  {grid.conditions[idx]:<40} {cell(idx)}")
    if not grid.complete:
        print(f"* mean over fewer than the {grid.replicates} planned replicate(s)")
    for note in grid.caveats():
        print(f"note: {note}")
    return 0


def _print_review_status(status) -> None:  # type: ignore[no-untyped-def]
    print(f"model v{status.model_version}: {status.release_label}")
    for c in status.components:
        flag = "  [speculative]" if c.speculative else ""
        print(f"  {c.kind.value:<8} {c.ref:<32} {c.level.value}{flag}")
    reasons = status.reasons_not_reviewed()
    if reasons:
        print("not scientifically reviewed because:")
        for r in reasons:
            print(f"  - {r}")


def cmd_review(args: argparse.Namespace) -> int:
    """Review records: status, template, add, revoke (spec: alopecia extension v1.1, §3)."""
    import json

    from vitalis.application.projects import Project, ReviewRefusedError
    from vitalis.application.reviews import review_template
    from vitalis.domain.review import Reviewer, ReviewerKind, ReviewLevel, ReviewRecord

    with Project.open(args.project) as project:
        if args.action == "status":
            model = project.load_model(_find_model(project, args.model), args.version)
            _print_review_status(project.review_status(model))
            return 0
        if args.action == "template":
            model = project.load_model(_find_model(project, args.model), args.version)
            try:
                doc = review_template(model, ReviewLevel(args.level), args.component or None)
            except KeyError as exc:
                print(f"error: {exc.args[0]}")
                return 2
            Path(args.output).write_text(json.dumps(doc, indent=2) + "\n")
            print(f"wrote {args.output}: complete the reviewer, findings and conditions")
            return 0
        if args.action == "add":
            try:
                record = ReviewRecord.model_validate_json(Path(args.file).read_text())
                project.add_review(record)
            except ReviewRefusedError as exc:
                print("review refused:")
                for problem in exc.problems:
                    print(f"  - {problem}")
                return 1
            except ValueError as exc:
                print(f"error: invalid review document: {exc}")
                return 2
            print(f"recorded review {record.id} ({record.level.value})")
            return 0
        # revoke
        reviewer = Reviewer(name=args.by, kind=ReviewerKind(args.kind))
        try:
            project.revoke_review(args.review, args.reason, reviewer)
        except ReviewRefusedError as exc:
            print("revocation refused: " + "; ".join(exc.problems))
            return 1
        print(f"revoked review {args.review}")
    return 0


def cmd_review_influence(args: argparse.Namespace) -> int:
    """How strongly each observable depends on each speculative component's parameters."""
    from vitalis.application.projects import Project
    from vitalis.application.reviews import speculative_parameters
    from vitalis.discovery.sensitivity import sensitivity_for_experiment

    with Project.open(args.project) as project:
        exp = _find_experiment(project, args.experiment)
        definition = project.load_experiment(exp)
        model = project.load_model(definition.model_id, definition.model_version)
        params = speculative_parameters(model)
    if not params:
        print("the model has no speculative components")
        return 0
    report = sensitivity_for_experiment(
        str(args.project), exp, args.observable, parameters=params, replicates=args.replicates
    )
    print("influence of speculative components (normalized sensitivity d ln Y / d ln p)")
    for observable in report.observables:
        print(f"\n{observable}")
        for e in report.ranked(observable):
            se = f" ± {e.normalized_se:.4f}" if e.normalized_se is not None else ""
            print(f"  {e.parameter:<40} {e.normalized:+9.4f}{se}")
    return 0


def cmd_import_sbml(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project
    from vitalis.interop.sbml import import_sbml

    report = import_sbml(Path(args.file), name=args.name)
    for issue in report.issues:
        if args.verbose or issue.severity != "info":
            print(f"  {issue}")
    if not report.ok or report.model is None:
        print(f"import failed: {len(report.errors)} error(s); nothing was saved")
        return 1
    model = report.model
    print(
        f"imported '{model.name}': {len(report.species)} species, "
        f"{len(model.bindings)} mechanism bindings, concentrations in "
        f"{report.concentration_unit}"
    )
    if args.project is not None:
        with Project.open(args.project) as project:
            project.save_model(model)
        print(f"saved as model {model.id} v{model.version}")
    return 0


def cmd_export_sbml(args: argparse.Namespace) -> int:
    from vitalis.application.projects import Project
    from vitalis.interop.sbml import export_sbml

    with Project.open(args.project) as project:
        model = project.load_model(_find_model(project, args.model), args.version)
    result = export_sbml(model, volume_litre=args.volume)
    for issue in result.issues:
        print(f"  {issue}")
    if not result.ok:
        print(f"export failed: {len(result.errors)} error(s); nothing was written")
        return 1
    Path(args.output).write_text(result.sbml)
    print(
        f"wrote {args.output}: SBML L3V2, {len(result.species)} species, "
        f"{len(result.reactions)} reactions"
    )
    return 0


def cmd_gui(args: argparse.Namespace) -> int:
    from vitalis.ui.app import run_gui

    return run_gui(args.project)


def cmd_evidence_demo(args: argparse.Namespace) -> int:
    """Run the A7 evidence pipeline on a real dataset: ingest, normalize, QC, propose
    claims, and audit the healthy model's calibration."""
    from vitalis.evidence.demo import GEO_UID, PUBLICATION_PMID, format_demo, run_pipeline_demo
    from vitalis.evidence.ingestion import (
        RecordingTransport,
        UrllibTransport,
        europepmc_url,
        geo_series_url,
    )

    if args.offline:
        base = Path(args.fixtures)
        transport: object = RecordingTransport(
            {
                geo_series_url(GEO_UID): (base / "geo_gse66664.json").read_bytes(),
                europepmc_url(PUBLICATION_PMID): (
                    base / f"europepmc_{PUBLICATION_PMID}.json"
                ).read_bytes(),
            }
        )
    else:
        transport = UrllibTransport()
    result = run_pipeline_demo(transport=transport)  # type: ignore[arg-type]
    print(format_demo(result))
    return 0 if result.quality.passed and result.audit.clean else 1


def cmd_intervention_demo(args: argparse.Namespace) -> int:
    """Run an A8 intervention worked example (baseline vs intervention vs combination) for
    one disease family and print the report: predicted effects, uncertainty, evidence
    quality, off-target observables, the combination interaction, and the candidate ranking
    with its order rationale. These are research-model perturbations, not clinical acts."""
    from vitalis.biology.hair.interventions import EXAMPLES, build_example, render_report
    from vitalis.biology.hair.interventions.worked_example import run_worked_example

    if args.family not in EXAMPLES:
        print(f"unknown family '{args.family}'; choose from {sorted(EXAMPLES)}", file=sys.stderr)
        return 2
    kwargs: dict[str, object] = {"replicates": args.replicates, "base_seed": args.seed}
    if args.follicles is not None:
        kwargs["follicles"] = args.follicles
    spec = build_example(args.family, **kwargs)
    print(render_report(run_worked_example(spec)))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="vitalis", description=__doc__)
    p.add_argument("--version", action="version", version=f"vitalis {__version__}")
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)

    d = sub.add_parser("demo", help="create a demo project, run experiments, reproduce a run")
    d.add_argument("project", type=Path)
    d.add_argument("--replicates", type=int, default=20)
    d.set_defaults(func=cmd_demo)

    hd = sub.add_parser(
        "hair-demo", help="create a hair-cycle project: healthy cycle and telogen effluvium"
    )
    hd.add_argument("project", type=Path)
    hd.add_argument("--follicles", type=int, default=10_000)
    hd.add_argument("--replicates", type=int, default=2)
    hd.set_defaults(func=cmd_hair_demo)

    ed = sub.add_parser(
        "evidence-demo",
        help="run the A7 evidence pipeline on a real dataset (ingest, QC, propose, audit)",
    )
    ed.add_argument("--offline", action="store_true", help="use bundled fixtures, no network")
    ed.add_argument(
        "--fixtures",
        type=Path,
        default=Path("tests/data/evidence"),
        help="fixtures directory for --offline",
    )
    ed.set_defaults(func=cmd_evidence_demo)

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
        choices=[
            "continuous_concentration",
            "discrete_count",
            "cell_population",
            "unit_population",
        ],
    )
    v.set_defaults(func=cmd_validate)

    ex = sub.add_parser("experiments", help="list experiments and their missing runs")
    ex.add_argument("project", type=Path)
    ex.set_defaults(func=cmd_experiments)

    ru = sub.add_parser(
        "run", help="execute an experiment's missing runs (resumes from checkpoints)"
    )
    ru.add_argument("project", type=Path)
    ru.add_argument("experiment", help="experiment id, id prefix or name")
    ru.add_argument("--workers", type=int, default=1, help="parallel worker processes")
    ru.add_argument(
        "--checkpoint-every",
        type=int,
        default=50,
        metavar="N",
        help="checkpoint every N observations (sequential mode)",
    )
    ru.add_argument(
        "--no-reuse",
        action="store_true",
        help="re-simulate even when an identical completed run exists",
    )
    ru.set_defaults(func=cmd_run)

    mv = sub.add_parser("versions", help="list the saved versions of a model")
    mv.add_argument("project", type=Path)
    mv.add_argument("model", help="model id, id prefix or name")
    mv.set_defaults(func=cmd_versions)

    df = sub.add_parser("diff", help="show what changed between two model versions")
    df.add_argument("project", type=Path)
    df.add_argument("model", help="model id, id prefix or name")
    df.add_argument("old", type=int, nargs="?", help="default: the version before NEW")
    df.add_argument("new", type=int, nargs="?", help="default: the latest version")
    df.set_defaults(func=cmd_diff)

    se = sub.add_parser("sensitivity", help="local parameter sensitivity around the control")
    se.add_argument("project", type=Path)
    se.add_argument("experiment", help="experiment id, id prefix or name")
    se.add_argument(
        "-o",
        "--observable",
        action="append",
        required=True,
        help="e.g. final:P, max:ES, auc:S, time_to(0.5):P (repeatable)",
    )
    se.add_argument(
        "--step",
        type=float,
        default=None,
        help="relative perturbation (default 0.001, or 0.05 for stochastic models)",
    )
    se.add_argument(
        "-p", "--parameter", action="append", help="limit to these parameters (repeatable)"
    )
    se.add_argument(
        "-r",
        "--replicates",
        type=int,
        help="replicates for stochastic models (default: the experiment's replicates)",
    )
    se.set_defaults(func=cmd_sensitivity)

    sw = sub.add_parser("sweep", help="create a parameter sweep experiment from a base experiment")
    sw.add_argument("project", type=Path)
    sw.add_argument("base", help="base experiment id, id prefix or name")
    sw.add_argument("name", help="name of the new sweep experiment")
    sw.add_argument(
        "--axis",
        action="append",
        required=True,
        metavar="SPEC",
        help="REF=START:STOP:NUM[:log] UNIT or REF=V1,V2,... UNIT (repeat for a 2-D sweep)",
    )
    sw.set_defaults(func=cmd_sweep)

    sm = sub.add_parser("sweep-map", help="show an observable over a sweep's grid")
    sm.add_argument("project", type=Path)
    sm.add_argument("sweep", help="sweep experiment id, id prefix or name")
    sm.add_argument(
        "-o", "--observable", required=True, help="e.g. 'final:P', 'auc:S' or 'time_to(0.5):P'"
    )
    sm.add_argument("--csv", type=Path, help="write the grid as CSV instead of printing it")
    sm.set_defaults(func=cmd_sweep_map)

    rv = sub.add_parser("review", help="scientific review records of model components")
    rv_sub = rv.add_subparsers(dest="action", required=True)
    rs = rv_sub.add_parser("status", help="review state of a model version")
    rs.add_argument("project", type=Path)
    rs.add_argument("model", help="model id, id prefix or name")
    rs.add_argument("--version", type=int)
    rt = rv_sub.add_parser("template", help="write a review document for a reviewer to complete")
    rt.add_argument("project", type=Path)
    rt.add_argument("model", help="model id, id prefix or name")
    rt.add_argument("output", type=Path)
    rt.add_argument("--version", type=int)
    rt.add_argument(
        "--level",
        choices=["technically_reviewed", "biologically_reviewed"],
        default="technically_reviewed",
    )
    rt.add_argument(
        "--component", action="append", help="binding/bridge label or id (default: all)"
    )
    ra = rv_sub.add_parser("add", help="record a completed review document")
    ra.add_argument("project", type=Path)
    ra.add_argument("file", type=Path)
    rr = rv_sub.add_parser("revoke", help="revoke a review (recorded, never deleted)")
    rr.add_argument("project", type=Path)
    rr.add_argument("review", help="review id")
    rr.add_argument("--reason", required=True)
    rr.add_argument("--by", required=True, help="name of the person revoking")
    rr.add_argument(
        "--kind", choices=["human_expert", "human_technical", "ai_assisted"], required=True
    )
    rv.set_defaults(func=cmd_review)

    ri = sub.add_parser(
        "review-influence",
        help="sensitivity of observables to the parameters of speculative components",
    )
    ri.add_argument("project", type=Path)
    ri.add_argument("experiment", help="experiment id, id prefix or name")
    ri.add_argument("-o", "--observable", action="append", required=True)
    ri.add_argument("-r", "--replicates", type=int)
    ri.set_defaults(func=cmd_review_influence)

    isb = sub.add_parser(
        "import-sbml", help="import an SBML model (needs the 'sbml' extra); reports issues"
    )
    isb.add_argument("file", type=Path, help="SBML file (Level 2 or 3 core)")
    isb.add_argument("project", type=Path, nargs="?", help="save the model into this project")
    isb.add_argument("--name", help="model name (default: the SBML model's name)")
    isb.set_defaults(func=cmd_import_sbml)

    esb = sub.add_parser("export-sbml", help="export a saved model as SBML Level 3 Version 2")
    esb.add_argument("project", type=Path)
    esb.add_argument("model", help="model id, id prefix or name")
    esb.add_argument("output", type=Path, help="SBML file to write")
    esb.add_argument("--version", type=int, default=None, help="default: the latest version")
    esb.add_argument(
        "--volume", type=float, default=1.0, help="compartment volume in litres (default 1)"
    )
    esb.set_defaults(func=cmd_export_sbml)

    idm = sub.add_parser(
        "intervention-demo",
        help="run an A8 intervention worked example (baseline/intervention/combination)",
    )
    idm.add_argument("family", choices=["aga", "areata", "effluvium"])
    idm.add_argument(
        "--follicles", type=int, default=None, help="override the family's default cohort size"
    )
    idm.add_argument("--replicates", type=int, default=2)
    idm.add_argument("--seed", type=int, default=11, help="base seed (common random numbers)")
    idm.set_defaults(func=cmd_intervention_demo)

    g = sub.add_parser("gui", help="open the desktop application")
    g.add_argument("project", type=Path, nargs="?")
    g.set_defaults(func=cmd_gui)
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
