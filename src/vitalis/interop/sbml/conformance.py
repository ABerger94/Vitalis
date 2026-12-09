"""Score the SBML importer against SBML Test Suite semantic cases.

Each case directory holds ``NNNNN-sbml-l3v1.xml`` (or another level), ``NNNNN-settings.txt``
(duration, steps, variables, tolerances, which variables are amounts) and
``NNNNN-results.csv`` (the published expected trajectories).

Outcomes:

* ``pass``     - imported, simulated, and within the case's tolerances everywhere;
* ``rejected`` - the importer reported the model as unsupported (with reasons);
* ``skipped``  - the case asks for output VITALIS does not produce (e.g. parameters);
* ``fail``     - imported but the simulation disagrees with the expected results.

``fail`` must never happen: an import is either exact or refused.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.domain.units import parse_unit
from vitalis.interop.sbml.importer import import_sbml
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

#: Preferred SBML file per case, most recent level first.
LEVELS = ("l3v2", "l3v1", "l2v5", "l2v4", "l2v3", "l2v2", "l2v1", "l1v2")


@dataclass
class CaseOutcome:
    case: str
    outcome: str  # pass | rejected | skipped | fail
    reasons: list[str] = field(default_factory=list)
    max_error_ratio: float | None = None  # worst |error| / (abs + rel*|expected|)


def read_settings(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if ":" in line:
            key, _, value = line.partition(":")
            out[key.strip()] = value.strip()
    return out


def case_files(case_dir: Path) -> tuple[Path | None, Path, Path]:
    name = case_dir.name
    sbml = next(
        (
            case_dir / f"{name}-sbml-{lv}.xml"
            for lv in LEVELS
            if (case_dir / f"{name}-sbml-{lv}.xml").exists()
        ),
        None,
    )
    return sbml, case_dir / f"{name}-settings.txt", case_dir / f"{name}-results.csv"


def run_case(case_dir: Path) -> CaseOutcome:
    name = case_dir.name
    sbml, settings_path, results_path = case_files(case_dir)
    if sbml is None or not settings_path.exists() or not results_path.exists():
        return CaseOutcome(name, "skipped", ["case files missing"])
    settings = read_settings(settings_path)
    report = import_sbml(sbml)
    if not report.ok or report.model is None:
        return CaseOutcome(name, "rejected", [str(i) for i in report.errors])

    variables = [v.strip() for v in settings.get("variables", "").split(",") if v.strip()]
    amounts = {v.strip() for v in settings.get("amount", "").split(",") if v.strip()}
    unknown = [v for v in variables if v not in report.species and v not in report.folded]
    if unknown:
        return CaseOutcome(name, "skipped", [f"output requested for non-species {unknown}"])

    with results_path.open() as fh:
        rows = list(csv.reader(fh))
    header, data = rows[0], np.array([[float(x) for x in r] for r in rows[1:] if r])
    times_model = data[:, 0]
    duration = float(settings["duration"])
    steps = int(settings["steps"])
    if float(settings.get("start", "0")) != 0:
        return CaseOutcome(name, "skipped", ["non-zero start time"])

    tf = report.time_si_factor
    config = SolverConfiguration(
        kind=SolverKind.ODE,
        t_end=duration * tf,
        observation_interval=duration * tf / steps,
        time_unit="s",
        rtol=1e-10,
        atol=1e-22,
    )
    compiled = compile_for(report.model, default_registry(), Representation.CONCENTRATION)
    result = create_simulation(compiled, config).run()
    if result.status is not SimulationStatus.COMPLETED:
        return CaseOutcome(name, "fail", [f"simulation {result.status.value}: {result.validation}"])
    if len(result.times) != len(times_model) or not np.allclose(
        result.times, times_model * tf, rtol=1e-9, atol=1e-12
    ):
        return CaseOutcome(name, "fail", ["observation times differ from the expected grid"])

    abs_tol = float(settings.get("absolute", "0"))
    rel_tol = float(settings.get("relative", "0"))
    unit_si = parse_unit(report.concentration_unit).factor
    worst = 0.0
    reasons = []
    for var in variables:
        expected = data[:, header.index(var)]
        if var in report.species:
            conc_si = result.series(report.species[var]) * unit_si
        else:
            conc_si = np.full(len(expected), report.folded[var])
        conc_model = conc_si / report.concentration_si_factor
        simulated = conc_model * report.volume_model if var in amounts else conc_model
        bound = abs_tol + rel_tol * np.abs(expected)
        ratio = float(np.max(np.abs(simulated - expected) / np.maximum(bound, 1e-300)))
        worst = max(worst, ratio)
        if ratio > 1.0:
            i = int(np.argmax(np.abs(simulated - expected) / np.maximum(bound, 1e-300)))
            reasons.append(
                f"{var} at t={times_model[i]:g}: {simulated[i]:.10g} vs expected {expected[i]:.10g}"
            )
    return CaseOutcome(name, "fail" if reasons else "pass", reasons, worst)


def run_suite(cases_root: Path) -> list[CaseOutcome]:
    return [run_case(d) for d in sorted(p for p in cases_root.iterdir() if p.is_dir())]
