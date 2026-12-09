"""SBML import/export: recognised rate laws against an independent ODE oracle, explicit
rejection of unsupported constructs, and export -> import round trips."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

pytest.importorskip("libsbml")

from vitalis.biology.molecular.examples import (
    build_birth_death_model,
    build_enzyme_kinetics_model,
)
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q, parse_unit
from vitalis.interop.sbml import (
    SBMLExportError,
    SBMLImportError,
    export_sbml,
    import_sbml,
    require_exported,
    require_ok,
)
from vitalis.interop.sbml.importer import (
    HILL_ACTIVATION,
    HILL_REPRESSION,
    MASS_ACTION,
    MICHAELIS_MENTEN,
    MICHAELIS_MENTEN_VMAX,
)
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

T_END = 20.0


# -- helpers ----------------------------------------------------------------------------
def sbml(
    species: dict[str, float],
    reactions: list[tuple[str, dict[str, int], dict[str, int], list[str], str]],
    *,
    params: dict[str, float] | None = None,
    boundary: frozenset[str] = frozenset(),
    only_substance: frozenset[str] = frozenset(),
    volume: float = 1.0,
    extra: str = "",
) -> str:
    """A small L3V2 document; units mole / litre / second."""
    sp = "".join(
        f'<species id="{s}" compartment="c" initialConcentration="{v!r}" '
        f'hasOnlySubstanceUnits="{str(s in only_substance).lower()}" '
        f'boundaryCondition="{str(s in boundary).lower()}" constant="false"/>'
        for s, v in species.items()
    )
    ps = "".join(
        f'<parameter id="{p}" value="{v!r}" constant="true"/>' for p, v in (params or {}).items()
    )
    rx = ""
    for rid, reac, prod, mods, law in reactions:

        def refs(tag: str, d: dict[str, int]) -> str:
            inner = "".join(
                f'<speciesReference species="{s}" stoichiometry="{n}" constant="true"/>'
                for s, n in d.items()
            )
            return f"<{tag}>{inner}</{tag}>" if d else ""

        modifiers = "".join(f'<modifierSpeciesReference species="{m}"/>' for m in mods)
        rx += (
            f'<reaction id="{rid}" reversible="false">'
            f"{refs('listOfReactants', reac)}{refs('listOfProducts', prod)}"
            + (f"<listOfModifiers>{modifiers}</listOfModifiers>" if mods else "")
            + f"<kineticLaw>{law}</kineticLaw></reaction>"
        )
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
        '<model id="m" substanceUnits="mole" volumeUnits="litre" timeUnits="second" '
        'extentUnits="mole"><listOfCompartments>'
        f'<compartment id="c" spatialDimensions="3" size="{volume!r}" constant="true"/>'
        f"</listOfCompartments><listOfSpecies>{sp}</listOfSpecies>"
        + (f"<listOfParameters>{ps}</listOfParameters>" if ps else "")
        + f"<listOfReactions>{rx}</listOfReactions>{extra}</model></sbml>"
    )


def mathml(formula: str) -> str:
    import libsbml

    ast = libsbml.parseL3Formula(formula)
    assert ast is not None, formula
    return str(libsbml.writeMathMLToString(ast)).split("?>", 1)[-1]


def simulate(model: ModelDefinition, t_end: float = T_END) -> object:
    cfg = SolverConfiguration(
        kind=SolverKind.ODE,
        t_end=t_end,
        observation_interval=t_end / 40,
        time_unit="s",
        rtol=1e-10,
        atol=1e-22,
    )
    compiled = compile_for(model, default_registry(), Representation.CONCENTRATION)
    return create_simulation(compiled, cfg).run()


def series_molar(result: object, model: ModelDefinition, name: str) -> np.ndarray:
    """A species trajectory in mol/L."""
    ent = model.graph.entity_by_name(name)
    unit = next(ic.value.unit for ic in model.initial_conditions if ic.entity_id == ent.id)
    return np.asarray(result.series(name)) * parse_unit(unit).factor / 1e3  # type: ignore[attr-defined]


def oracle(
    rhs: Callable[[float, np.ndarray], list[float]], y0: list[float], t_end: float = T_END
) -> np.ndarray:
    t = np.linspace(0.0, t_end, 41)
    sol = solve_ivp(rhs, (0.0, t_end), y0, t_eval=t, rtol=1e-11, atol=1e-16, method="LSODA")
    assert sol.success
    return sol.y


def assert_matches(report: object, names: list[str], expected: np.ndarray) -> None:
    model = require_ok(report)  # type: ignore[arg-type]
    result = simulate(model)
    for i, sid in enumerate(names):
        got = series_molar(result, model, report.species[sid])  # type: ignore[attr-defined]
        np.testing.assert_allclose(got, expected[i], rtol=1e-6, atol=1e-12, err_msg=sid)


def mechanisms(report: object) -> list[str]:
    model = require_ok(report)  # type: ignore[arg-type]
    return sorted(b.mechanism_key.rsplit(".", 1)[-1] for b in model.bindings.values())


# -- import: recognised laws vs. an independent oracle -----------------------------------
def test_reversible_mass_action_with_volume() -> None:
    # A + B <-> 2 C in 0.5 L; the law is per extent, so concentration flux = law / V
    V = 0.5
    law = mathml("c * (kf * A * B - kr * C^2)")
    doc = sbml(
        {"A": 1e-3, "B": 2e-3, "C": 0.0},
        [("r", {"A": 1, "B": 1}, {"C": 2}, [], law)],
        params={"kf": 50.0, "kr": 5.0},
        volume=V,
    )
    report = import_sbml(doc)
    assert mechanisms(report) == ["mass_action", "mass_action"]

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        v = 50.0 * y[0] * y[1] - 5.0 * y[2] ** 2
        return [-v, -v, 2 * v]

    assert_matches(report, ["A", "B", "C"], oracle(rhs, [1e-3, 2e-3, 0.0]))


def test_michaelis_menten_with_enzyme() -> None:
    law = mathml("c * kcat * E * S / (Km + S)")
    doc = sbml(
        {"S": 1e-4, "P": 0.0, "E": 1e-6},
        [("mm", {"S": 1}, {"P": 1}, ["E"], law)],
        params={"kcat": 20.0, "Km": 5e-5},
    )
    report = import_sbml(doc)
    assert mechanisms(report) == ["michaelis_menten"]

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        v = 20.0 * 1e-6 * y[0] / (5e-5 + y[0])
        return [-v, v]

    assert_matches(report, ["S", "P"], oracle(rhs, [1e-4, 0.0]))


def test_michaelis_menten_vmax_without_product() -> None:
    law = mathml("c * Vmax * S / (Km + S)")
    doc = sbml({"S": 1e-4}, [("deg", {"S": 1}, {}, [], law)], params={"Vmax": 3e-6, "Km": 2e-5})
    report = import_sbml(doc)
    assert mechanisms(report) == ["michaelis_menten_vmax"]

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        return [-3e-6 * y[0] / (2e-5 + y[0])]

    assert_matches(report, ["S"], oracle(rhs, [1e-4]))


@pytest.mark.parametrize("repression", [False, True])
def test_hill_synthesis(repression: bool) -> None:
    top = "K^n" if repression else "X^n"
    law = mathml(f"c * (b + vm * {top} / (K^n + X^n))")
    # X decays so the regulator sweeps through K during the run
    doc = sbml(
        {"X": 4e-6, "G": 0.0},
        [
            ("syn", {}, {"G": 1}, ["X"], law),
            ("xdeg", {"X": 1}, {}, [], mathml("c * kd * X")),
        ],
        params={"b": 1e-9, "vm": 2e-8, "K": 1e-6, "n": 2.5, "kd": 0.2},
    )
    report = import_sbml(doc)
    assert mechanisms(report) == [
        "hill_repression" if repression else "hill_activation",
        "mass_action",
    ]

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        x = max(y[0], 0.0)
        frac = (1e-6**2.5 if repression else x**2.5) / (1e-6**2.5 + x**2.5)
        return [-0.2 * y[0], 1e-9 + 2e-8 * frac]

    assert_matches(report, ["X", "G"], oracle(rhs, [4e-6, 0.0]))


def test_boundary_species_are_folded_into_rate_constants() -> None:
    law = mathml("c * k * Src * A")
    doc = sbml(
        {"Src": 2e-3, "A": 1e-3, "B": 0.0},
        [("r", {"A": 1}, {"B": 1}, ["Src"], law)],
        params={"k": 100.0},
        boundary=frozenset({"Src"}),
    )
    report = import_sbml(doc)
    assert report.folded == {"Src": pytest.approx(2.0)}  # mol/m^3
    assert "Src" not in report.species

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        v = 100.0 * 2e-3 * y[0]
        return [-v, v]

    assert_matches(report, ["A", "B"], oracle(rhs, [1e-3, 0.0]))


def test_has_only_substance_units_species_scale_by_volume() -> None:
    # A is an amount in the law: law = k * A_amount, so d[A]/dt = -k [A]
    V = 2.0
    doc = sbml(
        {"A": 1e-3, "B": 0.0},
        [("r", {"A": 1}, {"B": 1}, [], mathml("k * A"))],
        params={"k": 0.3},
        only_substance=frozenset({"A"}),
        volume=V,
    )
    report = import_sbml(doc)

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        v = 0.3 * y[0]  # amount flux / V on concentration
        return [-v, v]

    assert_matches(report, ["A", "B"], oracle(rhs, [1e-3, 0.0]))


def test_catalyst_in_law_is_bound_as_reactant_and_product() -> None:
    doc = sbml(
        {"E": 1e-6, "S": 1e-3, "P": 0.0},
        [("r", {"S": 1}, {"P": 1}, ["E"], mathml("c * k * E * S"))],
        params={"k": 1e4},
    )
    report = import_sbml(doc)

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        v = 1e4 * y[0] * y[1]
        return [0.0, -v, v]

    assert_matches(report, ["E", "S", "P"], oracle(rhs, [1e-6, 1e-3, 0.0]))


# -- import: unsupported constructs are reported, never approximated ---------------------
@pytest.mark.parametrize(
    ("law", "extra", "code"),
    [
        ("c * k * A / (1 + A^2 + A)", "", "unsupported.rate_law"),
        ("c * k * A * time", "", "unsupported.rate_law"),
        ("c * piecewise(k, A > 0, 0)", "", "unsupported.rate_law"),
        (
            "c * k * A",
            '<listOfRules><assignmentRule variable="k2"><math '
            'xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>'
            "</assignmentRule></listOfRules>",
            "unsupported.rule",
        ),
        (
            "c * k * A",
            '<listOfEvents><event id="e" useValuesFromTriggerTime="true"><trigger '
            'initialValue="true" persistent="true"><math '
            'xmlns="http://www.w3.org/1998/Math/MathML"><true/></math></trigger>'
            "</event></listOfEvents>",
            "unsupported.event",
        ),
    ],
)
def test_unsupported_constructs_are_errors(law: str, extra: str, code: str) -> None:
    doc = sbml(
        {"A": 1e-3, "B": 0.0},
        [("r", {"A": 1}, {"B": 1}, [], mathml(law))],
        params={"k": 1.0, "k2": 1.0},
        extra=extra,
    )
    report = import_sbml(doc)
    assert not report.ok
    assert report.model is None
    assert code in {i.code for i in report.errors}, report.summary()
    with pytest.raises(SBMLImportError):
        require_ok(report)


def test_malformed_document_is_an_error_not_an_exception() -> None:
    report = import_sbml("<sbml><model")
    assert not report.ok
    assert report.model is None


# -- export and round trip ---------------------------------------------------------------
def _species(model: ModelDefinition, name: str, conc: float, unit: str = "uM") -> object:
    ent = model.graph.add_entity(BiologicalEntity(entity_type=EntityType.METABOLITE, name=name))
    model.set_initial(ent.id, Q(conc, unit))
    return ent


def _bind(key: tuple[str, str], label: str, ports: dict, params: dict) -> MechanismBinding:  # type: ignore[type-arg]
    return MechanismBinding(
        label=label,
        mechanism_key=key[0],
        mechanism_version=key[1],
        ports={
            p: [
                PortBinding(entity_id=e.id, stoichiometry=n)
                for e, n in (v if isinstance(v, list) else [(v, 1)])
            ]
            for p, v in ports.items()
        },
        parameters=params,
    )


def build_all_mechanisms_model() -> ModelDefinition:
    m = ModelDefinition("All exportable mechanisms")
    A = _species(m, "A", 50.0)
    B = _species(m, "B", 0.0)
    E = m.graph.add_entity(BiologicalEntity(entity_type=EntityType.PROTEIN, name="E"))
    m.set_initial(E.id, Q(0.5, "uM"))
    S = _species(m, "S", 200.0)
    P = _species(m, "P", 0.0)
    X = _species(m, "X", 3.0)
    G = _species(m, "gene product", 0.0, "nM")
    R = _species(m, "R", 0.0, "nM")
    m.add_binding(
        _bind(
            MASS_ACTION,
            "dimerise",
            {"reactants": [(A, 2)], "products": [(B, 1)]},
            {"k": Q(1e3, "1/(M*s)")},
        )
    )
    m.add_binding(
        _bind(
            MASS_ACTION,
            "split",
            {"reactants": [(B, 1)], "products": [(A, 2)]},
            {"k": Q(0.05, "1/s")},
        )
    )
    m.add_binding(_bind(MASS_ACTION, "influx", {"products": [(S, 1)]}, {"k": Q(0.1, "uM/s")}))
    m.add_binding(
        _bind(
            MICHAELIS_MENTEN,
            "convert",
            {"substrate": S, "product": P, "enzyme": E},
            {"kcat": Q(5.0, "1/s"), "Km": Q(30.0, "uM")},
        )
    )
    m.add_binding(
        _bind(
            MICHAELIS_MENTEN_VMAX,
            "clear P",
            {"substrate": P},
            {"Vmax": Q(0.4, "uM/s"), "Km": Q(10.0, "uM")},
        )
    )
    m.add_binding(_bind(MASS_ACTION, "X decay", {"reactants": [(X, 1)]}, {"k": Q(0.15, "1/s")}))
    m.add_binding(
        _bind(
            HILL_ACTIVATION,
            "activate",
            {"product": G, "regulator": X},
            {"basal": Q(0.01, "nM/s"), "vmax": Q(2.0, "nM/s"), "K": Q(1.0, "uM"), "n": Q(2.0, "1")},
        )
    )
    m.add_binding(
        _bind(
            HILL_REPRESSION,
            "repress",
            {"product": R, "regulator": X},
            {"basal": Q(0.0, "nM/s"), "vmax": Q(1.5, "nM/s"), "K": Q(0.8, "uM"), "n": Q(3.5, "1")},
        )
    )
    return m


@pytest.mark.parametrize(
    "build", [build_enzyme_kinetics_model, build_all_mechanisms_model], ids=["enzyme", "all"]
)
@pytest.mark.parametrize("volume", [1.0, 2.5e-15])
def test_export_import_round_trip_simulates_identically(
    build: Callable[[], ModelDefinition], volume: float
) -> None:
    original = build()
    exported = export_sbml(original, volume_litre=volume)
    assert exported.ok, exported.summary()
    report = import_sbml(require_exported(exported))
    imported = require_ok(report)
    assert sorted(b.mechanism_key for b in imported.bindings.values()) == sorted(
        b.mechanism_key for b in original.bindings.values()
    )
    a, b = simulate(original), simulate(imported)
    for name, sid in exported.species.items():
        x = series_molar(a, original, name)
        y = series_molar(b, imported, report.species[sid])
        np.testing.assert_allclose(y, x, rtol=1e-7, atol=1e-15, err_msg=name)


def test_export_passes_libsbml_consistency_and_keeps_names() -> None:
    import libsbml

    exported = export_sbml(build_all_mechanisms_model())
    doc = libsbml.readSBMLFromString(exported.sbml)
    assert doc.getLevel() == 3 and doc.getVersion() == 2
    assert doc.checkConsistency() == 0 or all(
        doc.getError(i).getSeverity() < libsbml.LIBSBML_SEV_ERROR for i in range(doc.getNumErrors())
    )
    model = doc.getModel()
    assert model.getSpecies(exported.species["gene product"]).getName() == "gene product"
    assert exported.species["gene product"] == "gene_product"
    assert model.getNumReactions() == 8


def test_export_refuses_count_based_models() -> None:
    result = export_sbml(build_birth_death_model())
    assert not result.ok
    assert result.sbml == ""
    assert {i.code for i in result.errors} == {"export.unsupported_units"}
    with pytest.raises(SBMLExportError):
        require_exported(result)


def test_export_refuses_unknown_mechanisms() -> None:
    m = ModelDefinition("cellular")
    A = _species(m, "A", 1.0)
    m.add_binding(
        MechanismBinding(
            label="odd",
            mechanism_key="vitalis.example.unknown",
            mechanism_version="1.0.0",
            ports={"x": [PortBinding(entity_id=A.id)]},  # type: ignore[attr-defined]
        )
    )
    result = export_sbml(m)
    assert [i.code for i in result.errors] == ["export.unsupported_mechanism"]


def test_cli_export_then_import(tmp_path: Path) -> None:
    from vitalis.app.main import main
    from vitalis.application.projects import Project

    with Project.create(tmp_path / "proj", "sbml cli") as project:
        project.save_model(build_all_mechanisms_model())
    out = tmp_path / "all.xml"
    assert main(["export-sbml", str(tmp_path / "proj"), "All exportable", str(out)]) == 0
    assert main(["import-sbml", str(out), str(tmp_path / "proj"), "--name", "back"]) == 0
    with Project.open(tmp_path / "proj") as project:
        assert {m["name"] for m in project.list_models()} == {"All exportable mechanisms", "back"}
    bad = tmp_path / "bad.xml"
    bad.write_text("<sbml/>")
    assert main(["import-sbml", str(bad)]) == 1
