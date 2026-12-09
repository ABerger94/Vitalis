"""SBML (Level 2 and 3 core) import into a VITALIS molecular model.

Scope: one well-mixed compartment; species, parameters, reactions; kinetic laws
recognised as VITALIS mechanisms:

* mass action, irreversible or reversible (split into two bindings), including species
  that appear in the rate law without being consumed (bound as reactant and product);
* Michaelis-Menten with an explicit enzyme (kcat * E * S / (Km + S)) or a lumped
  maximal rate (Vmax * S / (Km + S));
* Hill-regulated synthesis, activation or repression, with optional basal rate.

Everything else is reported, never approximated: the import fails with an error for
any construct that would change the dynamics (rules, events, delays, other rate laws,
multiple compartments), and warns for constructs that do not (constraints).

Semantics: SBML evaluates kinetic-law math numerically in the model's own units, and a
law gives the reaction extent per time. For concentration-based species the
concentration flux is law / V. Values are therefore read in model units and converted
once to SI, from which VITALIS units are chosen.
"""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.units import Quantity
from vitalis.interop.sbml.algebra import Poly, Rational, UnsupportedMath

MASS_ACTION = ("vitalis.kinetics.mass_action", "1.0.0")
MICHAELIS_MENTEN = ("vitalis.kinetics.michaelis_menten", "1.0.0")
MICHAELIS_MENTEN_VMAX = ("vitalis.kinetics.michaelis_menten_vmax", "1.0.0")
HILL_ACTIVATION = ("vitalis.regulation.hill_activation", "1.0.0")
HILL_REPRESSION = ("vitalis.regulation.hill_repression", "1.0.0")

#: Concentration display units, largest first: (symbol, mol/m^3 per unit).
_CONC_UNITS = (("M", 1e3), ("mM", 1.0), ("uM", 1e-3), ("nM", 1e-6), ("pM", 1e-9))

_REL_TOL = 1e-9


def _lib() -> Any:
    try:
        import libsbml
    except ImportError as exc:  # pragma: no cover - exercised only without the extra
        raise ImportError("SBML support needs python-libsbml: pip install 'vitalis[sbml]'") from exc
    return libsbml


@dataclass(frozen=True)
class ImportIssue:
    severity: str  # "error" | "warning" | "info"
    code: str
    element: str
    message: str

    def __str__(self) -> str:
        where = f" [{self.element}]" if self.element else ""
        return f"{self.severity.upper()} {self.code}{where}: {self.message}"


@dataclass
class SBMLImportReport:
    """Outcome of an import. ``model`` is None whenever there is an error."""

    issues: list[ImportIssue] = field(default_factory=list)
    model: ModelDefinition | None = None
    source_sha256: str = ""
    level: int = 0
    version: int = 0
    #: SBML species id -> VITALIS entity name (dynamic species only).
    species: dict[str, str] = field(default_factory=dict)
    #: SBML species id -> constant concentration (mM) folded into rate constants.
    folded: dict[str, float] = field(default_factory=dict)
    #: SBML compartment volume (L) and the concentration unit chosen for species.
    volume_litre: float = 1.0
    concentration_unit: str = "mM"
    #: Conversion back to the SBML model's own units (for comparing results): SI
    #: concentration (mol/m^3) per model concentration unit, the compartment size in model
    #: units, and seconds per model time unit.
    concentration_si_factor: float = 1.0
    volume_model: float = 1.0
    time_si_factor: float = 1.0

    @property
    def ok(self) -> bool:
        return not self.errors

    @property
    def errors(self) -> list[ImportIssue]:
        return [i for i in self.issues if i.severity == "error"]

    def add(self, severity: str, code: str, element: str, message: str) -> None:
        self.issues.append(ImportIssue(severity, code, element, message))

    def summary(self) -> str:
        return "\n".join(str(i) for i in self.issues) or "no issues"


class SBMLImportError(ValueError):
    def __init__(self, report: SBMLImportReport) -> None:
        super().__init__("SBML import failed:\n" + report.summary())
        self.report = report


# -- units --------------------------------------------------------------------------------

_BASE = {  # libsbml unit kind name -> (SI factor, dimension key)
    "mole": (1.0, "amount"),
    "litre": (1e-3, "volume"),
    "liter": (1e-3, "volume"),
    "metre": (1.0, "length"),
    "meter": (1.0, "length"),
    "second": (1.0, "time"),
    "gram": (1e-3, "mass"),
    "kilogram": (1.0, "mass"),
    "dimensionless": (1.0, ""),
    "item": (1.0, "count"),
}
#: Level 2 built-in unit identifiers, used when no unit definition overrides them.
_L2_BUILTIN = {"substance": "mole", "volume": "litre", "time": "second"}


def _unit(model: Any, uid: str, default: str) -> tuple[float, dict[str, float]]:
    """SI factor and dimensions of a unit id (a unit definition or a base kind)."""
    lib = _lib()
    uid = uid or default
    ud = model.getUnitDefinition(uid)
    if ud is None:
        uid = _L2_BUILTIN.get(uid, uid)
        if uid not in _BASE:
            raise UnsupportedMath(f"unknown unit '{uid}'")
        factor, dim = _BASE[uid]
        return factor, ({dim: 1.0} if dim else {})
    factor = 1.0
    dims: dict[str, float] = {}
    for i in range(ud.getNumUnits()):
        u = ud.getUnit(i)
        kind = lib.UnitKind_toString(u.getKind())
        if kind not in _BASE:
            raise UnsupportedMath(f"unit kind '{kind}' in '{uid}'")
        base, dim = _BASE[kind]
        exp = u.getExponentAsDouble()
        factor *= (u.getMultiplier() * 10.0 ** u.getScale() * base) ** exp
        if dim:
            dims[dim] = dims.get(dim, 0.0) + exp
    return factor, {k: v for k, v in dims.items() if v}


def _volume_dims(dims: dict[str, float]) -> bool:
    return dims == {"volume": 1.0} or dims == {"length": 3.0}


def _model_units(model: Any, level: int, report: SBMLImportReport) -> tuple[float, float, float]:
    """(substance, volume, time) SI factors of the model's default units."""
    names = {"substance": "mole", "volume": "litre", "time": "second"}
    attrs: dict[str, str] = {}
    if level >= 3:
        attrs = {
            "substance": model.getSubstanceUnits(),
            "volume": model.getVolumeUnits(),
            "time": model.getTimeUnits(),
        }
        extent = model.getExtentUnits()
        if extent and attrs["substance"] and extent != attrs["substance"]:
            f_ext, _ = _unit(model, extent, "mole")
            f_sub, _ = _unit(model, attrs["substance"], "mole")
            if not math.isclose(f_ext, f_sub, rel_tol=_REL_TOL):
                raise UnsupportedMath("extent units differ from substance units")
        for key, value in attrs.items():
            if not value:
                report.add(
                    "info",
                    "units.assumed",
                    "model",
                    f"no model {key} units declared; assumed {names[key]}",
                )
    else:  # Level 2: built-in defaults, overridable by unit definitions of the same id
        attrs = {k: k if model.getUnitDefinition(k) is not None else "" for k in names}
    s, s_dims = _unit(model, attrs["substance"], names["substance"])
    v, v_dims = _unit(model, attrs["volume"], names["volume"])
    t, t_dims = _unit(model, attrs["time"], names["time"])
    if s_dims != {"amount": 1.0}:
        raise UnsupportedMath(
            "substance units must be amounts (mole); item-based (count) SBML models are "
            "not supported"
        )
    if not _volume_dims(v_dims) or t_dims != {"time": 1.0}:
        raise UnsupportedMath("model volume or time units have the wrong dimensions")
    return s, v, t


def _rate_unit(conc: str, power: float) -> str:
    """Unit string for conc**power / s."""
    p = round(power)
    if p == 0:
        return "1/s"
    if p == 1:
        return f"{conc}/s"
    if p > 1:
        return f"{conc}^{p}/s"
    if p == -1:
        return f"1/({conc}*s)"
    return f"1/({conc}^{-p}*s)"


# -- import -------------------------------------------------------------------------------


@dataclass
class _Species:
    sid: str
    name: str
    conc_si: float  # mol/m^3 (= mM)
    dynamic: bool
    amount_symbol: bool  # hasOnlySubstanceUnits: the math symbol denotes an amount
    entity_type: str = EntityType.METABOLITE


def import_sbml(source: str | Path, *, name: str | None = None) -> SBMLImportReport:
    """Import an SBML file (path) or document (XML text). Never raises for unsupported
    content: inspect ``report.ok`` / ``report.issues``. ``require_ok`` raises instead."""
    lib = _lib()
    report = SBMLImportReport()
    text = source.read_text() if isinstance(source, Path) else str(source)
    if isinstance(source, str) and not source.lstrip().startswith("<"):
        text = Path(source).read_text()
    report.source_sha256 = hashlib.sha256(text.encode()).hexdigest()
    doc = lib.readSBMLFromString(text)
    for i in range(doc.getNumErrors()):
        err = doc.getError(i)
        if err.getSeverity() >= lib.LIBSBML_SEV_ERROR:
            report.add("error", "sbml.invalid", f"line {err.getLine()}", err.getMessage().strip())
    model = doc.getModel()
    if model is None:
        report.add("error", "sbml.no_model", "", "document contains no model")
        return report
    if report.errors:
        return report
    report.level, report.version = doc.getLevel(), doc.getVersion()
    namespaces = doc.getNamespaces()
    for i in range(namespaces.getNumNamespaces()):
        uri = namespaces.getURI(i)
        # Level 3 packages declare their own namespace; core and MathML do not count
        if "sbml.org/sbml/level3/" in uri and not uri.rstrip("/").endswith("/core"):
            report.add(
                "error",
                "sbml.package",
                namespaces.getPrefix(i) or uri,
                f"SBML package {uri} is not supported",
            )

    for option in ("expandFunctionDefinitions", "expandInitialAssignments"):
        props = lib.ConversionProperties()
        props.addOption(option, True)
        if model.getNumFunctionDefinitions() or model.getNumInitialAssignments():
            if doc.convert(props) != lib.LIBSBML_OPERATION_SUCCESS:
                report.add("error", "sbml.convert", "", f"libsbml could not {option}")
            model = doc.getModel()
    if model.getNumInitialAssignments():
        for i in range(model.getNumInitialAssignments()):
            ia = model.getInitialAssignment(i)
            report.add(
                "error",
                "unsupported.initial_assignment",
                ia.getSymbol(),
                "initial assignment could not be evaluated to a number",
            )

    _check_unsupported_structure(model, report)
    try:
        substance_f, volume_f, time_f = _model_units(model, report.level, report)
    except UnsupportedMath as exc:
        report.add("error", "unsupported.units", "model", str(exc))
        return report

    rule_targets = {model.getRule(i).getVariable() for i in range(model.getNumRules())}
    event_targets = {
        model.getEvent(i).getEventAssignment(j).getVariable()
        for i in range(model.getNumEvents())
        for j in range(model.getEvent(i).getNumEventAssignments())
    }

    # compartment: exactly one may hold dynamic species
    species_raw = [model.getSpecies(i) for i in range(model.getNumSpecies())]
    dynamic_comps = {
        s.getCompartment()
        for s in species_raw
        if not s.getBoundaryCondition() and not s.getConstant()
    }
    comp_ids = dynamic_comps or {s.getCompartment() for s in species_raw}
    if len(comp_ids) > 1:
        report.add(
            "error",
            "unsupported.multiple_compartments",
            ", ".join(sorted(comp_ids)),
            "species live in several compartments; VITALIS molecular models are a single "
            "well-mixed volume",
        )
        return report
    if not comp_ids:
        report.add("error", "sbml.no_species", "", "model has no species")
        return report
    comp = model.getCompartment(next(iter(comp_ids)))
    if comp.isSetSpatialDimensions() and comp.getSpatialDimensionsAsDouble() != 3:
        report.add(
            "error",
            "unsupported.compartment_dimensions",
            comp.getId(),
            "only 3-dimensional compartments are supported",
        )
        return report
    if not comp.isSetSize() or comp.getId() in rule_targets | event_targets:
        report.add(
            "error",
            "unsupported.compartment_size",
            comp.getId(),
            "compartment needs a constant, numeric size",
        )
        return report
    try:
        comp_f = volume_f
        if comp.getUnits():
            comp_f, comp_dims = _unit(model, comp.getUnits(), "litre")
            if not _volume_dims(comp_dims):
                raise UnsupportedMath("compartment units are not a volume")
    except UnsupportedMath as exc:
        report.add("error", "unsupported.units", comp.getId(), str(exc))
        return report
    V = comp.getSize()  # model units, used numerically inside rate laws
    if V <= 0:
        report.add("error", "sbml.compartment_size", comp.getId(), "size must be positive")
        return report
    conc_f = substance_f / comp_f  # SI (mol/m^3) per model concentration unit
    report.volume_litre = V * comp_f / 1e-3
    report.concentration_si_factor, report.volume_model = conc_f, V
    report.time_si_factor = time_f

    # species
    names = [s.getName() or s.getId() for s in species_raw]
    species: dict[str, _Species] = {}
    for s, label in zip(species_raw, names, strict=True):
        sid = s.getId()
        unique = names.count(label) == 1
        if s.getSubstanceUnits():
            try:
                f_sub, _ = _unit(model, s.getSubstanceUnits(), "mole")
            except UnsupportedMath as exc:
                report.add("error", "unsupported.units", sid, str(exc))
                continue
            if not math.isclose(f_sub, substance_f, rel_tol=_REL_TOL):
                report.add(
                    "error",
                    "unsupported.species_units",
                    sid,
                    "species substance units differ from the model's",
                )
                continue
        if s.isSetInitialConcentration():
            conc_model = s.getInitialConcentration()
        elif s.isSetInitialAmount():
            conc_model = s.getInitialAmount() / V
        else:
            report.add("error", "sbml.no_initial_value", sid, "species has no initial value")
            continue
        if sid in rule_targets or sid in event_targets:
            report.add(
                "error",
                "unsupported.rule_target",
                sid,
                "species is changed by a rule or event",
            )
            continue
        dynamic = not s.getBoundaryCondition() and not s.getConstant()
        species[sid] = _Species(
            sid=sid,
            name=label if unique else sid,
            conc_si=conc_model * conc_f,
            dynamic=dynamic,
            amount_symbol=s.getHasOnlySubstanceUnits(),
        )

    params: dict[str, float] = {}
    for i in range(model.getNumParameters()):
        p = model.getParameter(i)
        if p.getId() in rule_targets | event_targets:
            report.add(
                "error",
                "unsupported.rule_target",
                p.getId(),
                "parameter is changed by a rule or event",
            )
            continue
        if not p.isSetValue():
            report.add("error", "sbml.no_value", p.getId(), "parameter has no value")
            continue
        if not p.getConstant():
            report.add(
                "info",
                "sbml.non_constant_parameter",
                p.getId(),
                "declared non-constant but nothing changes it; treated as constant",
            )
        params[p.getId()] = p.getValue()
    compartments = {
        model.getCompartment(i).getId(): model.getCompartment(i).getSize()
        for i in range(model.getNumCompartments())
        if model.getCompartment(i).isSetSize()
    }
    if report.errors:
        return report

    # choose a display concentration unit from the largest initial concentration
    peak = max((sp.conc_si for sp in species.values() if sp.dynamic), default=0.0)
    unit, unit_si = "mM", 1.0
    if peak > 0:
        for sym, f in _CONC_UNITS:
            if peak / f >= 1.0:
                unit, unit_si = sym, f
                break
        else:
            unit, unit_si = _CONC_UNITS[-1]
    report.concentration_unit = unit

    reactions: list[tuple[str, list[_Draft]]] = []
    enzymes: set[str] = set()
    for i in range(model.getNumReactions()):
        rxn = model.getReaction(i)
        try:
            bindings = _import_reaction(
                rxn,
                species=species,
                params=params,
                compartments=compartments,
                volume=V,
                conc_f=conc_f,
                time_f=time_f,
                unit=unit,
                unit_si=unit_si,
                enzymes=enzymes,
                report=report,
            )
        except UnsupportedMath as exc:
            report.add("error", "unsupported.rate_law", rxn.getId(), str(exc))
            continue
        reactions.append((rxn.getId(), bindings))
    if report.errors:
        return report

    # assemble the model
    model_name = name or model.getName() or model.getId() or "imported SBML model"
    out = ModelDefinition(
        model_name,
        description=(
            f"Imported from SBML Level {report.level} Version {report.version} "
            f"(model '{model.getId()}', sha256 {report.source_sha256[:12]})."
        ),
        assumptions=[
            "Imported from SBML: a single well-mixed compartment of "
            f"{report.volume_litre:g} L; rate laws recognised as VITALIS mechanisms.",
        ],
    )
    entities: dict[str, BiologicalEntity] = {}
    for sp in species.values():
        if not sp.dynamic:
            report.folded[sp.sid] = sp.conc_si
            continue
        etype = EntityType.PROTEIN if sp.sid in enzymes else sp.entity_type
        ent = out.graph.add_entity(
            BiologicalEntity(
                entity_type=etype,
                name=sp.name,
                source_references=[f"sbml:{sp.sid}"],
            )
        )
        entities[sp.sid] = ent
        report.species[sp.sid] = sp.name
        out.set_initial(ent.id, Quantity(value=sp.conc_si / unit_si, unit=unit))
    for _rid, drafts in reactions:
        for draft in drafts:
            out.add_binding(draft.build(entities))
    if report.folded:
        report.add(
            "info",
            "import.constant_species",
            ", ".join(sorted(report.folded)),
            "boundary/constant species are not simulated; their concentrations are folded "
            "into the rate constants of the reactions that use them",
        )
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.compiler import validate_model

    for issue in validate_model(out, default_registry(), Representation.CONCENTRATION).issues:
        if issue.severity.value == "error":
            report.add("error", "import.invalid_model", str(issue.subject_id or ""), issue.message)
    if report.errors:
        return report
    report.model = out
    return report


def require_ok(report: SBMLImportReport) -> ModelDefinition:
    if not report.ok or report.model is None:
        raise SBMLImportError(report)
    return report.model


def _check_unsupported_structure(model: Any, report: SBMLImportReport) -> None:
    lib = _lib()
    for i in range(model.getNumRules()):
        rule = model.getRule(i)
        kind = (
            "algebraic rule"
            if rule.isAlgebraic()
            else "rate rule"
            if rule.isRate()
            else "assignment rule"
        )
        report.add(
            "error",
            "unsupported.rule",
            rule.getVariable() or f"rule {i}",
            f"{kind} ({lib.formulaToL3String(rule.getMath())}) is not supported",
        )
    for i in range(model.getNumEvents()):
        ev = model.getEvent(i)
        report.add(
            "error",
            "unsupported.event",
            ev.getId() or f"event {i}",
            "SBML events are not supported (use VITALIS interventions for timed changes)",
        )
    for i in range(model.getNumConstraints()):
        report.add(
            "warning",
            "ignored.constraint",
            f"constraint {i}",
            "constraints only check a simulation; they are not imported",
        )
    for i in range(model.getNumReactions()):
        rxn = model.getReaction(i)
        if rxn.isSetFast() and rxn.getFast():
            report.add(
                "error",
                "unsupported.fast_reaction",
                rxn.getId(),
                "fast reactions are not supported",
            )


@dataclass(frozen=True)
class _PortRef:
    species: str  # SBML species id
    stoichiometry: int


def _stoichiometry(refs: Any, species: dict[str, _Species], rid: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for i in range(refs.size()):
        ref = refs.get(i)
        if ref.isSetStoichiometryMath():
            raise UnsupportedMath(f"stoichiometryMath on '{ref.getSpecies()}'")
        if ref.getId() and ref.getConstant() is False:
            raise UnsupportedMath(f"variable stoichiometry on '{ref.getSpecies()}'")
        st = ref.getStoichiometry() if ref.isSetStoichiometry() else 1.0
        if not float(st).is_integer() or st <= 0:
            raise UnsupportedMath(f"non-integer stoichiometry {st:g} on '{ref.getSpecies()}'")
        sp = species[ref.getSpecies()]
        if sp.dynamic:
            out[sp.sid] = out.get(sp.sid, 0) + int(st)
    return out


def _to_rational(node: Any, resolve: Any) -> Rational:
    lib = _lib()
    t = node.getType()
    kids = [node.getChild(i) for i in range(node.getNumChildren())]
    if t in (lib.AST_INTEGER, lib.AST_REAL, lib.AST_REAL_E, lib.AST_RATIONAL):
        return Rational.const(float(node.getValue()))
    if t == lib.AST_CONSTANT_E:
        return Rational.const(math.e)
    if t == lib.AST_CONSTANT_PI:
        return Rational.const(math.pi)
    if t == lib.AST_NAME:
        return resolve(node.getName())  # type: ignore[no-any-return]
    if t == lib.AST_PLUS:
        out = Rational.const(0.0)
        for k in kids:
            out = out + _to_rational(k, resolve)
        return out
    if t == lib.AST_MINUS:
        if len(kids) == 1:
            return -_to_rational(kids[0], resolve)
        return _to_rational(kids[0], resolve) - _to_rational(kids[1], resolve)
    if t == lib.AST_TIMES:
        out = Rational.const(1.0)
        for k in kids:
            out = out * _to_rational(k, resolve)
        return out
    if t == lib.AST_DIVIDE:
        return _to_rational(kids[0], resolve) / _to_rational(kids[1], resolve)
    if t in (lib.AST_POWER, lib.AST_FUNCTION_POWER):
        exponent = _to_rational(kids[1], resolve).constant_value()
        if exponent is None:
            raise UnsupportedMath("exponent depends on a species")
        return _to_rational(kids[0], resolve).power(exponent)
    if t == lib.AST_FUNCTION_ROOT:
        degree = _to_rational(kids[0], resolve).constant_value() if len(kids) == 2 else 2.0
        if not degree:
            raise UnsupportedMath("root degree must be a non-zero number")
        return _to_rational(kids[-1], resolve).power(1.0 / degree)
    raise UnsupportedMath(f"'{lib.formulaToL3String(node)}' is outside the supported math")


def _import_reaction(
    rxn: Any,
    *,
    species: dict[str, _Species],
    params: dict[str, float],
    compartments: dict[str, float],
    volume: float,
    conc_f: float,
    time_f: float,
    unit: str,
    unit_si: float,
    enzymes: set[str],
    report: SBMLImportReport,
) -> list[_Draft]:
    lib = _lib()
    rid = rxn.getId()
    label = rxn.getName() or rid
    if not rxn.isSetKineticLaw() or not rxn.getKineticLaw().isSetMath():
        raise UnsupportedMath("reaction has no kinetic law")
    law = rxn.getKineticLaw()
    local = {}
    for i in range(law.getNumParameters()):  # L2 local parameters; L3 local parameters
        lp = law.getParameter(i)
        local[lp.getId()] = lp.getValue()
    if hasattr(law, "getNumLocalParameters"):
        for i in range(law.getNumLocalParameters()):
            lp = law.getLocalParameter(i)
            local[lp.getId()] = lp.getValue()

    def resolve(sym: str) -> Rational:
        if sym in local:
            return Rational.const(local[sym])
        if sym in species:
            sp = species[sym]
            conc_model = sp.conc_si / conc_f
            if not sp.dynamic:
                return Rational.const(conc_model * (volume if sp.amount_symbol else 1.0))
            return Rational.symbol(sp.sid, volume if sp.amount_symbol else 1.0)
        if sym in params:
            return Rational.const(params[sym])
        if sym in compartments:
            return Rational.const(compartments[sym])
        raise UnsupportedMath(f"unknown symbol '{sym}'")

    flux = _to_rational(law.getMath(), resolve) / Rational.const(volume)
    reactants = _stoichiometry(rxn.getListOfReactants(), species, rid)
    products = _stoichiometry(rxn.getListOfProducts(), species, rid)
    modifiers = {rxn.getModifier(i).getSpecies() for i in range(rxn.getNumModifiers())}
    formula = lib.formulaToL3String(law.getMath())
    if not reactants and not products:
        report.add(
            "info",
            "import.inert_reaction",
            rid,
            "reaction only involves constant or boundary species; it changes no simulated "
            "state and is omitted",
        )
        return []
    bindings = _classify(
        flux,
        reactants=reactants,
        products=products,
        label=label,
        conc_f=conc_f,
        time_f=time_f,
        unit=unit,
        unit_si=unit_si,
        enzymes=enzymes,
    )
    if flux.num.is_zero():
        report.add(
            "warning",
            "import.zero_rate",
            rid,
            f"rate law {formula} evaluates to zero; imported as mass action with k = 0",
        )
    used = flux.num.symbols() | flux.den.symbols()
    undeclared = used - set(reactants) - set(products) - modifiers
    if undeclared:
        report.add(
            "warning",
            "sbml.undeclared_modifier",
            rid,
            f"rate law uses {sorted(undeclared)} without declaring them as modifiers",
        )
    kinds = ", ".join(sorted({b.mechanism[0].rsplit(".", 1)[-1] for b in bindings}))
    report.add("info", "import.reaction", rid, f"{formula}  ->  {kinds}")
    return bindings


@dataclass(frozen=True)
class _Draft:
    """A binding whose ports still name SBML species ids (entities do not exist yet)."""

    label: str
    mechanism: tuple[str, str]
    ports: dict[str, list[_PortRef]]
    parameters: dict[str, Quantity]

    def build(self, entities: dict[str, BiologicalEntity]) -> MechanismBinding:
        return MechanismBinding(
            label=self.label,
            mechanism_key=self.mechanism[0],
            mechanism_version=self.mechanism[1],
            ports={
                port: [
                    PortBinding(entity_id=entities[r.species].id, stoichiometry=r.stoichiometry)
                    for r in refs
                ]
                for port, refs in self.ports.items()
            },
            parameters=self.parameters,
        )


def _binding(
    label: str,
    mech: tuple[str, str],
    ports: dict[str, list[_PortRef]],
    params: dict[str, Quantity],
) -> _Draft:
    return _Draft(label, mech, ports, params)


def _close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=_REL_TOL, abs_tol=0.0)


def _classify(
    flux: Rational,
    *,
    reactants: dict[str, int],
    products: dict[str, int],
    label: str,
    conc_f: float,
    time_f: float,
    unit: str,
    unit_si: float,
    enzymes: set[str],
) -> list[_Draft]:
    """Map a concentration flux (model units) onto VITALIS mechanisms."""

    def conc(value_model: float, power: float = 1.0) -> float:
        """Model-unit value of dimension conc^power -> value in ``unit``^power."""
        return float(value_model * (conc_f / unit_si) ** power)

    def rate_q(value_model: float, conc_power: float) -> Quantity:
        si = value_model * conc_f**conc_power / time_f  # mol/m^3 ** p / s
        return Quantity(value=si / unit_si**conc_power, unit=_rate_unit(unit, conc_power))

    def mass_action(lab: str, k_model: float, rs: dict[str, int], ps: dict[str, int]) -> _Draft:
        order = sum(rs.values())
        return _binding(
            lab,
            MASS_ACTION,
            {
                "reactants": [_PortRef(s, n) for s, n in sorted(rs.items())],
                "products": [_PortRef(s, n) for s, n in sorted(ps.items())],
            },
            {"k": rate_q(k_model, 1 - order)},
        )

    def integer_powers(powers: tuple[tuple[str, float], ...]) -> dict[str, int]:
        out = {}
        for s, e in powers:
            if not float(e).is_integer() or e < 0:
                raise UnsupportedMath(f"non-elementary exponent {e:g} on '{s}'")
            out[s] = int(e)
        return out

    def with_catalysts(
        powers: dict[str, int], consumed: dict[str, int], produced: dict[str, int]
    ) -> tuple[dict[str, int], dict[str, int]]:
        """Species in the rate law beyond the consumed ones act as catalysts: bound as
        both reactant and product so their rate dependence is kept and they are not
        consumed."""
        rs, ps = dict(consumed), dict(produced)
        for s, e in powers.items():
            extra = e - consumed.get(s, 0)
            if extra < 0:
                raise UnsupportedMath(
                    f"rate law order {e} in '{s}' is below its stoichiometry "
                    f"{consumed[s]} (not mass action)"
                )
            if extra:
                rs[s] = rs.get(s, 0) + extra
                ps[s] = ps.get(s, 0) + extra
        missing = set(consumed) - set(powers)
        if missing:
            raise UnsupportedMath(f"rate law does not depend on reactants {sorted(missing)}")
        return rs, ps

    if flux.num.is_zero():  # e.g. a rate constant of 0: exact as mass action with k = 0
        if not reactants and not products:
            raise UnsupportedMath("reaction has no species and a zero rate")
        return [mass_action(label, 0.0, reactants, products)]

    den = flux.den.as_dict
    terms = flux.num.terms
    if den == {(): 1.0}:
        pos = [(p, c) for p, c in terms if c > 0]
        neg = [(p, -c) for p, c in terms if c < 0]
        if len(pos) == 1 and not neg:
            p, c = pos[0]
            rs, ps = with_catalysts(integer_powers(p), reactants, products)
            return [mass_action(label, c, rs, ps)]
        if len(pos) == 1 and len(neg) == 1:
            (pf, kf), (pb, kb) = pos[0], neg[0]
            rs_f, ps_f = with_catalysts(integer_powers(pf), reactants, products)
            rs_b, ps_b = with_catalysts(integer_powers(pb), products, reactants)
            return [
                mass_action(f"{label} (forward)", kf, rs_f, ps_f),
                mass_action(f"{label} (reverse)", kb, rs_b, ps_b),
            ]
        raise UnsupportedMath("rate law is not a (reversible) mass-action expression")

    # saturable forms: denominator a + b * X^n
    if len(den) == 2 and () in den:
        a = den[()]
        (xpow, b) = next((p, c) for p, c in den.items() if p != ())
        if len(xpow) != 1 or a <= 0 or b <= 0:
            raise UnsupportedMath("denominator is not of the form K + X^n")
        x, n = xpow[0]
        kn = a / b
        num = {p: c / b for p, c in terms}

        # Michaelis-Menten: S -> P with v = Vmax S / (Km + S) or kcat E S / (Km + S)
        if n == 1 and reactants == {x: 1} and len(num) == 1:
            ((p, c),) = num.items()
            powers = dict(p)
            if any(v <= 0 for v in products.values()) or len(products) > 1:
                raise UnsupportedMath("Michaelis-Menten needs at most one product")
            prod_ports = [_PortRef(s, n_) for s, n_ in products.items()]
            if powers == {x: 1.0}:
                if c <= 0:
                    raise UnsupportedMath("negative maximal rate")
                return [
                    _binding(
                        label,
                        MICHAELIS_MENTEN_VMAX,
                        {"substrate": [_PortRef(x, 1)], "product": prod_ports},
                        {
                            "Vmax": rate_q(c, 1.0),
                            "Km": Quantity(value=conc(kn), unit=unit),
                        },
                    )
                ]
            enz = [s for s in powers if s != x]
            if len(enz) == 1 and powers == {x: 1.0, enz[0]: 1.0} and len(prod_ports) == 1:
                if c <= 0:
                    raise UnsupportedMath("negative turnover number")
                enzymes.add(enz[0])
                return [
                    _binding(
                        label,
                        MICHAELIS_MENTEN,
                        {
                            "substrate": [_PortRef(x, 1)],
                            "product": prod_ports,
                            "enzyme": [_PortRef(enz[0], 1)],
                        },
                        {
                            "kcat": rate_q(c, 0.0),
                            "Km": Quantity(value=conc(kn), unit=unit),
                        },
                    )
                ]
            raise UnsupportedMath("saturable law is not a recognised Michaelis-Menten form")

        # Hill-regulated synthesis: -> P, v = (a0 + a1 X^n) / (K^n + X^n)
        if not reactants and len(products) == 1 and set(num) <= {(), xpow}:
            ((prod, pst),) = products.items()
            if pst != 1 or prod == x:
                raise UnsupportedMath("Hill synthesis needs one product (stoichiometry 1)")
            a0, a1 = num.get((), 0.0), num.get(xpow, 0.0)
            act = (a0 / kn, a1 - a0 / kn)  # (basal, vmax) as activation
            rep = (a1, a0 / kn - a1)  # (basal, vmax) as repression
            tol = 1e-12 * max(abs(a1), abs(a0 / kn), 1e-300)
            if act[0] >= -tol and act[1] > tol:
                mech, (basal, vmax) = HILL_ACTIVATION, act
            elif rep[0] >= -tol and rep[1] > tol:
                mech, (basal, vmax) = HILL_REPRESSION, rep
            else:
                raise UnsupportedMath("Hill law has a negative basal or maximal rate")
            return [
                _binding(
                    label,
                    mech,
                    {"product": [_PortRef(prod, 1)], "regulator": [_PortRef(x, 1)]},
                    {
                        "basal": rate_q(max(basal, 0.0), 1.0),
                        "vmax": rate_q(vmax, 1.0),
                        "K": Quantity(value=conc(kn ** (1.0 / n)), unit=unit),
                        "n": Quantity(value=n, unit="1"),
                    },
                )
            ]
        raise UnsupportedMath("saturable law is not a recognised Michaelis-Menten or Hill form")
    raise UnsupportedMath("rate law form not recognised")


__all__ = [
    "ImportIssue",
    "Poly",
    "SBMLImportError",
    "SBMLImportReport",
    "import_sbml",
    "require_ok",
]
