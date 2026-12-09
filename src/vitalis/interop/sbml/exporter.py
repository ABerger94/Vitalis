"""Export a VITALIS molecular model to SBML Level 3 Version 2 (core).

The exported document is one well-mixed compartment whose species are the model's
molecular entities. Each mechanism binding becomes one reaction whose kinetic law is the
mechanism's own rate formula, multiplied by the compartment size (SBML kinetic laws give
extent per time, VITALIS rates give concentration per time).

Units: substance mole, volume litre, time second; species concentrations are therefore
in mol/L, and every parameter carries a unit definition derived from its VITALIS unit.
Parameters are written as local parameters of their reaction, so two bindings of the same
mechanism never collide.

Only the mechanisms with an exact SBML core equivalent are exported; anything else
(cellular mechanisms, scale bridges, count-based state) is reported, never approximated.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.units import BASE_DIMENSIONS, Quantity, UnitError
from vitalis.interop.sbml.importer import (
    HILL_ACTIVATION,
    HILL_REPRESSION,
    MASS_ACTION,
    MICHAELIS_MENTEN,
    MICHAELIS_MENTEN_VMAX,
    ImportIssue,
    _lib,
)

_AMOUNT = BASE_DIMENSIONS.index("amount")
_LENGTH = BASE_DIMENSIONS.index("length")
_TIME = BASE_DIMENSIONS.index("time")

#: SI concentration (mol/m^3) per mol/L.
_MOLAR_SI = 1e3
COMPARTMENT_ID = "cell"


@dataclass
class SBMLExportResult:
    """Outcome of an export. ``sbml`` is empty whenever there is an error."""

    sbml: str = ""
    issues: list[ImportIssue] = field(default_factory=list)
    #: VITALIS entity name -> SBML species id.
    species: dict[str, str] = field(default_factory=dict)
    #: VITALIS binding ref -> SBML reaction id.
    reactions: dict[str, str] = field(default_factory=dict)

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


class SBMLExportError(ValueError):
    def __init__(self, result: SBMLExportResult) -> None:
        super().__init__("SBML export failed:\n" + result.summary())
        self.result = result


class _Unsupported(Exception):
    pass


def _sid(text: str, taken: set[str]) -> str:
    """A unique SBML SId derived from ``text``."""
    base = re.sub(r"[^A-Za-z0-9_]", "_", text) or "x"
    if not re.match(r"[A-Za-z_]", base):
        base = "_" + base
    sid, n = base, 2
    while sid in taken:
        sid, n = f"{base}_{n}", n + 1
    taken.add(sid)
    return sid


def _conc_power(dims: tuple[int, ...]) -> tuple[int, int]:
    """(concentration exponent, time exponent) of a unit, or raise if it is not of the
    form (amount/volume)^c * time^t."""
    a, length, t = dims[_AMOUNT], dims[_LENGTH], dims[_TIME]
    others = [d for i, d in enumerate(dims) if i not in (_AMOUNT, _LENGTH, _TIME)]
    if length != -3 * a or any(others):
        raise _Unsupported(f"unit dimensions {dims} are not concentration^c * time^t")
    return a, t


class _Writer:
    def __init__(self, model: ModelDefinition, volume_litre: float) -> None:
        lib = _lib()
        self.lib = lib
        self.doc = lib.SBMLDocument(3, 2)
        self.m = self.doc.createModel()
        self.taken: set[str] = {COMPARTMENT_ID}
        self.model = model
        self.volume = volume_litre
        self.unit_ids: dict[tuple[int, int], str] = {}

    def check(self, code: int) -> None:
        if code != self.lib.LIBSBML_OPERATION_SUCCESS:
            raise RuntimeError(f"libsbml: {self.lib.OperationReturnValue_toString(code)}")

    def setup(self) -> None:
        lib, m = self.lib, self.m
        m.setId(_sid(self.model.name, self.taken))
        m.setName(self.model.name)
        m.setSubstanceUnits("mole")
        m.setVolumeUnits("litre")
        m.setTimeUnits("second")
        m.setExtentUnits("mole")
        c = m.createCompartment()
        c.setId(COMPARTMENT_ID)
        c.setSpatialDimensions(3)
        c.setSize(self.volume)
        c.setUnits("litre")
        c.setConstant(True)
        del lib

    def unit(self, c: int, t: int) -> str:
        """Unit definition id for (mol/L)^c * s^t."""
        if (c, t) in self.unit_ids:
            return self.unit_ids[(c, t)]
        if (c, t) == (0, 0):
            return "dimensionless"
        parts = []
        if c:
            parts.append("M" if c == 1 else f"M{c}".replace("-", "_inv"))
        if t:
            parts.append("per_s" if t == -1 else f"s{t}".replace("-", "_inv"))
        uid = _sid("_".join(parts), self.taken)
        ud = self.m.createUnitDefinition()
        ud.setId(uid)
        for kind, exp in (
            (self.lib.UNIT_KIND_MOLE, c),
            (self.lib.UNIT_KIND_LITRE, -c),
            (self.lib.UNIT_KIND_SECOND, t),
        ):
            if exp:
                u = ud.createUnit()
                u.setKind(kind)
                u.setExponent(exp)
                u.setScale(0)
                u.setMultiplier(1.0)
        self.unit_ids[(c, t)] = uid
        return uid


def _value_and_power(q: Quantity) -> tuple[float, int, int]:
    try:
        dims = q.parsed_unit.dimensions
    except UnitError as exc:  # pragma: no cover - Quantity validates its unit
        raise _Unsupported(str(exc)) from exc
    c, t = _conc_power(dims)
    return q.to_si() / _MOLAR_SI**c, c, t


def export_sbml(model: ModelDefinition, *, volume_litre: float = 1.0) -> SBMLExportResult:
    """Write ``model`` as SBML L3V2. Check ``result.ok``; see :func:`require_exported`."""
    result = SBMLExportResult()
    if model.bridges:
        result.add(
            "error",
            "export.unsupported_bridge",
            "",
            "scale bridges couple molecular state to cellular mechanisms and have no SBML "
            "core equivalent",
        )
        return result
    if volume_litre <= 0:
        result.add("error", "export.volume", "", "compartment volume must be positive")
        return result

    w = _Writer(model, volume_litre)
    w.setup()

    # species: every entity bound to a mechanism or given an initial condition
    used: dict[Any, None] = {}
    for b in model.bindings.values():
        for refs in b.ports.values():
            for pb in refs:
                used[pb.entity_id] = None
    initial = {}
    for ic in model.initial_conditions:
        if ic.variable != "amount":
            result.add(
                "error",
                "export.unsupported_variable",
                str(ic.entity_id),
                f"state variable '{ic.variable}' is not a molecular concentration",
            )
            continue
        initial[ic.entity_id] = ic.value
        used[ic.entity_id] = None
    sids: dict[Any, str] = {}
    for eid in used:
        ent = model.graph.get_entity(eid)
        q = initial.get(eid)
        try:
            if q is None:
                conc = 0.0
            else:
                conc, c, t = _value_and_power(q)
                if (c, t) != (1, 0):
                    raise _Unsupported(f"initial value unit '{q.unit}' is not a concentration")
        except _Unsupported as exc:
            result.add("error", "export.unsupported_units", ent.name, str(exc))
            continue
        sid = _sid(ent.name, w.taken)
        s = w.m.createSpecies()
        s.setId(sid)
        s.setName(ent.name)
        s.setCompartment(COMPARTMENT_ID)
        s.setInitialConcentration(conc)
        s.setSubstanceUnits("mole")
        s.setHasOnlySubstanceUnits(False)
        s.setBoundaryCondition(False)
        s.setConstant(False)
        sids[eid] = sid
        result.species[ent.name] = sid
    if result.errors:
        return result

    for b in model.bindings.values():
        try:
            _write_reaction(w, b, sids, result)
        except _Unsupported as exc:
            result.add("error", "export.unsupported_mechanism", b.ref, str(exc))
    if result.errors:
        return result

    w.doc.checkConsistency()
    for i in range(w.doc.getNumErrors()):
        err = w.doc.getError(i)
        if err.getSeverity() >= w.lib.LIBSBML_SEV_ERROR:
            result.add("error", "export.inconsistent", "", err.getMessage().strip())
        elif err.getSeverity() == w.lib.LIBSBML_SEV_WARNING:
            result.add("warning", "export.sbml_warning", "", err.getMessage().strip())
    if result.errors:
        return result
    result.sbml = w.lib.writeSBMLToString(w.doc)
    return result


def require_exported(result: SBMLExportResult) -> str:
    if not result.ok or not result.sbml:
        raise SBMLExportError(result)
    return result.sbml


def _refs(b: MechanismBinding, port: str) -> list[PortBinding]:
    refs = b.ports.get(port, [])
    for pb in refs:
        if pb.variable != "amount":
            raise _Unsupported(f"port '{port}' binds state variable '{pb.variable}'")
    return refs


def _write_reaction(
    w: _Writer, b: MechanismBinding, sids: dict[Any, str], result: SBMLExportResult
) -> None:
    key = (b.mechanism_key, b.mechanism_version)
    if key == MASS_ACTION:
        reactants, products, modifiers = _refs(b, "reactants"), _refs(b, "products"), []
        terms = ["k"] + [
            sids[r.entity_id] if r.stoichiometry == 1 else f"{sids[r.entity_id]}^{r.stoichiometry}"
            for r in reactants
        ]
        formula = " * ".join(terms)
    elif key == MICHAELIS_MENTEN:
        (s,), (e,) = _refs(b, "substrate"), _refs(b, "enzyme")
        reactants, products, modifiers = [s], _refs(b, "product"), [e]
        S, E = sids[s.entity_id], sids[e.entity_id]
        formula = f"kcat * {E} * {S} / (Km + {S})"
    elif key == MICHAELIS_MENTEN_VMAX:
        (s,) = _refs(b, "substrate")
        reactants, products, modifiers = [s], _refs(b, "product"), []
        S = sids[s.entity_id]
        formula = f"Vmax * {S} / (Km + {S})"
    elif key in (HILL_ACTIVATION, HILL_REPRESSION):
        (p,), (x,) = _refs(b, "product"), _refs(b, "regulator")
        reactants, products, modifiers = [], [p], [x]
        X = sids[x.entity_id]
        top = f"{X}^n" if key == HILL_ACTIVATION else "K^n"
        formula = f"basal + vmax * {top} / (K^n + {X}^n)"
    else:
        raise _Unsupported(
            f"mechanism {b.mechanism_key} {b.mechanism_version} has no SBML core export"
        )
    for r in (*reactants, *products):
        if r.stoichiometry != 1 and key != MASS_ACTION:
            raise _Unsupported("only mass-action reactions may have stoichiometry above 1")

    rxn = w.m.createReaction()
    rid = _sid(b.label or f"{b.mechanism_key.rsplit('.', 1)[-1]}", w.taken)
    rxn.setId(rid)
    if b.label:
        rxn.setName(b.label)
    rxn.setReversible(False)
    for refs, create in ((reactants, rxn.createReactant), (products, rxn.createProduct)):
        for r in refs:
            sr = create()
            sr.setSpecies(sids[r.entity_id])
            sr.setStoichiometry(float(r.stoichiometry))
            sr.setConstant(True)
    for r in modifiers:
        rxn.createModifier().setSpecies(sids[r.entity_id])

    law = rxn.createKineticLaw()
    for pname, q in b.parameters.items():
        value, c, t = _value_and_power(q)
        lp = law.createLocalParameter()
        lp.setId(pname)
        lp.setValue(value)
        lp.setUnits(w.unit(c, t))
    math = w.lib.parseL3Formula(f"{COMPARTMENT_ID} * ({formula})")
    if math is None:  # pragma: no cover - formulas are generated above
        raise RuntimeError(f"could not parse generated law {formula!r}")
    w.check(law.setMath(math))
    result.reactions[b.ref] = rid
