"""Transition rules: computations a unit makes when it takes a state transition.

A transition rule reads numeric variables of the moving unit (and of the shared
environment) through its ``modifier`` ports and writes new values of the unit's
variables through its ``produced`` ports, at the moment the unit takes the transition
named by the binding's ``transition`` (source and target states). It changes nothing
between transitions, so hazards stay piecewise constant and event sampling stays exact
(decision D6). Several rules triggered by the same transition run in dependency order:
a rule that reads a variable another rule writes runs after it (decision D7).

The androgen rules below are the androgenetic-alopecia mechanism chain (milestone A4).
They work on *relative* quantities (1 = a reference follicle), so every port binds a
dimensionless variable. Each states its evidence and its assumptions; the functional
forms are assumptions, the directions of effect are what the cited studies support
(see ``docs/research/alopecia/models/aga.md``).
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from vitalis.domain.mechanisms.base import Mechanism, MechanismSetup
from vitalis.domain.mechanisms.contract import (
    ExecutionType,
    MechanismCategory,
    MechanismContract,
    ParameterDefinition,
    PortDefinition,
    PortRole,
)
from vitalis.domain.representation import Representation
from vitalis.domain.validation import ValidationReport

Values = Mapping[str, np.ndarray]


class TransitionRuleMechanism(Mechanism):
    """Computes new unit-variable values when a unit takes a transition."""

    def flux(self, y: np.ndarray) -> float:
        raise NotImplementedError("transition rules act at transitions, not as fluxes")

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        """New values for the ``produced`` ports, from the current values of every bound
        port (arrays over the units taking the transition; SI, here dimensionless)."""
        raise NotImplementedError

    @classmethod
    def _positive(cls, setup: MechanismSetup, *names: str) -> ValidationReport:
        report = ValidationReport()
        for name in names:
            q = setup.parameters.get(name)
            if q is not None and q.value <= 0:
                report.error(
                    "mechanism.parameter_non_positive",
                    f"parameter '{name}' must be positive",
                    setup.binding_ref,
                )
        return report


def _port(name: str, role: PortRole, description: str, *, required: bool = True) -> PortDefinition:
    return PortDefinition(
        name=name, role=role, description=description, min_bindings=1 if required else 0
    )


def _param(name: str, description: str, **kw: Any) -> ParameterDefinition:
    return ParameterDefinition(name=name, unit="1", description=description, **kw)


def _contract(
    key: str,
    name: str,
    description: str,
    ports: tuple[PortDefinition, ...],
    parameters: tuple[ParameterDefinition, ...],
    assumptions: tuple[str, ...],
    limitations: tuple[str, ...],
    implementation: str,
    category: MechanismCategory = MechanismCategory.REGULATORY,
) -> MechanismContract:
    return MechanismContract(
        key=key,
        version="1.0.0",
        name=name,
        description=description,
        category=category,
        execution_type=ExecutionType.TRANSITION_RULE,
        supported_representations=(Representation.UNIT_POPULATION,),
        ports=ports,
        parameters=parameters,
        assumptions=(
            "Acts only when the unit takes the binding's transition; values hold in between.",
            *assumptions,
        ),
        limitations=(
            "Relative (dimensionless) quantities only: 1 is a reference follicle.",
            *limitations,
        ),
        implementation=f"vitalis.domain.mechanisms.library.transition_rule:{implementation}",
    )


_IN, _OUT = PortRole.MODIFIER, PortRole.PRODUCED


class AndrogenConversion(TransitionRuleMechanism):
    """Local DHT = k * 5-alpha-reductase activity * testosterone."""

    contract = _contract(
        "vitalis.hair.androgen_conversion",
        "Local androgen conversion",
        "Local dihydrotestosterone (DHT) formed from testosterone by the follicle's "
        "5-alpha-reductase: product = k * enzyme * substrate.",
        (
            _port("substrate", _IN, "Testosterone exposure (shared or local)"),
            _port("enzyme", _IN, "5-alpha-reductase activity of the follicle"),
            _port("product", _OUT, "Local DHT"),
        ),
        (_param("k", "Conversion constant (relative)."),),
        (
            "Conversion is first order in substrate and enzyme (substrate below "
            "saturation); local DHT is in quasi-steady state over a cycle.",
        ),
        ("Ignores aromatase, other androgens and DHT clearance.",),
        "AndrogenConversion",
        MechanismCategory.METABOLIC,
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        return {"product": float(p["k"]) * values["enzyme"] * values["substrate"]}


class ReceptorActivation(TransitionRuleMechanism):
    """Activated androgen receptor = receptor * L^n / (K^n + L^n)."""

    contract = _contract(
        "vitalis.hair.receptor_activation",
        "Androgen receptor activation",
        "Activated androgen receptor in the dermal papilla: receptor abundance times "
        "the fraction occupied by the ligand, activation = R * L^n / (K^n + L^n).",
        (
            _port("ligand", _IN, "Local DHT"),
            _port("receptor", _IN, "Androgen receptor abundance of the follicle"),
            _port("activation", _OUT, "Activated androgen receptor"),
        ),
        (
            _param("K", "Ligand level giving half occupancy (relative)."),
            _param("n", "Hill coefficient of occupancy."),
        ),
        (
            "Receptor occupancy follows a Hill function of local DHT; activation is "
            "proportional to receptor abundance (tissue sensitivity).",
        ),
        ("No receptor turnover, co-regulators or androgen-induced receptor changes.",),
        "ReceptorActivation",
    )

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        return cls._positive(setup, "K", "n")

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        K, n = float(p["K"]), float(p["n"])
        L = np.maximum(values["ligand"], 0.0) ** n
        return {"activation": values["receptor"] * L / (K**n + L)}


class PapillaResponse(TransitionRuleMechanism):
    """Growth signal of the dermal papilla from Wnt drive and inhibitory signals."""

    contract = _contract(
        "vitalis.hair.papilla_response",
        "Dermal papilla growth signal",
        "Net growth signal of the dermal papilla: W / (W + I), where the Wnt drive "
        "W = wnt / (1 + dkk1_gain * a) is reduced by androgen-induced DKK1 and the "
        "inhibitory signal I = inhibitory_tone + tgfb_gain * a (TGF-beta/BMP, PGD2) is "
        "raised by androgen-induced TGF-beta1; a is the activated androgen receptor.",
        (
            _port("activation", _IN, "Activated androgen receptor"),
            _port("growth_signal", _OUT, "Net growth signal (0 to 1)"),
        ),
        (
            _param("wnt", "Androgen-independent Wnt growth drive (relative)."),
            _param(
                "inhibitory_tone",
                "Androgen-independent inhibitory signalling: BMP, PGD2 (relative).",
            ),
            _param("dkk1_gain", "Wnt inhibition per unit of activated receptor (DKK1)."),
            _param("tgfb_gain", "Inhibitory signal per unit of activated receptor (TGF-b1)."),
        ),
        (
            "Growth and inhibitory signals combine as W / (W + I) (a saturating balance).",
            "DKK1 divides the Wnt drive; TGF-beta1 adds to the inhibitory tone.",
        ),
        (
            "Wnt and inhibitory tone are the same for every follicle; no cycle-phase "
            "dependence of BMP signalling.",
        ),
        "PapillaResponse",
    )

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        return cls._positive(setup, "wnt")

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        a = np.maximum(values["activation"], 0.0)
        W = float(p["wnt"]) / (1.0 + float(p["dkk1_gain"]) * a)
        inhibition = float(p["inhibitory_tone"]) + float(p["tgfb_gain"]) * a
        return {"growth_signal": W / (W + inhibition)}


class Miniaturization(TransitionRuleMechanism):
    """Follicle size and anagen duration scale with the growth signal at re-entry."""

    contract = _contract(
        "vitalis.hair.miniaturization",
        "Follicle miniaturization at anagen re-entry",
        "At each re-entry into anagen the follicle's size variables are multiplied by "
        "(g / setpoint)^size_gain and its anagen-duration modifier by "
        "(g / setpoint)^anagen_gain, where g is the growth signal. A follicle whose "
        "signal is below the setpoint shrinks a little more each cycle; above it, it "
        "recovers, up to each variable's valid range.",
        (
            _port("growth_signal", _IN, "Net growth signal"),
            _port("size", _OUT, "Relative follicle diameter"),
            _port("shaft", _OUT, "Relative hair-shaft diameter", required=False),
            _port("anagen", _OUT, "Anagen-duration modifier", required=False),
        ),
        (
            _param("setpoint", "Growth signal at which a follicle keeps its size."),
            _param("size_gain", "Exponent of the per-cycle size change."),
            _param("anagen_gain", "Exponent of the per-cycle anagen-duration change."),
        ),
        (
            "Size and anagen duration change only at anagen re-entry, by a factor that "
            "is a power of the growth signal relative to a setpoint.",
            "The shaft diameter follows the follicle diameter in proportion.",
        ),
        ("The power law and the setpoint are not derived from data.",),
        "Miniaturization",
        MechanismCategory.CELLULAR,
    )

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        return cls._positive(setup, "setpoint")

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        ratio = np.maximum(values["growth_signal"], 0.0) / float(p["setpoint"])
        size_factor = ratio ** float(p["size_gain"])
        out = {"size": values["size"] * size_factor}
        if "shaft" in values:
            out["shaft"] = values["shaft"] * size_factor
        if "anagen" in values:
            out["anagen"] = values["anagen"] * ratio ** float(p["anagen_gain"])
        return out


TRANSITION_RULE_MECHANISMS: tuple[type[TransitionRuleMechanism], ...] = (
    AndrogenConversion,
    ReceptorActivation,
    PapillaResponse,
    Miniaturization,
)
