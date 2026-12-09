"""Shared immune signalling library (milestone A5): environment rules.

An *environment rule* computes derived shared environment variables from other
environment variables. Its ``modifier`` ports read inputs, its ``produced`` ports write
outputs, and the engine re-evaluates every rule, in dependency order, at the start of a
run and whenever an environment input changes (an intervention starts or ends). Nothing
changes in between, so the hazards that read these signals through scale bridges stay
piecewise constant and sampling stays exact (decision D8).

The rules work on *relative* quantities. Each output is normalized so that the
**disease reference** - every input at 1 - gives 1. A value of 0 means the signal is
absent (a healthy, immune-privileged scalp has no IFN-gamma drive). The directions of
effect are what the cited studies support; every functional form and parameter is an
assumption (see ``docs/research/alopecia/models/areata.md``).

The chain, after Xing et al. 2014 (R9) and Dai et al. 2016 (R26)::

    IFN-gamma drive ──► jak_stat_signalling ◄── JAK activity
                               │
                      interferon_response ──► CXCL9/10/11 (chemokine), IL-15
                               │
    regulation ──► cytotoxic_activity ◄── JAK activity (IL-15 signalling)
                               │
                      CD8+ NKG2D+ effector activity
                               │
    regulation ──► privilege_restoration ──► restoration drive

Immune suppression (lower JAK activity) and restoration of normal immune regulation
(higher regulatory tone) are separate inputs that act through different terms.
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
_IN, _OUT = PortRole.MODIFIER, PortRole.PRODUCED


class EnvironmentRuleMechanism(Mechanism):
    """Computes derived environment variables from environment inputs (decision D8)."""

    def flux(self, y: np.ndarray) -> float:
        raise NotImplementedError("environment rules are evaluated, not integrated")

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        """New values for the ``produced`` ports from the current values of the inputs
        (one-element arrays; dimensionless)."""
        raise NotImplementedError

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        for pdef in cls.contract.parameters:
            q = setup.parameters.get(pdef.name)
            if q is not None and q.value <= 0:
                report.error(
                    "mechanism.parameter_non_positive",
                    f"parameter '{pdef.name}' must be positive",
                    setup.binding_ref,
                )
        return report


def _port(name: str, role: PortRole, description: str, *, required: bool = True) -> PortDefinition:
    return PortDefinition(
        name=name, role=role, description=description, min_bindings=1 if required else 0
    )


def _param(name: str, description: str) -> ParameterDefinition:
    return ParameterDefinition(name=name, unit="1", description=description)


def _contract(
    key: str,
    name: str,
    description: str,
    ports: tuple[PortDefinition, ...],
    parameters: tuple[ParameterDefinition, ...],
    assumptions: tuple[str, ...],
    limitations: tuple[str, ...],
    implementation: str,
) -> MechanismContract:
    return MechanismContract(
        key=key,
        version="1.0.0",
        name=name,
        description=description,
        category=MechanismCategory.REGULATORY,
        execution_type=ExecutionType.ENVIRONMENT_RULE,
        supported_representations=(Representation.UNIT_POPULATION,),
        ports=ports,
        parameters=parameters,
        assumptions=(
            "Quasi-steady: the output follows its inputs at once (no immune kinetics).",
            *assumptions,
        ),
        limitations=(
            "Relative (dimensionless) quantities; 1 is the disease reference.",
            "Shared by every follicle (decision D4): no local, per-follicle signalling.",
            *limitations,
        ),
        implementation=f"vitalis.domain.mechanisms.library.immune:{implementation}",
    )


def _saturating(x: np.ndarray, K: float, n: float = 1.0) -> np.ndarray:
    """x^n / (K^n + x^n), scaled to 1 at x = 1."""
    x = np.maximum(x, 0.0)
    return np.asarray(x**n * (K**n + 1.0) / (K**n + x**n), dtype=float)


class JakStatSignalling(EnvironmentRuleMechanism):
    """IFN-gamma signalling through JAK1/2-STAT1."""

    contract = _contract(
        "vitalis.immune.jak_stat_signalling",
        "IFN-gamma JAK-STAT signalling",
        "Signal = JAK activity x saturating function of IFN-gamma drive "
        "(x^n (K^n + 1) / (K^n + x^n)); 1 at the disease reference, 0 without IFN-gamma.",
        (
            _port("cytokine", _IN, "IFN-gamma drive (relative)"),
            _port("jak", _IN, "JAK1/2 signalling capacity (1 = uninhibited)"),
            _port("signal", _OUT, "IFN-gamma-induced STAT1 signalling (relative)"),
        ),
        (
            _param("K", "Half-saturation of the IFN-gamma response (relative)."),
            _param("n", "Hill coefficient of the IFN-gamma response."),
        ),
        ("The signal scales in proportion to JAK capacity (JAK inhibition is linear).",),
        ("No receptor desensitization, SOCS feedback or STAT kinetics.",),
        "JakStatSignalling",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        h = _saturating(values["cytokine"], float(p["K"]), float(p["n"]))
        return {"signal": np.maximum(values["jak"], 0.0) * h}


class InterferonResponse(EnvironmentRuleMechanism):
    """IFN-inducible chemokines (CXCL9/10/11) and IL-15 from follicle epithelium."""

    contract = _contract(
        "vitalis.immune.interferon_response",
        "Interferon response: CXCL9/10/11 and IL-15",
        "Chemokine = k_chemokine x signal; IL-15 = k_il15 x signal.",
        (
            _port("signal", _IN, "IFN-gamma STAT1 signalling (relative)"),
            _port("chemokine", _OUT, "CXCL9/10/11 (relative)"),
            _port("il15", _OUT, "IL-15 presented by follicle epithelium (relative)"),
        ),
        (
            _param("k_chemokine", "Chemokine output per unit signal."),
            _param("k_il15", "IL-15 output per unit signal."),
        ),
        ("Both outputs are proportional to the IFN-gamma signal.",),
        ("CXCL9, CXCL10 and CXCL11 are lumped; no other IL-15 source.",),
        "InterferonResponse",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        s = np.maximum(values["signal"], 0.0)
        return {"chemokine": float(p["k_chemokine"]) * s, "il15": float(p["k_il15"]) * s}


class CytotoxicActivity(EnvironmentRuleMechanism):
    """CD8+ NKG2D+ T-cell activity: CXCR3-guided recruitment x IL-15 activation,
    restrained by immune regulation."""

    contract = _contract(
        "vitalis.immune.cytotoxic_activity",
        "CD8+ NKG2D+ cytotoxic activity",
        "Activity = recruitment(chemokine; K_chemokine) x activation(JAK x IL-15 x "
        "availability; K_il15) x (1 + rho) / (1 + rho x regulation), each saturating "
        "term scaled to 1 at the disease reference.",
        (
            _port("chemokine", _IN, "CXCL9/10/11 (relative)"),
            _port("il15", _IN, "IL-15 (relative)"),
            _port("jak", _IN, "JAK1/3 signalling capacity in T cells (1 = uninhibited)"),
            _port("regulation", _IN, "Immune regulatory tone (1 = reference)"),
            _port(
                "il15_availability",
                _IN,
                "Fraction of IL-15 not neutralized (1 = none neutralized)",
                required=False,
            ),
            _port("activity", _OUT, "CD8+ NKG2D+ effector activity (relative)"),
        ),
        (
            _param("K_chemokine", "Half-saturation of CXCR3-guided recruitment."),
            _param("K_il15", "Half-saturation of IL-15 activation."),
            _param("rho", "Strength of restraint by regulation."),
        ),
        (
            "Recruitment and activation multiply: no activity without either.",
            "Regulation divides activity; it does not act on the signals upstream.",
        ),
        ("No T-cell population dynamics, memory or exhaustion.",),
        "CytotoxicActivity",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        avail = values.get("il15_availability")
        il15 = values["il15"] * (1.0 if avail is None else np.maximum(avail, 0.0))
        recruit = _saturating(values["chemokine"], float(p["K_chemokine"]))
        activation = _saturating(np.maximum(values["jak"], 0.0) * il15, float(p["K_il15"]))
        rho = float(p["rho"])
        restraint = (1.0 + rho) / (1.0 + rho * np.maximum(values["regulation"], 0.0))
        return {"activity": recruit * activation * restraint}


class PrivilegeRestoration(EnvironmentRuleMechanism):
    """Drive to restore follicular immune privilege: regulation against effector
    activity."""

    contract = _contract(
        "vitalis.immune.privilege_restoration",
        "Immune privilege restoration drive",
        "Drive = regulation x (1 + kappa) / (1 + kappa x activity): 1 at the disease "
        "reference, 1 + kappa with regulation at 1 and no effector activity.",
        (
            _port("regulation", _IN, "Immune regulatory tone (1 = reference)"),
            _port("activity", _IN, "CD8+ NKG2D+ effector activity (relative)"),
            _port("drive", _OUT, "Privilege restoration drive (relative)"),
        ),
        (_param("kappa", "How strongly effector activity opposes restoration."),),
        (
            "Regulatory tone lumps regulatory T cells and local privilege guardians "
            "(alpha-MSH, TGF-beta1, IGF-1; R25).",
        ),
        ("No separate local and systemic regulation.",),
        "PrivilegeRestoration",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        kappa = float(p["kappa"])
        reg = np.maximum(values["regulation"], 0.0)
        return {"drive": reg * (1.0 + kappa) / (1.0 + kappa * np.maximum(values["activity"], 0.0))}


IMMUNE_MECHANISMS: tuple[type[EnvironmentRuleMechanism], ...] = (
    JakStatSignalling,
    InterferonResponse,
    CytotoxicActivity,
    PrivilegeRestoration,
)
