"""Shared fibrosis signalling library (milestone A6): environment rules.

Like the immune library (``immune.py``), these are *environment rules* (decision D8):
each computes a derived shared environment variable from other environment variables,
quasi-steadily (the output follows its inputs at once), and the engine re-evaluates them
in dependency order at the start and whenever an input changes. They work on *relative*
quantities, each normalized so the **fibrotic reference** - every input at 1 - gives 1;
0 means absent (an uninjured follicle has no inflammation and no TGF-beta drive).

The chain, after Shin et al. 2023 (R28, scalp fibrosis) and the general wound-healing /
fibrosis literature (R29, R30)::

    TGF-beta drive ──► tgf_beta_signalling ◄── (TGF-beta blockade)
                               │
    inflammation ──► fibroblast_activation ──► activated myofibroblasts
                               │
    MMP degradation ──► ecm_remodelling ──► net ECM accumulation (fibrotic drive)

    inflammation ──► niche_injury ◄── niche protection ──► stem-cell niche injury

**Reversibility is a property of the follicle state machine, not of these rules**
(decision D9). The library deliberately exposes two kinds of output:

* ``inflammation`` and ``niche_injury`` drive *reversible* transitions (a follicle in an
  inflamed or niche-injured state can recover);
* ``fibrotic_drive`` (net ECM accumulation) drives the *irreversible* transition into an
  absorbing scarred state.

So "temporary inflammatory change" and "persistent fibrotic remodeling" are different
follicle states with different reversibility, reached by different library outputs. The
rules themselves carry no memory; the environment is externally driven (D4), so ECM is
not integrated here. Every functional form and parameter is an ASSUMPTION; see
``docs/research/alopecia/models/scarring.md``.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from vitalis.domain.mechanisms.contract import (
    ExecutionType,
    MechanismCategory,
    MechanismContract,
    ParameterDefinition,
    PortDefinition,
    PortRole,
)
from vitalis.domain.mechanisms.library.immune import EnvironmentRuleMechanism, _saturating
from vitalis.domain.representation import Representation

Values = Mapping[str, np.ndarray]
_IN, _OUT = PortRole.MODIFIER, PortRole.PRODUCED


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
            "Quasi-steady: the output follows its inputs at once (no ECM kinetics; ECM is "
            "not integrated - persistence is a follicle state, decision D9).",
            *assumptions,
        ),
        limitations=(
            "Relative (dimensionless) quantities; 1 is the fibrotic reference.",
            "Shared by every follicle (decision D4): no local, per-follicle fibrosis.",
            *limitations,
        ),
        implementation=f"vitalis.domain.mechanisms.library.fibrosis:{implementation}",
    )


class TgfBetaSignalling(EnvironmentRuleMechanism):
    """TGF-beta signalling through SMAD, the master driver of fibroblast activation."""

    contract = _contract(
        "vitalis.fibrosis.tgf_beta_signalling",
        "TGF-beta signalling",
        "Signal = availability x saturating function of the TGF-beta drive "
        "(x^n (K^n + 1) / (K^n + x^n)); 1 at the fibrotic reference, 0 without TGF-beta.",
        (
            _port("tgf_beta", _IN, "TGF-beta drive (relative)"),
            _port(
                "availability",
                _IN,
                "Fraction of TGF-beta not blocked (1 = none blocked)",
                required=False,
            ),
            _port("signal", _OUT, "TGF-beta / SMAD signalling (relative)"),
        ),
        (
            _param("K", "Half-saturation of the TGF-beta response (relative)."),
            _param("n", "Hill coefficient of the TGF-beta response."),
        ),
        ("The signal scales in proportion to unblocked TGF-beta (blockade is linear).",),
        ("No SMAD7 feedback or latent-TGF-beta activation kinetics.",),
        "TgfBetaSignalling",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        avail = values.get("availability")
        a = 1.0 if avail is None else np.maximum(avail, 0.0)
        return {"signal": a * _saturating(values["tgf_beta"], float(p["K"]), float(p["n"]))}


class FibroblastActivation(EnvironmentRuleMechanism):
    """Activation of resident fibroblasts into ECM-producing myofibroblasts, by TGF-beta
    and inflammation together."""

    contract = _contract(
        "vitalis.fibrosis.fibroblast_activation",
        "Fibroblast-to-myofibroblast activation",
        "Activated = saturating(tgf_signal; K_tgf) x (1 + gamma x inflammation) / (1 + "
        "gamma), scaled to 1 at the fibrotic reference.",
        (
            _port("tgf_signal", _IN, "TGF-beta / SMAD signalling (relative)"),
            _port("inflammation", _IN, "Perifollicular inflammatory signal (relative)"),
            _port("activated", _OUT, "Activated myofibroblasts (relative)"),
        ),
        (
            _param("K_tgf", "Half-saturation of activation in TGF-beta signal."),
            _param("gamma", "How strongly inflammation co-activates fibroblasts."),
        ),
        (
            "TGF-beta is the primary activator; inflammation amplifies it (both needed for "
            "the reference level).",
        ),
        ("One lumped fibroblast pool; no proliferation or senescence.",),
        "FibroblastActivation",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        gamma = float(p["gamma"])
        infl = np.maximum(values["inflammation"], 0.0)
        tgf = _saturating(values["tgf_signal"], float(p["K_tgf"]))
        return {"activated": tgf * (1.0 + gamma * infl) / (1.0 + gamma)}


class EcmRemodelling(EnvironmentRuleMechanism):
    """Net extracellular-matrix accumulation: production by myofibroblasts against
    degradation by matrix metalloproteinases."""

    contract = _contract(
        "vitalis.fibrosis.ecm_remodelling",
        "ECM production against degradation",
        "Fibrotic drive = activated / degradation: ECM production per activated "
        "myofibroblast divided by relative MMP degradation capacity; 1 at the fibrotic "
        "reference, lowered by raising degradation (anti-fibrotic).",
        (
            _port("activated", _IN, "Activated myofibroblasts (relative)"),
            _port(
                "degradation",
                _IN,
                "MMP degradation capacity (1 = reference; higher is anti-fibrotic)",
                required=False,
            ),
            _port("fibrotic_drive", _OUT, "Net ECM accumulation driving irreversible scarring"),
        ),
        (_param("floor", "Smallest degradation capacity used, to bound the ratio."),),
        (
            "Net accumulation is the ratio of production to degradation (a steady-state "
            "balance), not an integrated ECM mass.",
        ),
        ("No distinction between collagen subtypes or crosslinking.",),
        "EcmRemodelling",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        deg = values.get("degradation")
        d = 1.0 if deg is None else np.maximum(deg, float(p["floor"]))
        return {"fibrotic_drive": np.maximum(values["activated"], 0.0) / d}


class NicheInjury(EnvironmentRuleMechanism):
    """Injury to the stem-cell niche (bulge) from inflammation, opposed by niche
    protection."""

    contract = _contract(
        "vitalis.fibrosis.niche_injury",
        "Stem-cell niche injury",
        "Injury = inflammation x (1 + delta) / (1 + delta x protection): 1 at the fibrotic "
        "reference, reduced by niche protection.",
        (
            _port("inflammation", _IN, "Perifollicular inflammatory signal (relative)"),
            _port(
                "protection",
                _IN,
                "Niche protection (1 = reference; higher protects)",
                required=False,
            ),
            _port("injury", _OUT, "Stem-cell niche injury drive (relative)"),
        ),
        (_param("delta", "How strongly protection opposes niche injury."),),
        (
            "Niche injury is reversible while the stem-cell pool survives; it is the "
            "reversible precursor of scarring, not scarring itself (decision D9).",
        ),
        ("The bulge stem-cell pool is not represented as a counted population.",),
        "NicheInjury",
    )

    def apply(self, values: Values, p: Mapping[str, Any]) -> dict[str, np.ndarray]:
        delta = float(p["delta"])
        prot = values.get("protection")
        pr = 1.0 if prot is None else np.maximum(prot, 0.0)
        infl = np.maximum(values["inflammation"], 0.0)
        return {"injury": infl * (1.0 + delta) / (1.0 + delta * pr)}


FIBROSIS_MECHANISMS: tuple[type[EnvironmentRuleMechanism], ...] = (
    TgfBetaSignalling,
    FibroblastActivation,
    EcmRemodelling,
    NicheInjury,
)
