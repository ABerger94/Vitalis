"""Hill-regulated synthesis: simplified gene regulation.

Activation:  v = basal + vmax * x^n / (K^n + x^n)
Repression:  v = basal + vmax * K^n / (K^n + x^n)

``x`` is the regulator (a transcription factor, a signal molecule, or the product itself
for autoregulation); the product is made at rate ``v``. Transcription and translation are
lumped into one step, and promoter binding is assumed fast relative to synthesis
(quasi-steady state), which gives the Hill function. In the count representation ``v`` is
the propensity of one synthesis event (``stoichiometry`` molecules per event, i.e. a burst).
"""

from __future__ import annotations

from typing import ClassVar

import numpy as np

from vitalis.domain.entities import MOLECULAR_SPECIES_TYPES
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

_SPECIES = tuple(sorted(MOLECULAR_SPECIES_TYPES))
_TIME_INV = (0, 0, -1, 0, 0, 0)

_ASSUMPTIONS = (
    "Promoter (un)binding is fast relative to synthesis: occupancy follows a Hill function.",
    "Transcription and translation are lumped into a single synthesis step.",
    "Synthesis does not consume the regulator.",
    "Well-mixed, constant-volume compartment.",
)
_LIMITATIONS = (
    "No transcriptional delay, mRNA intermediate or promoter state memory.",
    "A Hill coefficient is a phenomenological measure of cooperativity, not a binding count.",
)


def _contract(key: str, name: str, description: str, cls_name: str) -> MechanismContract:
    return MechanismContract(
        key=key,
        version="1.0.0",
        name=name,
        description=description,
        category=MechanismCategory.REGULATORY,
        execution_type=ExecutionType.REACTION_FLUX,
        # Inside cell populations, reactions run in the concentration representation.
        supported_representations=(Representation.CONCENTRATION, Representation.COUNT),
        ports=(
            PortDefinition(
                name="product",
                role=PortRole.PRODUCED,
                accepted_entity_types=_SPECIES,
                description="The synthesized species (stoichiometry = burst size).",
            ),
            PortDefinition(
                name="regulator",
                role=PortRole.MODIFIER,
                accepted_entity_types=_SPECIES,
                description="The species whose level controls synthesis.",
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="basal",
                description="Unregulated (leaky) synthesis rate: product units per time.",
            ),
            ParameterDefinition(
                name="vmax",
                description="Regulated synthesis amplitude: product units per time.",
            ),
            ParameterDefinition(
                name="K", description="Regulator level of half-maximal effect (regulator units)."
            ),
            ParameterDefinition(
                name="n",
                unit="1",
                lower_bound=0.0,
                description="Hill coefficient (dimensionless, > 0).",
            ),
        ),
        assumptions=_ASSUMPTIONS,
        limitations=_LIMITATIONS,
        implementation=f"vitalis.domain.mechanisms.library.regulation:{cls_name}",
    )


class _HillSynthesis(Mechanism):
    repression: ClassVar[bool] = False

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        product = setup.ports["product"][0]
        regulator = setup.ports["regulator"][0]
        rate_dims = tuple(p + t for p, t in zip(product.unit.dimensions, _TIME_INV, strict=True))
        for name in ("basal", "vmax"):
            cls.require_dimensions(
                report, setup, name, setup.parameters[name].parsed_unit, rate_dims
            )
        cls.require_dimensions(
            report, setup, "K", setup.parameters["K"].parsed_unit, regulator.unit.dimensions
        )
        if setup.parameters["n"].value <= 0:
            report.error(
                "mechanism.parameter_out_of_bounds",
                "Hill coefficient n must be positive",
                setup.binding_ref,
            )
        if setup.parameters["K"].value <= 0:
            report.error(
                "mechanism.parameter_out_of_bounds", "K must be positive", setup.binding_ref
            )
        return report

    def initialize(self) -> None:
        self._x = self.setup.ports["regulator"][0].state_index
        self._basal = self.params["basal"]
        self._vmax = self.params["vmax"]
        self._kn = self.params["K"] ** self.params["n"]
        self._n = self.params["n"]

    def _rate(self, x: np.ndarray) -> np.ndarray:
        xn = np.maximum(x, 0.0) ** self._n
        frac = self._kn / (self._kn + xn) if self.repression else xn / (self._kn + xn)
        return np.asarray(self._basal + self._vmax * frac, dtype=float)

    def flux(self, y: np.ndarray) -> float:
        return float(self._rate(np.array([y[self._x]]))[0])

    def flux_batch(self, X: np.ndarray) -> np.ndarray:
        return self._rate(X[:, self._x])

    def propensity(self, y: np.ndarray) -> float:
        return self.flux(np.rint(y))


class HillActivation(_HillSynthesis):
    repression = False
    contract = _contract(
        "vitalis.regulation.hill_activation",
        "Hill-activated synthesis",
        "Synthesis of a product, switched on by a regulator (simplified gene activation).",
        "HillActivation",
    )


class HillRepression(_HillSynthesis):
    repression = True
    contract = _contract(
        "vitalis.regulation.hill_repression",
        "Hill-repressed synthesis",
        "Synthesis of a product, switched off by a regulator (simplified gene repression).",
        "HillRepression",
    )
