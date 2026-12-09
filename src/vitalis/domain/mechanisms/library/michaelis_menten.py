"""Irreversible Michaelis-Menten enzyme kinetics (quasi-steady-state approximation).

v = kcat * [E]_total * [S] / (Km + [S])
"""

from __future__ import annotations

import numpy as np

from vitalis.domain.entities import EntityType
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

_SUBSTRATES = (EntityType.METABOLITE, EntityType.MOLECULE, EntityType.PROTEIN, EntityType.RNA)


class MichaelisMentenReaction(Mechanism):
    contract = MechanismContract(
        key="vitalis.kinetics.michaelis_menten",
        version="1.0.0",
        name="Irreversible Michaelis-Menten reaction",
        description="Enzyme-catalyzed conversion S -> P under the quasi-steady-state "
        "approximation; the enzyme is a modifier and is not consumed.",
        category=MechanismCategory.METABOLIC,
        execution_type=ExecutionType.REACTION_FLUX,
        supported_representations=(Representation.CONCENTRATION,),
        ports=(
            PortDefinition(
                name="substrate", role=PortRole.CONSUMED, accepted_entity_types=_SUBSTRATES
            ),
            PortDefinition(
                name="product", role=PortRole.PRODUCED, accepted_entity_types=_SUBSTRATES
            ),
            PortDefinition(
                name="enzyme",
                role=PortRole.MODIFIER,
                accepted_entity_types=(EntityType.PROTEIN, EntityType.RNA),
            ),
        ),
        parameters=(
            ParameterDefinition(name="kcat", unit="1/s", description="Turnover number."),
            ParameterDefinition(
                name="Km", description="Michaelis constant (same dimensions as [S])."
            ),
        ),
        assumptions=(
            "Quasi-steady state for the enzyme-substrate complex ([E] << [S] + Km).",
            "Irreversible product formation; no product inhibition.",
            "Well-mixed, constant-volume compartment.",
        ),
        limitations=(
            "Inaccurate when enzyme concentration is comparable to substrate + Km.",
            "Continuous representation only.",
        ),
        implementation="vitalis.domain.mechanisms.library.michaelis_menten:MichaelisMentenReaction",
    )

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        s = setup.ports["substrate"][0]
        p = setup.ports["product"][0]
        e = setup.ports["enzyme"][0]
        for other, label in ((p, "product"), (e, "enzyme")):
            cls.require_dimensions(
                report, setup, f"{label} '{other.entity_name}'", other.unit, s.unit.dimensions
            )
        cls.require_dimensions(
            report, setup, "Km", setup.parameters["Km"].parsed_unit, s.unit.dimensions
        )
        if setup.parameters["Km"].value <= 0:
            report.error(
                "mechanism.parameter_out_of_bounds",
                "parameter 'Km' must be strictly positive (Km = 0 makes the rate 0/0 "
                "when the substrate is exhausted)",
                setup.binding_ref,
            )
        if s.stoichiometry != 1 or p.stoichiometry != 1:
            report.error(
                "mechanism.stoichiometry_unsupported",
                "Michaelis-Menten binding requires unit stoichiometry",
                setup.binding_ref,
            )
        return report

    def initialize(self) -> None:
        self._s = self.setup.ports["substrate"][0].state_index
        self._e = self.setup.ports["enzyme"][0].state_index
        self._kcat = self.params["kcat"]
        self._km = self.params["Km"]

    def flux(self, y: np.ndarray) -> float:
        s = max(y[self._s], 0.0)
        e = max(y[self._e], 0.0)
        return float(self._kcat * e * s / (self._km + s))

    def flux_batch(self, X: np.ndarray) -> np.ndarray:
        s = np.maximum(X[:, self._s], 0.0)
        e = np.maximum(X[:, self._e], 0.0)
        return np.asarray(self._kcat * e * s / (self._km + s), dtype=float)
