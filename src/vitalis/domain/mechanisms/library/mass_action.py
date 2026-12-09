"""Irreversible elementary reaction with mass-action kinetics.

Continuous:  v = k * prod_i [X_i]^{s_i}
Stochastic:  a = c * prod_i C(n_i, s_i)      (Gillespie 1977 combinatorial propensity)

Reversible reactions are modeled as two bindings, which keeps each flux explicit.
"""

from __future__ import annotations

import math

import numpy as np

from vitalis.domain.entities import MOLECULAR_SPECIES_TYPES
from vitalis.domain.mechanisms.base import Mechanism, MechanismSetup
from vitalis.domain.mechanisms.contract import (
    ConstraintDefinition,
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


class MassActionReaction(Mechanism):
    contract = MechanismContract(
        key="vitalis.kinetics.mass_action",
        version="1.0.0",
        name="Irreversible mass-action reaction",
        description="Elementary reaction whose rate is proportional to the product of "
        "reactant concentrations raised to their stoichiometric coefficients.",
        category=MechanismCategory.CHEMICAL,
        execution_type=ExecutionType.REACTION_FLUX,
        supported_representations=(Representation.CONCENTRATION, Representation.COUNT),
        ports=(
            PortDefinition(
                name="reactants",
                role=PortRole.CONSUMED,
                accepted_entity_types=_SPECIES,
                min_bindings=0,
                max_bindings=None,
            ),
            PortDefinition(
                name="products",
                role=PortRole.PRODUCED,
                accepted_entity_types=_SPECIES,
                min_bindings=0,
                max_bindings=None,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="k",
                description="Rate constant. Dimensions: concentration^(1-order)/time for "
                "continuous models; 1/time (stochastic constant c) for count models.",
            ),
        ),
        constraints=(
            ConstraintDefinition(
                name="non_negative_species",
                kind="non_negative_state",
                description="Species amounts remain non-negative.",
            ),
            ConstraintDefinition(
                name="stoichiometric_conservation",
                kind="conservation",
                description="Linear conservation laws of the stoichiometry matrix hold.",
            ),
        ),
        assumptions=(
            "Well-mixed, constant-volume compartment.",
            "Isothermal conditions; k is constant.",
            "Elementary reaction: the rate law follows reaction stoichiometry.",
        ),
        limitations=(
            "Not valid for non-elementary reactions without justification.",
            "Count representation requires the stochastic rate constant c, not k.",
        ),
        implementation="vitalis.domain.mechanisms.library.mass_action:MassActionReaction",
    )

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        reactants = setup.ports.get("reactants", ())
        products = setup.ports.get("products", ())
        if not reactants and not products:
            report.error(
                "mechanism.empty_reaction",
                "reaction has no reactants or products",
                setup.binding_ref,
            )
            return report
        k_unit = setup.parameters["k"].parsed_unit
        time_inv = (0, 0, -1, 0, 0, 0)
        if setup.representation is Representation.COUNT:
            cls.require_dimensions(report, setup, "k (stochastic constant)", k_unit, time_inv)
            return report
        species = [*reactants, *products]
        conc_dims = species[0].unit.dimensions
        for b in species[1:]:
            if b.unit.dimensions != conc_dims:
                report.error(
                    "units.mixed_species_dimensions",
                    f"species '{b.entity_name}' does not share the concentration dimensions "
                    f"of '{species[0].entity_name}'",
                    setup.binding_ref,
                )
                return report
        order = sum(b.stoichiometry for b in reactants)
        expected = tuple(c * (1 - order) + t for c, t in zip(conc_dims, time_inv, strict=True))
        cls.require_dimensions(report, setup, f"k (reaction order {order})", k_unit, expected)
        return report

    def initialize(self) -> None:
        reactants = self.setup.ports.get("reactants", ())
        self._idx = np.array([b.state_index for b in reactants], dtype=int)
        self._stoich = np.array([b.stoichiometry for b in reactants], dtype=float)
        self._k = self.params["k"]

    def flux(self, y: np.ndarray) -> float:
        if self._idx.size == 0:
            return self._k
        conc = np.maximum(y[self._idx], 0.0)  # guard tiny negative integration noise
        return float(self._k * np.prod(conc**self._stoich))

    def propensity(self, y: np.ndarray) -> float:
        a = self._k
        for i, s in zip(self._idx, self._stoich.astype(int), strict=True):
            n = round(y[i])
            if n < s:
                return 0.0
            a *= math.comb(n, s)
        return float(a)
