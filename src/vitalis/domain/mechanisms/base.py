"""Mechanism execution interface.

Mechanisms never modify entities directly. They read state through compiled port
indices and *propose* changes (fluxes, deltas); the solver applies them. This keeps
every state change validatable, recordable and reproducible.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, ClassVar
from uuid import UUID

import numpy as np

from vitalis.domain.mechanisms.contract import MechanismContract, PortRole
from vitalis.domain.representation import Representation
from vitalis.domain.units import Quantity, Unit, UnitError, describe_dimensions
from vitalis.domain.validation import ValidationReport


@dataclass(frozen=True, slots=True)
class BoundPort:
    state_index: int
    stoichiometry: int
    unit: Unit  # unit of the bound state variable (values are SI at runtime)
    entity_type: str
    entity_name: str


@dataclass(frozen=True)
class MechanismSetup:
    """Everything a mechanism may know about its binding at validation/compile time."""

    binding_id: UUID
    binding_ref: str
    contract: MechanismContract
    representation: Representation
    ports: Mapping[str, tuple[BoundPort, ...]]
    parameters: Mapping[str, Quantity]


@dataclass
class MechanismResult:
    """State changes proposed by one execution of a mechanism."""

    deltas: dict[int, float] = field(default_factory=dict)  # state index -> SI delta
    flux: float = 0.0
    events: list[dict[str, Any]] = field(default_factory=list)


class Mechanism(ABC):
    """Base class for executable mechanisms (Sprint 1: reaction-flux mechanisms)."""

    contract: ClassVar[MechanismContract]

    def __init__(self, setup: MechanismSetup) -> None:
        self.setup = setup
        self.params: dict[str, float] = {k: q.to_si() for k, q in setup.parameters.items()}
        self.initialize()

    # -- validation --------------------------------------------------------------------
    @classmethod
    def validate(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        contract, ref = cls.contract, setup.binding_ref
        if setup.representation not in contract.supported_representations:
            report.error(
                "mechanism.representation_unsupported",
                f"{contract.key}@{contract.version} does not support representation "
                f"'{setup.representation.value}'",
                ref,
            )
            return report
        for pdef in contract.parameters:
            q = setup.parameters.get(pdef.name)
            if q is None:
                if pdef.required:
                    report.error(
                        "mechanism.parameter_missing", f"parameter '{pdef.name}' missing", ref
                    )
                continue
            if pdef.non_negative and q.value < 0:
                report.error(
                    "mechanism.parameter_negative",
                    f"parameter '{pdef.name}' must be non-negative (got {q})",
                    ref,
                )
            if pdef.unit is not None:
                try:
                    v = q.to(pdef.unit).value
                except UnitError as exc:
                    report.error("units.incompatible", f"parameter '{pdef.name}': {exc}", ref)
                    continue
                if (pdef.lower_bound is not None and v < pdef.lower_bound) or (
                    pdef.upper_bound is not None and v > pdef.upper_bound
                ):
                    report.error(
                        "mechanism.parameter_out_of_bounds",
                        f"parameter '{pdef.name}'={q} outside "
                        f"[{pdef.lower_bound}, {pdef.upper_bound}] {pdef.unit}",
                        ref,
                    )
        for name in setup.parameters:
            if contract.parameter(name) is None:
                report.error("mechanism.parameter_unknown", f"unknown parameter '{name}'", ref)
        if report.is_valid:
            report.extend(cls.validate_specific(setup))
        return report

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        """Mechanism-specific checks (rate-law dimensional analysis, etc.)."""
        return ValidationReport()

    @staticmethod
    def require_dimensions(
        report: ValidationReport,
        setup: MechanismSetup,
        what: str,
        actual: Unit,
        expected_dims: tuple[int, ...],
    ) -> None:
        if actual.dimensions != expected_dims:
            report.error(
                "units.inconsistent_rate_law",
                f"{what} has dimensions {describe_dimensions(actual.dimensions)} but the rate "
                f"law requires {describe_dimensions(expected_dims)}",  # type: ignore[arg-type]
                setup.binding_ref,
            )

    # -- execution ---------------------------------------------------------------------
    def initialize(self) -> None:  # noqa: B027 - optional hook
        """Precompute anything derived from the setup."""

    @abstractmethod
    def flux(self, y: np.ndarray) -> float:
        """Deterministic reaction rate in SI concentration / s."""

    def flux_batch(self, X: np.ndarray) -> np.ndarray:
        """Fluxes for many states at once (rows of ``X``), e.g. one per cell.

        Mechanisms override this with a vectorized version that performs the same IEEE
        operations as :meth:`flux`, so both give identical values."""
        return np.array([self.flux(row) for row in X], dtype=float)

    def propensity(self, y: np.ndarray) -> float:
        """Stochastic event rate in 1/s for count representations."""
        raise NotImplementedError(f"{self.contract.key} has no stochastic propensity")

    def stoichiometry_column(self, n_variables: int) -> np.ndarray:
        column = np.zeros(n_variables)
        for name, bound in self.setup.ports.items():
            port = self.contract.port(name)
            assert port is not None
            sign = {PortRole.CONSUMED: -1, PortRole.PRODUCED: 1, PortRole.MODIFIER: 0}[port.role]
            for b in bound:
                column[b.state_index] += sign * b.stoichiometry
        return column

    def execute(self, y: np.ndarray, dt: float) -> MechanismResult:
        """Generic explicit-step execution (used by step-based schedulers)."""
        rate = self.flux(y)
        column = self.stoichiometry_column(len(y))
        return MechanismResult(
            deltas={int(i): float(column[i] * rate * dt) for i in np.flatnonzero(column)},
            flux=rate,
        )

    def export_state(self) -> dict[str, Any]:
        return {}

    def import_state(self, state: dict[str, Any]) -> None:  # noqa: B027
        """Restore internal state (stateless mechanisms ignore this)."""
