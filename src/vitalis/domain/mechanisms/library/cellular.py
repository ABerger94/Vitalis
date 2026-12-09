"""Cellular mechanisms for the cell-population representation.

These mechanisms act on individual cells (agents). Every cell carries a volume and
intracellular concentrations; cells share a well-mixed environment.

Conventions, applied by the agent engine for every model (and recorded as model
assumptions in results):

* Intracellular species are concentrations. Growth dilutes them: amounts are
  conserved when a cell's volume changes, so ``dc/dt = r(c) - mu * c`` with
  ``mu = (dV/dt) / V``.
* At division the volume splits between daughters; concentrations are inherited, so
  every amount splits in proportion to volume.
* A dead cell is removed together with its contents (no lysis or recycling).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import ClassVar

import numpy as np

from vitalis.domain.entities import MOLECULAR_SPECIES_TYPES, EntityType
from vitalis.domain.mechanisms.base import BoundPort, Mechanism, MechanismSetup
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
from vitalis.domain.units import Unit
from vitalis.domain.validation import ValidationReport

_SPECIES = tuple(sorted(MOLECULAR_SPECIES_TYPES))
_CELLS = (EntityType.CELL.value, EntityType.CELL_TYPE.value)
_TIME_INV = (0, 0, -1, 0, 0, 0)
_VOLUME = (0, 3, 0, 0, 0, 0)
_DIMENSIONLESS = (0, 0, 0, 0, 0, 0)

#: Where a port's state variable lives.
CELL = "cell"
ENVIRONMENT = "environment"

ParamValues = Mapping[str, "np.ndarray | float"]


@dataclass
class CellContext:
    """The state the agent engine passes to cellular mechanisms (SI units)."""

    X: np.ndarray  # (n_cells, n_cell_variables); column ``volume_index`` is the volume
    env: np.ndarray  # (n_environment_variables,)
    env_volume: float  # m^3
    volume_index: int
    #: Operator-split runs pass a per-cell array (n_cells, n_environment_variables) that
    #: rules fill with each cell's own contribution to the medium's rate of change,
    #: instead of adding the population total to ``denv`` (which must then stay zero).
    exchange: np.ndarray | None = None

    @property
    def volume(self) -> np.ndarray:
        return self.X[:, self.volume_index]


class CellularMechanism(Mechanism):
    """A mechanism executed per cell by the agent engine."""

    #: Port name -> CELL or ENVIRONMENT; checked by the population compiler.
    port_locations: ClassVar[dict[str, str]] = {}
    #: Ports that must bind the cell's volume variable.
    volume_ports: ClassVar[tuple[str, ...]] = ()

    def flux(self, y: np.ndarray) -> float:
        raise NotImplementedError(
            f"{self.contract.key} is a cellular mechanism; it runs in the agent engine"
        )

    def index(self, port: str) -> int | None:
        bound = self.setup.ports.get(port, ())
        return bound[0].state_index if bound else None

    @staticmethod
    def _require_species_dims(
        report: ValidationReport,
        setup: MechanismSetup,
        what: str,
        port: BoundPort,
        unit: Unit,
        offset: tuple[int, ...] = _DIMENSIONLESS,
    ) -> None:
        expected = tuple(a + b for a, b in zip(port.unit.dimensions, offset, strict=True))
        Mechanism.require_dimensions(report, setup, what, unit, expected)


class ContinuousCellRule(CellularMechanism):
    def rates(self, ctx: CellContext, p: ParamValues, dX: np.ndarray, denv: np.ndarray) -> None:
        """Add this rule's contributions to ``dX`` (per cell) and ``denv`` (per second)."""
        raise NotImplementedError


class CellEventMechanism(CellularMechanism):
    #: "division" or "death"
    event_kind: ClassVar[str] = ""


# ----------------------------------------------------------------------------------------
class MembraneUptake(ContinuousCellRule):
    contract = MechanismContract(
        key="vitalis.cellular.uptake",
        version="1.0.0",
        name="Saturable membrane uptake",
        description="Each cell imports an environmental species with Michaelis-Menten "
        "kinetics; the rate is per unit cell volume, so larger cells import more.",
        category=MechanismCategory.TRANSPORT,
        execution_type=ExecutionType.AGENT_RULE,
        supported_representations=(Representation.CELL_POPULATION,),
        ports=(
            PortDefinition(
                name="external",
                role=PortRole.CONSUMED,
                description="Species in the environment",
                accepted_entity_types=_SPECIES,
            ),
            PortDefinition(
                name="internal",
                role=PortRole.PRODUCED,
                description="The same species inside the cell",
                accepted_entity_types=_SPECIES,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="vmax",
                bridgeable=True,
                description="Maximal import rate per cell volume "
                "(internal concentration per time).",
            ),
            ParameterDefinition(name="km", description="External half-saturation concentration."),
        ),
        constraints=(
            ConstraintDefinition(
                name="amount_balance",
                kind="conservation",
                description="Environment amount lost equals the amount gained by all cells.",
            ),
        ),
        assumptions=(
            "Uptake follows Michaelis-Menten kinetics in the external concentration.",
            "Transporter capacity scales with cell volume.",
            "The environment is well mixed: all cells see the same external concentration.",
        ),
        limitations=("No back-flux: internal concentration does not inhibit uptake.",),
        implementation="vitalis.domain.mechanisms.library.cellular:MembraneUptake",
    )
    port_locations: ClassVar[dict[str, str]] = {"external": ENVIRONMENT, "internal": CELL}

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        ext, internal = setup.ports["external"][0], setup.ports["internal"][0]
        if ext.unit.dimensions != internal.unit.dimensions:
            report.error(
                "units.mixed_species_dimensions",
                "external and internal species must use the same concentration "
                "dimensions (amount balance)",
                setup.binding_ref,
            )
            return report
        km = setup.parameters["km"]
        cls._require_species_dims(report, setup, "km", ext, km.parsed_unit)
        if km.value <= 0:
            report.error(
                "mechanism.parameter_out_of_bounds",
                "parameter 'km' must be strictly positive for saturable membrane uptake",
                setup.binding_ref,
            )
        cls._require_species_dims(
            report, setup, "vmax", internal, setup.parameters["vmax"].parsed_unit, _TIME_INV
        )
        return report

    def initialize(self) -> None:
        self.ext = self.index("external")
        self.int = self.index("internal")

    def rates(self, ctx: CellContext, p: ParamValues, dX: np.ndarray, denv: np.ndarray) -> None:
        s = max(float(ctx.env[self.ext]), 0.0)
        v = np.asarray(p["vmax"]) * (s / (p["km"] + s))  # per cell volume
        v = np.broadcast_to(v, ctx.volume.shape)
        dX[:, self.int] += v
        if ctx.exchange is None:
            denv[self.ext] -= float(np.sum(v * ctx.volume)) / ctx.env_volume
        else:
            ctx.exchange[:, self.ext] -= v * ctx.volume / ctx.env_volume


class PassiveTransport(ContinuousCellRule):
    contract = MechanismContract(
        key="vitalis.cellular.passive_transport",
        version="1.0.0",
        name="Passive membrane transport",
        description="A species crosses the membrane down its concentration gradient: "
        "J = rate * (external - internal) per unit cell volume. Use it for small "
        "uncharged molecules (signals, drugs, toxins) that diffuse through the membrane.",
        category=MechanismCategory.TRANSPORT,
        execution_type=ExecutionType.AGENT_RULE,
        supported_representations=(Representation.CELL_POPULATION,),
        ports=(
            PortDefinition(
                name="external",
                role=PortRole.CONSUMED,
                description="Species in the environment",
                accepted_entity_types=_SPECIES,
            ),
            PortDefinition(
                name="internal",
                role=PortRole.PRODUCED,
                description="The same species inside the cell",
                accepted_entity_types=_SPECIES,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="rate",
                unit="1/s",
                bridgeable=True,
                description="Permeability x membrane area / cell volume; 1/rate is the "
                "time constant of equilibration for a single cell in a large medium.",
            ),
        ),
        constraints=(
            ConstraintDefinition(
                name="amount_balance",
                kind="conservation",
                description="Environment amount lost equals the amount gained by all cells.",
            ),
        ),
        assumptions=(
            "Fick's law across the membrane; no carrier, no saturation.",
            "Surface-to-volume ratio is the same for all cells (rate does not depend on size).",
            "The environment is well mixed: all cells see the same external concentration.",
        ),
        limitations=("No electrical potential: suitable for uncharged species.",),
        implementation="vitalis.domain.mechanisms.library.cellular:PassiveTransport",
    )
    port_locations: ClassVar[dict[str, str]] = {"external": ENVIRONMENT, "internal": CELL}

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        ext, internal = setup.ports["external"][0], setup.ports["internal"][0]
        if ext.unit.dimensions != internal.unit.dimensions:
            report.error(
                "units.mixed_species_dimensions",
                "external and internal species must use the same concentration "
                "dimensions (amount balance)",
                setup.binding_ref,
            )
        return report

    def initialize(self) -> None:
        self.ext = self.index("external")
        self.int = self.index("internal")

    def rates(self, ctx: CellContext, p: ParamValues, dX: np.ndarray, denv: np.ndarray) -> None:
        outside = float(ctx.env[self.ext])
        j = np.asarray(p["rate"]) * (outside - ctx.X[:, self.int])  # per cell volume
        j = np.broadcast_to(j, ctx.volume.shape)
        dX[:, self.int] += j
        if ctx.exchange is None:
            denv[self.ext] -= float(np.sum(j * ctx.volume)) / ctx.env_volume
        else:
            ctx.exchange[:, self.ext] -= j * ctx.volume / ctx.env_volume


class CellGrowth(ContinuousCellRule):
    contract = MechanismContract(
        key="vitalis.cellular.growth",
        version="1.0.0",
        name="Substrate-limited exponential growth",
        description="Cell volume grows exponentially at rate mu = mu_max * S/(ks + S), "
        "where S is an optional intracellular substrate consumed to build new volume.",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.AGENT_RULE,
        supported_representations=(Representation.CELL_POPULATION,),
        ports=(
            PortDefinition(
                name="cell",
                role=PortRole.PRODUCED,
                description="The cell's volume variable",
                accepted_entity_types=_CELLS,
            ),
            PortDefinition(
                name="substrate",
                role=PortRole.CONSUMED,
                min_bindings=0,
                description="Intracellular building-block species (optional)",
                accepted_entity_types=_SPECIES,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="mu_max",
                unit="1/s",
                bridgeable=True,
                description="Maximal specific growth rate.",
            ),
            ParameterDefinition(
                name="ks", required=False, description="Substrate half-saturation concentration."
            ),
            ParameterDefinition(
                name="cost",
                required=False,
                description="Substrate consumed per volume of new cell (a concentration).",
            ),
        ),
        constraints=(
            ConstraintDefinition(
                name="substrate_balance",
                kind="conservation",
                description="Substrate amount consumed equals cost times the volume produced.",
            ),
        ),
        assumptions=(
            "Volume grows exponentially at a state-dependent specific rate.",
            "Building new volume consumes substrate at a fixed cost per volume.",
            "Growth dilutes intracellular species; their amounts are conserved.",
        ),
        limitations=("No maintenance requirement or shrinkage: mu is never negative.",),
        implementation="vitalis.domain.mechanisms.library.cellular:CellGrowth",
    )
    port_locations: ClassVar[dict[str, str]] = {"cell": CELL, "substrate": CELL}
    volume_ports: ClassVar[tuple[str, ...]] = ("cell",)

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        cell = setup.ports["cell"][0]
        if cell.unit.dimensions != _VOLUME:
            report.error(
                "units.inconsistent_rate_law",
                f"port 'cell' must bind a volume variable, got '{cell.unit.symbol}'",
                setup.binding_ref,
            )
        substrate = setup.ports.get("substrate", ())
        if substrate:
            for name in ("ks", "cost"):
                q = setup.parameters.get(name)
                if q is None:
                    report.error(
                        "mechanism.parameter_missing",
                        f"parameter '{name}' is required with a substrate",
                        setup.binding_ref,
                    )
                else:
                    cls._require_species_dims(report, setup, name, substrate[0], q.parsed_unit)
                    if name == "ks" and q.value <= 0:
                        report.error(
                            "mechanism.parameter_out_of_bounds",
                            "parameter 'ks' must be strictly positive when a substrate is bound",
                            setup.binding_ref,
                        )
        else:
            for name in ("ks", "cost"):
                if name in setup.parameters:
                    report.warning(
                        "mechanism.parameter_unused",
                        f"parameter '{name}' has no effect without a substrate",
                        setup.binding_ref,
                    )
        return report

    def initialize(self) -> None:
        self.vol = self.index("cell")
        self.sub = self.index("substrate")

    def growth_rate(self, ctx: CellContext, p: ParamValues) -> np.ndarray:
        mu = np.broadcast_to(np.asarray(p["mu_max"], dtype=float), ctx.volume.shape)
        if self.sub is not None:
            s = np.maximum(ctx.X[:, self.sub], 0.0)
            mu = mu * (s / (p["ks"] + s))
        return np.asarray(np.maximum(mu, 0.0), dtype=float)

    def rates(self, ctx: CellContext, p: ParamValues, dX: np.ndarray, denv: np.ndarray) -> None:
        mu = self.growth_rate(ctx, p)
        dX[:, self.vol] += mu * ctx.volume
        if self.sub is not None:
            # d(c V)/dt = -cost dV/dt  =>  reaction part of dc/dt = -cost * mu
            dX[:, self.sub] -= p["cost"] * mu


class CellDivision(CellEventMechanism):
    contract = MechanismContract(
        key="vitalis.cellular.division",
        version="1.0.0",
        name="Size-threshold division",
        description="A cell divides into two when its volume reaches a threshold. The "
        "volume splits between daughters with a symmetric Beta-distributed fraction whose "
        "coefficient of variation is 'partition_cv' (0 = exactly equal halves).",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.DISCRETE_EVENT,
        supported_representations=(Representation.CELL_POPULATION,),
        ports=(
            PortDefinition(
                name="cell",
                role=PortRole.MODIFIER,
                description="The cell's volume variable",
                accepted_entity_types=_CELLS,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="volume_threshold",
                bridgeable=True,
                description="Volume at which the cell divides.",
            ),
            ParameterDefinition(
                name="partition_cv",
                unit="1",
                required=False,
                lower_bound=0.0,
                upper_bound=0.9,
                description="Coefficient of variation of the daughters' volume fraction.",
            ),
        ),
        constraints=(
            ConstraintDefinition(
                name="volume_conservation",
                kind="conservation",
                description="Daughter volumes sum to the mother's volume.",
            ),
        ),
        assumptions=(
            "Division is triggered by size alone (a 'sizer' rule).",
            "Daughters inherit the mother's intracellular concentrations.",
            "Division is instantaneous.",
        ),
        limitations=("No cell-cycle phases or division delay.",),
        implementation="vitalis.domain.mechanisms.library.cellular:CellDivision",
    )
    port_locations: ClassVar[dict[str, str]] = {"cell": CELL}
    volume_ports: ClassVar[tuple[str, ...]] = ("cell",)
    event_kind: ClassVar[str] = "division"

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        threshold = setup.parameters["volume_threshold"]
        Mechanism.require_dimensions(
            report,
            setup,
            "volume_threshold",
            threshold.parsed_unit,
            _VOLUME,
        )
        if threshold.value <= 0:
            report.error(
                "mechanism.parameter_out_of_bounds",
                "parameter 'volume_threshold' must be strictly positive",
                setup.binding_ref,
            )
        return report

    def initialize(self) -> None:
        self.partition_cv = float(self.params.get("partition_cv", 0.0))

    def trigger(self, ctx: CellContext, p: ParamValues) -> np.ndarray:
        """Crosses zero from below when a cell reaches its division volume."""
        return np.asarray(ctx.volume - p["volume_threshold"], dtype=float)

    def daughter_fraction(self, rng: np.random.Generator) -> float:
        """Volume fraction of the first daughter; exactly 0.5 when partition_cv == 0."""
        cv = self.partition_cv
        if cv == 0.0:
            return 0.5
        a = (1.0 / cv**2 - 1.0) / 2.0  # Beta(a, a): mean 1/2, CV = 1/sqrt(2a + 1)
        return float(rng.beta(a, a))


class CellDeath(CellEventMechanism):
    contract = MechanismContract(
        key="vitalis.cellular.death",
        version="1.0.0",
        name="Hazard-based cell death",
        description="Each cell dies as a Poisson process with a (possibly state-dependent) "
        "hazard rate. Death times are sampled exactly by integrating the hazard to an "
        "exponentially distributed threshold drawn at the cell's birth.",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.DISCRETE_EVENT,
        supported_representations=(Representation.CELL_POPULATION,),
        ports=(
            PortDefinition(
                name="cell",
                role=PortRole.MODIFIER,
                description="The cell's volume variable",
                accepted_entity_types=_CELLS,
            ),
        ),
        parameters=(
            ParameterDefinition(
                name="hazard", unit="1/s", bridgeable=True, description="Death rate per cell."
            ),
        ),
        assumptions=(
            "Death is memoryless given the current state (time-inhomogeneous Poisson).",
            "Dead cells are removed with their contents.",
        ),
        limitations=("No apoptosis delay or debris.",),
        implementation="vitalis.domain.mechanisms.library.cellular:CellDeath",
    )
    port_locations: ClassVar[dict[str, str]] = {"cell": CELL}
    volume_ports: ClassVar[tuple[str, ...]] = ("cell",)
    event_kind: ClassVar[str] = "death"

    def hazard(self, ctx: CellContext, p: ParamValues) -> np.ndarray:
        h = np.broadcast_to(np.asarray(p["hazard"], dtype=float), ctx.volume.shape)
        return np.asarray(np.maximum(h, 0.0), dtype=float)


CELLULAR_MECHANISMS: tuple[type[CellularMechanism], ...] = (
    MembraneUptake,
    PassiveTransport,
    CellGrowth,
    CellDivision,
    CellDeath,
)
