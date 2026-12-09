"""State-transition mechanisms for unit populations (e.g. hair follicle phases).

Each binding moves a unit from one named state to another (see
:class:`vitalis.domain.model.StateTransition`). The time a unit spends in a state is
described by a hazard that depends on the unit's *phase age* (time since it entered
the state). The engine samples transition times exactly: it draws ``E ~ Exp(1)`` on
entry and fires the transition when the cumulative hazard ``H(age)`` reaches ``E``.
Competing transitions out of the same state race; the first to fire wins.

Every mechanism here provides the cumulative hazard ``H``, the hazard ``h = dH/da``
and the inverse of ``H``, all vectorized over units and in SI (seconds).
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import ClassVar

import numpy as np
from scipy.special import log_ndtr, ndtri_exp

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

#: Entity types that can be units of a unit population.
UNIT_ENTITY_TYPES: tuple[str, ...] = (
    EntityType.STRUCTURE.value,
    EntityType.CELL.value,
    EntityType.CELL_TYPE.value,
    EntityType.ORGANISM.value,
)

_UNIT_PORT = PortDefinition(
    name="unit",
    role=PortRole.MODIFIER,
    description="The categorical state variable of the unit (e.g. follicle.phase)",
    accepted_entity_types=UNIT_ENTITY_TYPES,
)

ParamValues = Mapping[str, float]


class StateTransitionMechanism(Mechanism):
    """A transition whose timing is set by an age-dependent hazard."""

    #: Name of the parameter that scales the hazard (None: not scalable).
    multiplier: ClassVar[str | None] = None

    def flux(self, y: np.ndarray) -> float:
        raise NotImplementedError("state transitions are events, not fluxes")

    def scale(self, p: ParamValues) -> float:
        return float(p.get(self.multiplier, 1.0)) if self.multiplier else 1.0

    def cumulative_hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        """``H(age)`` (dimensionless) including the multiplier."""
        raise NotImplementedError

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        """``h(age)`` in 1/s including the multiplier."""
        raise NotImplementedError

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        """The age (s) at which the cumulative hazard reaches ``H`` (inf: never)."""
        raise NotImplementedError

    def mean_duration(self, p: ParamValues) -> float:
        """Mean sojourn time (s) if this were the only way out of its state."""
        raise NotImplementedError

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        """``n`` draws of the length-biased duration (density ``d f(d) / mean``): the
        duration of the sojourn in progress at a random time in a stationary renewal
        process. Its uniform fraction gives the stationary phase age."""
        raise NotImplementedError


class LogNormalTransition(StateTransitionMechanism):
    contract = MechanismContract(
        key="vitalis.state.lognormal_transition",
        version="1.0.0",
        name="Log-normal state duration",
        description="The unit leaves its state after a log-normally distributed time, "
        "given by its mean and standard deviation (moment-matched: s^2 = ln(1 + SD^2/M^2), "
        "m = ln M - s^2/2). Implemented as the age-dependent hazard of that distribution, "
        "so a hazard multiplier can speed up or slow down the exit while it applies.",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.STATE_TRANSITION,
        supported_representations=(Representation.UNIT_POPULATION,),
        ports=(_UNIT_PORT,),
        parameters=(
            ParameterDefinition(
                name="mean", unit="s", description="Mean duration of the state (> 0)."
            ),
            ParameterDefinition(
                name="sd", unit="s", description="Standard deviation of the duration (> 0)."
            ),
            ParameterDefinition(
                name="hazard_multiplier",
                unit="1",
                required=False,
                description="Multiplies the hazard (default 1). Values above 1 shorten the "
                "remaining time in the state; 0 holds units in it.",
            ),
        ),
        assumptions=(
            "Without a multiplier, durations are log-normal with the given mean and SD.",
            "A hazard multiplier scales the instantaneous exit rate; it does not reset age.",
        ),
        limitations=("Log-normal is a descriptive choice; it is not derived from a mechanism.",),
        implementation="vitalis.domain.mechanisms.library.state_transition:LogNormalTransition",
    )
    multiplier = "hazard_multiplier"

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        for name in ("mean", "sd"):
            if setup.parameters[name].value <= 0:
                report.error(
                    "mechanism.parameter_non_positive",
                    f"parameter '{name}' must be positive",
                    setup.binding_ref,
                )
        return report

    @staticmethod
    def shape(p: ParamValues) -> tuple[float, float]:
        """``(m, s)`` of ln(duration) for the mean and SD in ``p`` (SI)."""
        mean, sd = float(p["mean"]), float(p["sd"])
        s2 = math.log1p((sd / mean) ** 2)
        return math.log(mean) - s2 / 2, math.sqrt(s2)

    def cumulative_hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        m, s = self.shape(p)
        a = np.asarray(age, dtype=float)
        with np.errstate(divide="ignore"):
            z = (np.log(np.where(a > 0, a, 1.0)) - m) / s
        H = np.where(a > 0, -log_ndtr(-z), 0.0)
        return np.asarray(self.scale(p) * H, dtype=float)

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        m, s = self.shape(p)
        a = np.asarray(age, dtype=float)
        safe = np.where(a > 0, a, 1.0)
        z = (np.log(safe) - m) / s
        log_h = -0.5 * z * z - 0.5 * math.log(2 * math.pi) - log_ndtr(-z) - np.log(s * safe)
        return np.asarray(np.where(a > 0, self.scale(p) * np.exp(log_h), 0.0), dtype=float)

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        k = self.scale(p)
        Hv = np.asarray(H, dtype=float)
        if k <= 0:
            return np.where(Hv <= 0, 0.0, np.inf)
        m, s = self.shape(p)
        base = Hv / k
        with np.errstate(over="ignore"):
            z = -ndtri_exp(-base)
            a = np.exp(m + s * z)
        return np.asarray(np.where(base <= 0, 0.0, a), dtype=float)

    def mean_duration(self, p: ParamValues) -> float:
        k = self.scale(p)
        if k == 1.0:
            return float(p["mean"])
        return math.inf if k <= 0 else float("nan")

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        # The length-biased log-normal(m, s) is log-normal(m + s^2, s).
        m, s = self.shape(p)
        return np.asarray(np.exp(m + s * s + s * rng.standard_normal(n)), dtype=float)


class ConstantHazardTransition(StateTransitionMechanism):
    contract = MechanismContract(
        key="vitalis.state.constant_hazard_transition",
        version="1.0.0",
        name="Constant-hazard state exit",
        description="The unit leaves its state at a constant rate (exponentially "
        "distributed duration with mean 1/rate), independent of how long it has been "
        "in the state.",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.STATE_TRANSITION,
        supported_representations=(Representation.UNIT_POPULATION,),
        ports=(_UNIT_PORT,),
        parameters=(
            ParameterDefinition(name="rate", unit="1/s", description="Exit rate per unit."),
        ),
        assumptions=("Exit is memoryless: the hazard does not depend on phase age.",),
        limitations=("Cannot represent durations with a mode above zero.",),
        implementation="vitalis.domain.mechanisms.library.state_transition:"
        "ConstantHazardTransition",
    )

    def cumulative_hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.asarray(float(p["rate"]) * np.asarray(age, dtype=float), dtype=float)

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.full(np.shape(age), float(p["rate"]))

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        r = float(p["rate"])
        Hv = np.asarray(H, dtype=float)
        if r <= 0:
            return np.where(Hv <= 0, 0.0, np.inf)
        return Hv / r

    def mean_duration(self, p: ParamValues) -> float:
        r = float(p["rate"])
        return math.inf if r <= 0 else 1.0 / r

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        # The length-biased exponential is Gamma(2, 1/rate).
        return np.asarray(rng.gamma(2.0, 1.0 / float(p["rate"]), n), dtype=float)


STATE_TRANSITION_MECHANISMS: tuple[type[StateTransitionMechanism], ...] = (
    LogNormalTransition,
    ConstantHazardTransition,
)
