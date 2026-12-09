"""State-transition mechanisms for unit populations (e.g. hair follicle phases).

Each binding moves a unit from one named state to another (see
:class:`vitalis.domain.model.StateTransition`). The time a unit spends in a state is
described by a hazard that depends on the unit's *phase age* (time since it entered
the state). The engine samples transition times exactly: it draws ``E ~ Exp(1)`` on
entry and fires the transition when the cumulative hazard ``H(age)`` reaches ``E``.
Competing transitions out of the same state race; the first to fire wins.

Every mechanism here provides the cumulative hazard ``H``, the hazard ``h = dH/da``
and the inverse of ``H``, all vectorized over units and in SI (seconds). Parameter
values are plain floats, or arrays with one value per unit when a scale bridge supplies
them from each unit's own state (version 1.1.0 contracts); the float path is the one
version 1.0.0 always used, so existing results are unchanged.

Two kinds of transition are not hazard-driven:

* **fixed duration**: the unit leaves exactly ``duration`` after entering the state;
  it must be the only way out of its state.
* **threshold** (below / above): the unit leaves as soon as it is in the source state
  and a numeric variable of the unit (port ``watch``) is below / above ``threshold``.
  A unit's variables change only when it takes a transition (see
  :class:`vitalis.domain.model.StateUpdate`), so the condition is checked on entry and
  whenever the threshold itself is changed by an intervention.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any, ClassVar, Literal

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

_WATCH_PORT = PortDefinition(
    name="watch",
    role=PortRole.MODIFIER,
    description="A numeric state variable of the unit or of one of its compartments",
)

#: Parameter values in SI: floats, or arrays with one value per unit (bridged values).
ParamValues = Mapping[str, Any]


def _scalar(*values: Any) -> bool:
    return all(isinstance(v, (int, float)) for v in values)


def _val(v: Any) -> Any:
    return float(v) if _scalar(v) else np.asarray(v, dtype=float)


class StateTransitionMechanism(Mechanism):
    """A transition whose timing is set by an age-dependent hazard."""

    #: Name of the parameter that scales the hazard (None: not scalable).
    multiplier: ClassVar[str | None] = None
    #: ``hazard``: timed by ``age_at``; ``threshold``: fires when :meth:`met` holds.
    timing: ClassVar[Literal["hazard", "threshold"]] = "hazard"
    #: True when the transition must be the only exit of its source state.
    exclusive: ClassVar[bool] = False

    def flux(self, y: np.ndarray) -> float:
        raise NotImplementedError("state transitions are events, not fluxes")

    def scale(self, p: ParamValues) -> Any:
        if not self.multiplier:
            return 1.0
        return _val(p.get(self.multiplier, 1.0))

    def met(self, x: np.ndarray, p: ParamValues) -> np.ndarray:
        """Threshold transitions: whether the watched values ``x`` (SI) trigger it."""
        raise NotImplementedError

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
    def shape(p: ParamValues) -> tuple[Any, Any]:
        """``(m, s)`` of ln(duration) for the mean and SD in ``p`` (SI)."""
        if _scalar(p["mean"], p["sd"]):
            mean, sd = float(p["mean"]), float(p["sd"])
            s2 = math.log1p((sd / mean) ** 2)
            return math.log(mean) - s2 / 2, math.sqrt(s2)
        mean_a, sd_a = np.asarray(p["mean"], dtype=float), np.asarray(p["sd"], dtype=float)
        s2_a = np.log1p((sd_a / mean_a) ** 2)
        return np.log(mean_a) - s2_a / 2, np.sqrt(s2_a)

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
        m, s = self.shape(p)
        if _scalar(k):
            if k <= 0:
                return np.where(Hv <= 0, 0.0, np.inf)
            base = Hv / k
            with np.errstate(over="ignore"):
                z = -ndtri_exp(-base)
                a = np.exp(m + s * z)
            return np.asarray(np.where(base <= 0, 0.0, a), dtype=float)
        positive = k > 0
        base = Hv / np.where(positive, k, 1.0)
        with np.errstate(over="ignore"):
            z = -ndtri_exp(-np.maximum(base, 0.0))
            a = np.exp(m + s * z)
        a = np.where(base <= 0, 0.0, a)
        return np.asarray(np.where(positive, a, np.where(Hv <= 0, 0.0, np.inf)), dtype=float)

    def mean_duration(self, p: ParamValues) -> float:
        k = float(self.scale(p))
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
        return np.asarray(_val(p["rate"]) * np.asarray(age, dtype=float), dtype=float)

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.asarray(np.broadcast_to(_val(p["rate"]), np.shape(age)), dtype=float).copy()

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        r = _val(p["rate"])
        Hv = np.asarray(H, dtype=float)
        if _scalar(r):
            if r <= 0:
                return np.where(Hv <= 0, 0.0, np.inf)
            return np.asarray(Hv / r, dtype=float)
        positive = r > 0
        never = np.where(Hv <= 0, 0.0, np.inf)
        return np.asarray(np.where(positive, Hv / np.where(positive, r, 1.0), never), dtype=float)

    def mean_duration(self, p: ParamValues) -> float:
        r = float(p["rate"])
        return math.inf if r <= 0 else 1.0 / r

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        # The length-biased exponential is Gamma(2, 1/rate).
        return np.asarray(rng.gamma(2.0, 1.0 / _val(p["rate"]), n), dtype=float)


def _bridgeable_version(
    contract: MechanismContract, names: tuple[str, ...], implementation: str
) -> MechanismContract:
    """Version 1.1.0 of a 1.0.0 contract: identical, except that ``names`` may be
    supplied per unit by scale bridges."""
    return contract.model_copy(
        update={
            "version": "1.1.0",
            "parameters": tuple(
                p.model_copy(update={"bridgeable": True}) if p.name in names else p
                for p in contract.parameters
            ),
            "assumptions": (
                *contract.assumptions,
                "A bridged parameter takes each unit's own value, read from the unit's "
                "state when its sojourn starts or when a shared source changes.",
            ),
            "implementation": implementation,
        }
    )


class BridgeableLogNormalTransition(LogNormalTransition):
    contract = _bridgeable_version(
        LogNormalTransition.contract,
        ("mean", "sd", "hazard_multiplier"),
        "vitalis.domain.mechanisms.library.state_transition:BridgeableLogNormalTransition",
    )


class BridgeableConstantHazardTransition(ConstantHazardTransition):
    contract = _bridgeable_version(
        ConstantHazardTransition.contract,
        ("rate",),
        "vitalis.domain.mechanisms.library.state_transition:BridgeableConstantHazardTransition",
    )


class FixedDurationTransition(StateTransitionMechanism):
    """Deterministic sojourn: the unit leaves exactly ``duration`` after entering.

    It contributes no hazard (``H = 0``); its exit time is ``age_at = duration``
    whatever the unit's Exp(1) threshold, so it must be the only exit of its state."""

    contract = MechanismContract(
        key="vitalis.state.fixed_duration_transition",
        version="1.0.0",
        name="Fixed state duration",
        description="The unit leaves its state exactly 'duration' after entering it "
        "(a scheduled transition). If an intervention shortens the duration below the "
        "time already spent in the state, the unit leaves at once.",
        category=MechanismCategory.CELLULAR,
        execution_type=ExecutionType.STATE_TRANSITION,
        supported_representations=(Representation.UNIT_POPULATION,),
        ports=(_UNIT_PORT,),
        parameters=(
            ParameterDefinition(
                name="duration",
                unit="s",
                bridgeable=True,
                description="Time spent in the state (> 0).",
            ),
        ),
        assumptions=("Every unit spends exactly the same time in the state (no variability).",),
        limitations=(
            "Must be the only transition out of its state.",
            "Deterministic: use a log-normal transition where durations vary.",
        ),
        implementation="vitalis.domain.mechanisms.library.state_transition:FixedDurationTransition",
    )
    exclusive = True

    @classmethod
    def validate_specific(cls, setup: MechanismSetup) -> ValidationReport:
        report = ValidationReport()
        if setup.parameters["duration"].value <= 0:
            report.error(
                "mechanism.parameter_non_positive",
                "parameter 'duration' must be positive",
                setup.binding_ref,
            )
        return report

    def cumulative_hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.zeros(np.shape(age))

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.zeros(np.shape(age))

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.asarray(np.broadcast_to(_val(p["duration"]), np.shape(H)), dtype=float).copy()

    def mean_duration(self, p: ParamValues) -> float:
        return float(p["duration"])

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        return np.asarray(np.broadcast_to(_val(p["duration"]), (n,)), dtype=float).copy()


class _ThresholdTransition(StateTransitionMechanism):
    """Fires as soon as the unit is in the source state and the watched variable is
    beyond ``threshold``; never otherwise."""

    timing = "threshold"

    @classmethod
    def _contract(cls, direction: str, comparison: str) -> MechanismContract:
        return MechanismContract(
            key=f"vitalis.state.{direction}_threshold_transition",
            version="1.0.0",
            name=f"{direction.capitalize()}-threshold state exit",
            description=f"The unit leaves its state at once when the watched numeric "
            f"variable is {comparison} 'threshold' (strictly). The threshold has the units "
            "of the watched variable.",
            category=MechanismCategory.CELLULAR,
            execution_type=ExecutionType.STATE_TRANSITION,
            supported_representations=(Representation.UNIT_POPULATION,),
            ports=(_UNIT_PORT, _WATCH_PORT),
            parameters=(
                ParameterDefinition(
                    name="threshold",
                    non_negative=False,
                    description="Value of the watched variable that triggers the exit "
                    "(units of that variable).",
                ),
            ),
            assumptions=(
                "The exit is immediate: no delay between meeting the condition and leaving.",
                "A threshold exit takes precedence over any hazard-driven exit of the same state.",
            ),
            limitations=(
                "The watched variable must belong to the unit (or one of its compartments).",
            ),
            implementation="vitalis.domain.mechanisms.library.state_transition:"
            f"{direction.capitalize()}ThresholdTransition",
        )

    def cumulative_hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.zeros(np.shape(age))

    def hazard(self, age: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.zeros(np.shape(age))

    def age_at(self, H: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.full(np.shape(H), np.inf)

    def mean_duration(self, p: ParamValues) -> float:
        return math.inf

    def length_biased(self, rng: np.random.Generator, n: int, p: ParamValues) -> np.ndarray:
        return np.full(n, np.inf)


class BelowThresholdTransition(_ThresholdTransition):
    contract = _ThresholdTransition._contract("below", "below")

    def met(self, x: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.asarray(np.asarray(x, dtype=float) < float(p["threshold"]), dtype=bool)


class AboveThresholdTransition(_ThresholdTransition):
    contract = _ThresholdTransition._contract("above", "above")

    def met(self, x: np.ndarray, p: ParamValues) -> np.ndarray:
        return np.asarray(np.asarray(x, dtype=float) > float(p["threshold"]), dtype=bool)


STATE_TRANSITION_MECHANISMS: tuple[type[StateTransitionMechanism], ...] = (
    LogNormalTransition,
    ConstantHazardTransition,
    BridgeableLogNormalTransition,
    BridgeableConstantHazardTransition,
    FixedDurationTransition,
    BelowThresholdTransition,
    AboveThresholdTransition,
)
