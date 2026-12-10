"""Intervention contracts (milestone A8).

An :class:`InterventionContract` is a *provenance-bearing description* of a model
perturbation. It carries the fields the research plan requires — target, mechanism of
action, perturbation type, magnitude, selectivity, duration, timing, dose-response,
off-target effects, evidence references, validation status — and it *compiles down* to the
primitives that already exist: timed :class:`~vitalis.simulation.events.Intervention`
events, or build-time parameter / initial overrides. It introduces **no** second
experiment system; combinations are several contracts assembled into one experiment
condition.

Language rule (plan §0, enforced by a test): an intervention is a **model perturbation**,
not a clinical act. The words *treatment*, *therapy* and *effective* never appear in a
contract's text except inside an explicit negation.

Setpoint reading (D11): for AGA, a timed intervention runs under the *absolute* setpoint
(fixed at build) and a static rule-parameter override runs under the *relative* setpoint
(recomputed). A contract carries the label; results from the two readings are never mixed.
"""

from __future__ import annotations

from enum import StrEnum
from typing import Any
from uuid import UUID

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)

from vitalis.domain.component_provenance import ParameterSource
from vitalis.domain.identifiers import new_id
from vitalis.domain.units import Quantity
from vitalis.simulation.events import Intervention, InterventionOperation


class PerturbationType(StrEnum):
    """The eight perturbation types of the plan. ``receptor_modulation`` covers both
    receptor inhibition and activation (the direction is in the operation / magnitude)."""

    RECEPTOR_MODULATION = "receptor_modulation"
    ENZYME_INHIBITION = "enzyme_inhibition"
    GENE_EXPRESSION = "gene_expression"
    CYTOKINE_NEUTRALIZATION = "cytokine_neutralization"
    LIGAND_SUPPLEMENTATION = "ligand_supplementation"
    CELL_POPULATION = "cell_population"
    MATRIX_REMODELING = "matrix_remodeling"
    ENVIRONMENTAL_CHANGE = "environmental_change"


class InterventionKind(StrEnum):
    """How the perturbation enters the model. ``timed`` is an event on a transition binding
    or environment variable; ``static`` is a build-time parameter / initial override."""

    TIMED = "timed"
    STATIC = "static"


class SetpointReading(StrEnum):
    """D11 reading an AGA result was produced under. ``not_applicable`` for non-AGA models
    (no miniaturization setpoint)."""

    ABSOLUTE = "absolute"
    RELATIVE = "relative"
    NOT_APPLICABLE = "not_applicable"


class ValidationStatus(StrEnum):
    """How far a contract's quantitative choices have been checked. Never ``validated``
    without a held-out comparison."""

    UNVALIDATED = "unvalidated"
    CALIBRATION_SET = "calibration-set"
    HELD_OUT_COMPARED = "held-out-compared"


class DoseResponsePoint(BaseModel):
    """One (magnitude, predicted-observable) point of a dose-response, where the model
    supports a graded response."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    magnitude: Quantity
    observable: str = Field(min_length=1)
    predicted: float


class OffTargetEffect(BaseModel):
    """An observable that must be reported alongside the intended one (collateral /
    adverse), named explicitly so the report cannot quietly omit it."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    observable: str = Field(min_length=1)
    note: str = Field(min_length=1)


_FORBIDDEN_WORDS = ("treatment", "therapy", "effective")
#: A line may use a forbidden word only if it also carries one of these negation markers.
#: These cover the phrasings the contracts and rendered reports actually use to negate a
#: clinical reading (e.g. "not clinical acts", "no result is a ... recommendation",
#: "(explicit negation)").
_NEGATION_MARKERS = (
    "not a",
    "not an",
    "is not",
    "never a",
    "not clinical",
    "no claim",
    "no result",
    "nothing here",
    "explicit negation",
)


def forbidden_language(text: str) -> list[str]:
    """Return the forbidden words that appear in ``text`` outside an explicit negation.

    Used by the contract validator and by the A8 language test over rendered reports.
    A word is allowed on a line that also contains a negation marker."""
    offenders: list[str] = []
    for raw_line in text.splitlines() or [text]:
        line = raw_line.lower()
        if any(marker in line for marker in _NEGATION_MARKERS):
            continue
        offenders.extend(w for w in _FORBIDDEN_WORDS if w in line)
    return sorted(set(offenders))


class InterventionContract(BaseModel):
    """A provenance-bearing description of a model perturbation.

    The concrete perturbation is held as either ``interventions`` (for ``kind == timed``)
    or ``parameter_overrides`` / ``initial_overrides`` (for ``kind == static``). The
    metadata fields carry provenance; a contract asserts nothing about efficacy, and
    ``validation_status`` starts at ``unvalidated``.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID = Field(default_factory=new_id)
    name: str = Field(min_length=1)
    perturbation_type: PerturbationType
    kind: InterventionKind
    target: str = Field(min_length=1)
    mechanism_of_action: str = Field(min_length=1)
    selectivity: str = Field(min_length=1)
    setpoint_reading: SetpointReading = SetpointReading.NOT_APPLICABLE
    validation_status: ValidationStatus = ValidationStatus.UNVALIDATED

    #: Concrete perturbation (exactly one form is populated; see the validator).
    interventions: tuple[Intervention, ...] = ()
    parameter_overrides: dict[str, Quantity] = Field(default_factory=dict)
    initial_overrides: dict[str, Quantity] = Field(default_factory=dict)

    #: The observable the perturbation primarily acts on (for ranking / dose-response).
    primary_observable: str | None = None
    dose_response: tuple[DoseResponsePoint, ...] = ()
    off_target_effects: tuple[OffTargetEffect, ...] = ()
    #: One source per quantitative choice; an unsupported magnitude is flagged assumption.
    evidence_refs: tuple[ParameterSource, ...] = ()
    notes: str | None = None

    @model_serializer(mode="wrap")
    def _omit_empty(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        for key, value in (
            ("interventions", self.interventions),
            ("parameter_overrides", self.parameter_overrides),
            ("initial_overrides", self.initial_overrides),
            ("dose_response", self.dose_response),
            ("off_target_effects", self.off_target_effects),
            ("evidence_refs", self.evidence_refs),
        ):
            if not value:
                data.pop(key, None)
        for key in ("primary_observable", "notes"):
            if getattr(self, key) is None:
                data.pop(key, None)
        return data

    @model_validator(mode="after")
    def _check(self) -> InterventionContract:
        has_timed = bool(self.interventions)
        has_static = bool(self.parameter_overrides or self.initial_overrides)
        if self.kind is InterventionKind.TIMED:
            if not has_timed or has_static:
                raise ValueError("a timed contract carries interventions and no overrides")
        else:
            if not has_static or has_timed:
                raise ValueError("a static contract carries overrides and no interventions")
        # Language rule over the human-written fields.
        text = " \n".join(
            [self.name, self.mechanism_of_action, self.selectivity, self.notes or ""]
            + [o.note for o in self.off_target_effects]
        )
        offenders = forbidden_language(text)
        if offenders:
            raise ValueError(
                "interventions are model perturbations, not clinical acts: the words "
                f"{offenders} must not appear except inside an explicit negation"
            )
        return self

    def describe(self) -> str:
        bits = [f"{self.name} [{self.perturbation_type.value}, {self.kind.value}]"]
        if self.setpoint_reading is not SetpointReading.NOT_APPLICABLE:
            bits.append(f"setpoint={self.setpoint_reading.value}")
        return " ".join(bits)


def combine(
    name: str, *contracts: InterventionContract
) -> tuple[tuple[Intervention, ...], dict[str, Quantity], dict[str, Quantity]]:
    """Assemble several contracts into one condition's pieces: the merged timed
    interventions and the merged static overrides. Raises on a conflicting override of the
    same handle (two contracts setting the same parameter to different values) and on
    mixing setpoint readings, so a combination is never silently inconsistent."""
    readings = {
        c.setpoint_reading
        for c in contracts
        if c.setpoint_reading is not SetpointReading.NOT_APPLICABLE
    }
    if len(readings) > 1:
        raise ValueError(
            f"combination '{name}' mixes setpoint readings {sorted(r.value for r in readings)}; "
            "D11 forbids mixing absolute and relative results"
        )
    interventions: list[Intervention] = []
    params: dict[str, Quantity] = {}
    initial: dict[str, Quantity] = {}
    for c in contracts:
        interventions.extend(c.interventions)
        for handle, q in c.parameter_overrides.items():
            if handle in params and params[handle] != q:
                raise ValueError(f"combination '{name}' conflicts on parameter '{handle}'")
            params[handle] = q
        for handle, q in c.initial_overrides.items():
            if handle in initial and initial[handle] != q:
                raise ValueError(f"combination '{name}' conflicts on initial '{handle}'")
            initial[handle] = q
    return tuple(interventions), params, initial


__all__ = [
    "DoseResponsePoint",
    "InterventionContract",
    "InterventionKind",
    "InterventionOperation",
    "OffTargetEffect",
    "PerturbationType",
    "SetpointReading",
    "ValidationStatus",
    "combine",
    "forbidden_language",
]
