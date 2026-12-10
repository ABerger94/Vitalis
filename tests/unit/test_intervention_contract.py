"""A8 intervention-contract tests: field contract, the timed-xor-static rule, the
language rule (``treatment``/``therapy``/``effective`` only inside a negation), the
omit-when-unset serializer, and ``combine`` (merging, conflict, mixed-reading guard)."""

from __future__ import annotations

import pytest

from vitalis.domain.intervention import (
    InterventionContract,
    InterventionKind,
    InterventionOperation,
    PerturbationType,
    SetpointReading,
    combine,
    forbidden_language,
)
from vitalis.domain.units import Q
from vitalis.simulation.events import Intervention


def _timed(
    name: str, target: str, value: float, *, reading: SetpointReading
) -> InterventionContract:
    return InterventionContract(
        name=name,
        perturbation_type=PerturbationType.RECEPTOR_MODULATION,
        kind=InterventionKind.TIMED,
        target=target,
        mechanism_of_action="a model perturbation of a shared signal",
        selectivity="acts on the named handle only",
        setpoint_reading=reading,
        interventions=(
            Intervention(
                time=Q(0.0, "month"),
                target=target,
                operation=InterventionOperation.SET,
                value=Q(value, "1"),
                label=f"{target}={value}",
            ),
        ),
    )


def _static(name: str, handle: str, value: float) -> InterventionContract:
    return InterventionContract(
        name=name,
        perturbation_type=PerturbationType.ENZYME_INHIBITION,
        kind=InterventionKind.STATIC,
        target=handle,
        mechanism_of_action="a build-time override of a rate parameter",
        selectivity="acts on the named parameter only",
        parameter_overrides={handle: Q(value, "1")},
    )


def test_forbidden_language_flags_bare_but_allows_negation() -> None:
    assert forbidden_language("this is an effective treatment") == ["effective", "treatment"]
    # A negation marker on the same line clears the words.
    assert forbidden_language("this is not a treatment and no claim of therapy") == []
    assert forbidden_language("a generic pro-growth lever on the cycle") == []


def test_contract_rejects_forbidden_language() -> None:
    with pytest.raises(ValueError, match="model perturbations, not clinical acts"):
        InterventionContract(
            name="an effective therapy",  # bare forbidden words
            perturbation_type=PerturbationType.LIGAND_SUPPLEMENTATION,
            kind=InterventionKind.STATIC,
            target="x.k",
            mechanism_of_action="supplies a ligand",
            selectivity="acts on x only",
            parameter_overrides={"x.k": Q(2.0, "1")},
        )


def test_timed_contract_must_not_carry_overrides() -> None:
    with pytest.raises(ValueError, match="timed contract"):
        InterventionContract(
            name="bad timed",
            perturbation_type=PerturbationType.RECEPTOR_MODULATION,
            kind=InterventionKind.TIMED,
            target="x.k",
            mechanism_of_action="moves x",
            selectivity="x only",
            interventions=(
                Intervention(
                    time=Q(0.0, "month"),
                    target="x.k",
                    operation=InterventionOperation.MULTIPLY,
                    value=Q(2.0, "1"),
                    label="x2",
                ),
            ),
            parameter_overrides={"x.k": Q(2.0, "1")},  # not allowed alongside timed
        )


def test_static_contract_must_carry_overrides() -> None:
    with pytest.raises(ValueError, match="static contract"):
        InterventionContract(
            name="empty static",
            perturbation_type=PerturbationType.ENZYME_INHIBITION,
            kind=InterventionKind.STATIC,
            target="x.k",
            mechanism_of_action="overrides x",
            selectivity="x only",
        )


def test_serializer_omits_unset_collections_and_optionals() -> None:
    contract = _static("ligand down", "papilla.k", 0.5)
    data = contract.model_dump(mode="json")
    # Unset forms and optionals are omitted entirely (content-hash stability).
    assert "interventions" not in data
    assert "initial_overrides" not in data
    assert "dose_response" not in data
    assert "off_target_effects" not in data
    assert "primary_observable" not in data
    assert "notes" not in data
    assert data["parameter_overrides"]  # the populated form is present


def test_combine_merges_timed_and_static() -> None:
    a = _timed("a", "Env:x", 0.3, reading=SetpointReading.ABSOLUTE)
    b = _static("b", "r.k", 0.5)
    ivs, params, initial = combine("a+b", a, b)
    assert len(ivs) == 1
    assert params == {"r.k": Q(0.5, "1")}
    assert initial == {}


def test_combine_rejects_conflicting_override() -> None:
    b1 = _static("b1", "r.k", 0.5)
    b2 = _static("b2", "r.k", 0.9)  # same handle, different value
    with pytest.raises(ValueError, match="conflicts on parameter"):
        combine("b1+b2", b1, b2)


def test_combine_rejects_mixed_setpoint_readings() -> None:
    absolute = _timed("abs", "Env:x", 0.3, reading=SetpointReading.ABSOLUTE)
    relative = InterventionContract(
        name="rel",
        perturbation_type=PerturbationType.ENVIRONMENTAL_CHANGE,
        kind=InterventionKind.STATIC,
        target="miniaturization.setpoint",
        mechanism_of_action="a build-time setpoint override",
        selectivity="setpoint only",
        setpoint_reading=SetpointReading.RELATIVE,
        parameter_overrides={"miniaturization.setpoint": Q(0.4, "1")},
    )
    with pytest.raises(ValueError, match="mixes setpoint readings"):
        combine("abs+rel", absolute, relative)
