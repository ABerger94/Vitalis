"""Evidence-schema additions stay additive and bit-identical (milestone A7).

The A7 context fields and the calibration provenance on ParameterSource are omitted from
documents when unset, so records written before A7 keep their content hashes.
"""

from __future__ import annotations

from datetime import UTC, datetime
from uuid import uuid4

import pytest

from vitalis.domain.component_provenance import CalibrationProvenance, ParameterSource
from vitalis.domain.evidence import EvidenceContext, ExperimentalSystem


def test_new_context_fields_are_omitted_when_unset() -> None:
    c = EvidenceContext(species="Homo sapiens", anatomical_site="scalp")
    d = c.model_dump(mode="json")
    for name in ("disease_subtype", "biological_population", "conditions"):
        assert name not in d
    # the pre-A7 shape is preserved exactly (12 keys, old nulls kept)
    assert len(d) == 12


def test_new_context_fields_appear_when_set_and_round_trip() -> None:
    c = EvidenceContext(
        species="Homo sapiens",
        disease_context="cicatricial alopecia",
        disease_subtype="lichen planopilaris",
        biological_population="C3H/HeJ",
        conditions="IFN-gamma 50 IU/mL, 4 days",
    )
    d = c.model_dump(mode="json")
    assert d["disease_subtype"] == "lichen planopilaris"
    assert d["biological_population"] == "C3H/HeJ"
    assert d["conditions"] == "IFN-gamma 50 IU/mL, 4 days"
    assert EvidenceContext.model_validate(d) == c


def test_parameter_source_calibration_is_omitted_when_unset() -> None:
    assert "calibration" not in ParameterSource(assumption="x").model_dump(mode="json")
    assert "calibration" not in ParameterSource(evidence_ids=(uuid4(),)).model_dump(mode="json")


def test_fitted_parameter_source_carries_calibration_and_needs_evidence() -> None:
    cal = CalibrationProvenance(
        method="LS",
        dataset_id="C1:anagen",
        fitted_at=datetime(2026, 12, 10, tzinfo=UTC),
        value_low=16.0,
        value_high=18.0,
    )
    src = ParameterSource(evidence_ids=(uuid4(),), calibration=cal)
    assert "calibration" in src.model_dump(mode="json")
    # a fit must name the calibration dataset in evidence_ids, not be an assumption
    with pytest.raises(ValueError, match="calibration dataset"):
        ParameterSource(assumption="fitted", calibration=cal)
    # and with neither evidence nor assumption it fails the exactly-one rule
    with pytest.raises(ValueError, match="exactly one"):
        ParameterSource(calibration=cal)


def test_calibration_range_must_be_ordered() -> None:
    with pytest.raises(ValueError, match="value_low must not exceed"):
        CalibrationProvenance(
            method="LS",
            dataset_id="d",
            fitted_at=datetime(2026, 12, 10, tzinfo=UTC),
            value_low=5.0,
            value_high=1.0,
        )
    with pytest.raises(ValueError, match="both value_low and value_high"):
        CalibrationProvenance(
            method="LS",
            dataset_id="d",
            fitted_at=datetime(2026, 12, 10, tzinfo=UTC),
            value_low=5.0,
        )


def test_classify_never_auto_promotes_to_established() -> None:
    from vitalis.evidence.claims import EvidenceClass, classify

    human = EvidenceContext(
        species="Homo sapiens", experimental_system=ExperimentalSystem.CLINICAL_OBSERVATIONAL
    )
    assert classify(human) is EvidenceClass.HUMAN_OBSERVATIONAL
    mouse = EvidenceContext(species="Mus musculus", experimental_system=ExperimentalSystem.IN_VIVO)
    assert classify(mouse) is EvidenceClass.ANIMAL_MODEL
    assert EvidenceClass.ESTABLISHED_HUMAN not in {classify(human), classify(mouse)}
