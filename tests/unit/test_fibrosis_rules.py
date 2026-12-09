"""Unit tests for the shared fibrosis signalling library (milestone A6).

These are environment rules (decision D8), like the immune library: each output is
normalized to 1 at the fibrotic reference (every input 1) and 0 when its drive is
absent, and the anti-fibrotic levers scale as specified.
"""

from __future__ import annotations

import numpy as np
import pytest

from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.contract import ExecutionType
from vitalis.domain.mechanisms.library.fibrosis import (
    FIBROSIS_MECHANISMS,
    EcmRemodelling,
    FibroblastActivation,
    NicheInjury,
    TgfBetaSignalling,
)

ONE = np.array([1.0])
ZERO = np.array([0.0])


def _apply(cls: type, values: dict[str, np.ndarray], params: dict[str, float]) -> dict[str, float]:
    out: dict[str, np.ndarray] = object.__new__(cls).apply(values, params)
    return {k: float(v[0]) for k, v in out.items()}


def test_fibrosis_mechanisms_are_registered_environment_rules() -> None:
    reg = default_registry()
    assert len(FIBROSIS_MECHANISMS) == 4
    for cls in FIBROSIS_MECHANISMS:
        assert reg.has(cls.contract.key, cls.contract.version)
        assert cls.contract.execution_type is ExecutionType.ENVIRONMENT_RULE


def test_outputs_are_one_at_the_fibrotic_reference() -> None:
    tgf = _apply(TgfBetaSignalling, {"tgf_beta": ONE, "availability": ONE}, {"K": 1.0, "n": 1.0})
    assert tgf["signal"] == pytest.approx(1.0)
    fa = _apply(
        FibroblastActivation, {"tgf_signal": ONE, "inflammation": ONE}, {"K_tgf": 1.0, "gamma": 1.0}
    )
    assert fa["activated"] == pytest.approx(1.0)
    ecm = _apply(EcmRemodelling, {"activated": ONE, "degradation": ONE}, {"floor": 0.05})
    assert ecm["fibrotic_drive"] == pytest.approx(1.0)
    ni = _apply(NicheInjury, {"inflammation": ONE, "protection": ONE}, {"delta": 1.0})
    assert ni["injury"] == pytest.approx(1.0)


def test_outputs_are_zero_without_their_drive() -> None:
    assert _apply(TgfBetaSignalling, {"tgf_beta": ZERO}, {"K": 1.0, "n": 1.0})["signal"] == 0.0
    # no TGF-beta signal and no inflammation -> no fibroblast activation
    fa = _apply(
        FibroblastActivation,
        {"tgf_signal": ZERO, "inflammation": ZERO},
        {"K_tgf": 1.0, "gamma": 1.0},
    )
    assert fa["activated"] == 0.0
    assert _apply(EcmRemodelling, {"activated": ZERO}, {"floor": 0.05})["fibrotic_drive"] == 0.0
    assert _apply(NicheInjury, {"inflammation": ZERO}, {"delta": 1.0})["injury"] == 0.0


def test_antifibrotic_levers_scale_as_specified() -> None:
    # TGF-beta blockade is linear in availability
    blocked = _apply(
        TgfBetaSignalling, {"tgf_beta": ONE, "availability": np.array([0.1])}, {"K": 1.0, "n": 1.0}
    )
    assert blocked["signal"] == pytest.approx(0.1)
    # doubling MMP degradation halves the fibrotic drive
    deg2 = _apply(
        EcmRemodelling, {"activated": ONE, "degradation": np.array([2.0])}, {"floor": 0.05}
    )
    assert deg2["fibrotic_drive"] == pytest.approx(0.5)
    # the degradation floor bounds the ratio
    deg0 = _apply(EcmRemodelling, {"activated": ONE, "degradation": ZERO}, {"floor": 0.05})
    assert deg0["fibrotic_drive"] == pytest.approx(1.0 / 0.05)
    # niche protection reduces injury below the reference
    prot = _apply(NicheInjury, {"inflammation": ONE, "protection": np.array([5.0])}, {"delta": 1.0})
    assert prot["injury"] < 1.0


def test_optional_ports_default_to_no_effect() -> None:
    # availability / degradation / protection are optional and default to 1 (no effect)
    assert _apply(TgfBetaSignalling, {"tgf_beta": ONE}, {"K": 1.0, "n": 1.0})[
        "signal"
    ] == pytest.approx(1.0)
    assert _apply(EcmRemodelling, {"activated": ONE}, {"floor": 0.05})[
        "fibrotic_drive"
    ] == pytest.approx(1.0)
    assert _apply(NicheInjury, {"inflammation": ONE}, {"delta": 1.0})["injury"] == pytest.approx(
        1.0
    )
