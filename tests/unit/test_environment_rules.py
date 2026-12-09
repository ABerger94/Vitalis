"""Milestone A5: environment rules (decision D8), the immune library and the stationary
start with zero-rate exits."""

from __future__ import annotations

import numpy as np
import pytest

from vitalis.biology.hair.diseases.areata import MILIEU, build_areata, evidence
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.mechanisms.contract import ExecutionType
from vitalis.domain.mechanisms.library.immune import (
    IMMUNE_MECHANISMS,
    CytotoxicActivity,
    InterferonResponse,
    JakStatSignalling,
    PrivilegeRestoration,
)
from vitalis.domain.model import ModelDefinition, StateTransition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.domain.validation import ModelValidationError
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.units.compiler import compile_unit_model


def errors(model: ModelDefinition) -> set[str]:
    report, _ = compile_unit_model(model, default_registry())
    return {i.code for i in report.errors}


def _apply(cls: type, values: dict[str, float], p: dict[str, float]) -> dict[str, float]:
    out = object.__new__(cls).apply({k: np.array([v]) for k, v in values.items()}, p)
    return {k: float(v[0]) for k, v in out.items()}


def test_immune_mechanisms_are_registered_environment_rules() -> None:
    reg = default_registry()
    for cls in IMMUNE_MECHANISMS:
        c = cls.contract
        assert c.execution_type is ExecutionType.ENVIRONMENT_RULE
        assert c.supported_representations == (Representation.UNIT_POPULATION,)
        assert reg.get(c.key, c.version).contract.content_hash == c.content_hash


def test_library_is_normalized_to_the_disease_reference_and_zero_without_ifn() -> None:
    one = {"K": 1.0, "n": 1.0}
    for K, n in ((1.0, 1.0), (3.0, 2.0), (0.2, 1.5)):
        assert _apply(JakStatSignalling, {"cytokine": 1, "jak": 1}, {"K": K, "n": n})[
            "signal"
        ] == pytest.approx(1.0)
    assert _apply(JakStatSignalling, {"cytokine": 0, "jak": 1}, one)["signal"] == 0.0
    # JAK capacity scales the signal linearly; more IFN-gamma, more signal
    assert _apply(JakStatSignalling, {"cytokine": 1, "jak": 0.1}, one)["signal"] == pytest.approx(
        0.1
    )
    assert _apply(JakStatSignalling, {"cytokine": 3, "jak": 1}, one)["signal"] == pytest.approx(1.5)
    r = _apply(InterferonResponse, {"signal": 2.0}, {"k_chemokine": 1.0, "k_il15": 0.5})
    assert r == {"chemokine": 2.0, "il15": 1.0}
    p = {"K_chemokine": 1.0, "K_il15": 2.0, "rho": 3.0}
    ref = {"chemokine": 1.0, "il15": 1.0, "jak": 1.0, "regulation": 1.0}
    assert _apply(CytotoxicActivity, ref, p)["activity"] == pytest.approx(1.0)
    # each brake lowers activity: less chemokine, less JAK, IL-15 neutralized, more regulation
    for change in ({"chemokine": 0.5}, {"jak": 0.5}, {"il15_availability": 0.5}, {"regulation": 2}):
        assert _apply(CytotoxicActivity, {**ref, **change}, p)["activity"] < 1.0
    assert _apply(CytotoxicActivity, {**ref, "chemokine": 0.0}, p)["activity"] == 0.0
    d = _apply(PrivilegeRestoration, {"regulation": 1.0, "activity": 1.0}, {"kappa": 2.0})
    assert d["drive"] == pytest.approx(1.0)
    healthy = _apply(PrivilegeRestoration, {"regulation": 1.0, "activity": 0.0}, {"kappa": 2.0})
    assert healthy["drive"] == pytest.approx(3.0)


def _binding(model: ModelDefinition, label: str):  # type: ignore[no-untyped-def]
    return model.find_binding(label)


def test_environment_rules_are_ordered_and_checked() -> None:
    model = build_areata(follicles=20)
    report, compiled = compile_unit_model(model, default_registry())
    assert compiled is not None, report.issues
    order = [r.binding_ref for r in compiled.environment_rules]
    assert order.index("jak_stat_signalling") < order.index("interferon_response")
    assert order.index("interferon_response") < order.index("cytotoxic_activity")
    assert order.index("cytotoxic_activity") < order.index("restoration_signal")
    derived = {compiled.environment[i].variable for i in compiled.derived_environment}
    assert derived == {"ifn_signal", "chemokine", "il15", "cytotoxic_activity", "restoration_drive"}

    # two rules writing one variable
    m = build_areata(follicles=20)
    b = _binding(m, "interferon_response")
    sig = _binding(m, "jak_stat_signalling").ports["signal"]
    m.bindings[b.id] = b.model_copy(update={"ports": {**b.ports, "il15": sig}})
    assert "environment_rule.conflict" in errors(m)

    # a cycle: signalling reads the chemokine its downstream rule writes
    m = build_areata(follicles=20)
    b = _binding(m, "jak_stat_signalling")
    chem = _binding(m, "interferon_response").ports["chemokine"]
    m.bindings[b.id] = b.model_copy(update={"ports": {**b.ports, "cytokine": chem}})
    assert "environment_rule.cycle" in errors(m)

    # environment rules bind environment variables only, and take no transition
    m = build_areata(follicles=20)
    b = _binding(m, "interferon_response")
    phase = _binding(m, "privilege_collapse").ports["unit"]
    m.bindings[b.id] = b.model_copy(update={"ports": {**b.ports, "signal": phase}})
    assert "population.port_location" in errors(m)
    m = build_areata(follicles=20)
    b = _binding(m, "interferon_response")
    m.bindings[b.id] = b.model_copy(
        update={"transition": StateTransition(source="anagen", target="catagen")}
    )
    assert errors(m)

    # non-positive parameters are rejected
    m = build_areata(follicles=20, library={"cytotoxic_activity": {"rho": 0.0}})
    assert "mechanism.parameter_non_positive" in errors(m)


def test_stationary_start_needs_the_disease_exits_to_be_off() -> None:
    model = build_areata(follicles=20)
    milieu = model.graph.resolve_entity(MILIEU)
    model.set_initial(milieu.id, Q(1, "1"), "ifn_gamma")  # disease from the start
    assert "population.stationary_unsupported" in errors(model)
    # starting from a named state is fine
    model = build_areata(follicles=20, initial_state="anagen")
    model.set_initial(model.graph.resolve_entity(MILIEU).id, Q(1, "1"), "ifn_gamma")
    assert errors(model) == set()


def test_other_compilers_reject_environment_rules() -> None:
    model = build_areata(follicles=20)
    with pytest.raises(ModelValidationError):
        compile_model(model, default_registry(), Representation.CONCENTRATION)


def test_areata_provenance() -> None:
    model = build_areata(follicles=10)
    recs = evidence()
    assert len(recs) == 5
    for b in model.bindings.values():
        if not b.label.startswith(("anagen", "catagen", "telogen", "latency")):
            assert b.evidence_ids, b.label
            assert b.evidence_status.value == "unvalidated"
            for src in b.parameter_sources.values():
                assert src.assumption and src.assumption.startswith("ASSUMPTION")
    for br in model.bridges.values():
        if br.label.endswith("_rate"):
            assert set(br.parameter_sources) == {"intercept", "slope"}
    # bridged rates carry no value of their own
    assert _binding(model, "privilege_collapse").parameters == {}
    assert _binding(model, "dystrophic_catagen").parameters["rate"] == Q(4.0, "1/month")
