"""Numerical operating limits: stiffness, tolerances, extreme magnitudes, steep Hill curves.

See docs/development/numerical-limits.md for the measured limits these tests pin down.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from vitalis.domain.bridges import BridgeMapping, CompiledMapping, MappingKind
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.hill import hill_fraction
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

from ..conftest import mass_action
from .test_regulation_transport import gene_model

pytestmark = pytest.mark.scientific

STIFF_METHODS = ("LSODA", "BDF", "Radau")


def _build(species: dict[str, Q], reactions: list[tuple]) -> ModelDefinition:  # type: ignore[type-arg, valid-type]
    model = ModelDefinition("numerics")
    ents = {}
    for name, q in species.items():
        ents[name] = model.graph.add_entity(
            BiologicalEntity(entity_type=EntityType.MOLECULE, name=name)
        )
        model.set_initial(ents[name].id, q)
    for label, rs, ps, k in reactions:
        model.add_binding(
            mass_action(label, [(ents[a], s) for a, s in rs], [(ents[a], s) for a, s in ps], k)
        )
    return model


def _run(model: ModelDefinition, t_end: float, interval: float, **cfg: object) -> SimulationResult:
    compiled = compile_for(model, default_registry(), Representation.CONCENTRATION)
    config = SolverConfiguration(
        kind=SolverKind.ODE,
        t_end=t_end,
        observation_interval=interval,
        **cfg,  # type: ignore[arg-type]
    )
    result = create_simulation(compiled, config).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation
    return result


# --- Stiff reference: Robertson's chemical kinetics -------------------------------------

#: Hairer & Wanner, "Solving ODEs II", Robertson problem at t = 40 (10 significant digits).
ROBERTSON_T40 = {"A": 0.7158270687, "B": 9.185534764e-6, "C": 0.2841637457}


def robertson() -> ModelDefinition:
    return _build(
        {"A": Q(1, "mM"), "B": Q(0, "mM"), "C": Q(0, "mM")},
        [
            ("r1", [("A", 1)], [("B", 1)], Q(0.04, "1/s")),
            ("r2", [("B", 2)], [("B", 1), ("C", 1)], Q(3e7, "1/(mM*s)")),
            ("r3", [("B", 1), ("C", 1)], [("A", 1), ("C", 1)], Q(1e4, "1/(mM*s)")),
        ],
    )


@pytest.mark.parametrize("method", STIFF_METHODS)
def test_stiff_robertson_converges_as_tolerance_tightens(method: str) -> None:
    """Rate constants span 9 orders of magnitude. Every implicit method must reach the
    published solution within 10 x rtol, conserve A + B + C, and improve with rtol."""
    errors = []
    for rtol in (1e-6, 1e-8):
        r = _run(robertson(), 40, 40, method=method, rtol=rtol, atol=1e-14)
        rel = {k: abs(r.final(k) - v) / v for k, v in ROBERTSON_T40.items()}
        assert max(rel.values()) < 10 * rtol, (rtol, rel)
        assert abs(sum(r.final(k) for k in ROBERTSON_T40) - 1.0) < 1e-12
        errors.append(max(rel.values()))
    # the reference itself has 10 digits, so convergence is only visible above ~1e-9
    assert errors[1] < errors[0] or errors[1] < 1e-9


def test_explicit_method_handles_stiffness_only_at_high_cost() -> None:
    """RK45 is accurate on Robertson but needs orders of magnitude more evaluations than
    an implicit method: the documented reason the ODE default is LSODA."""
    implicit = _run(robertson(), 40, 40, method="LSODA", rtol=1e-6, atol=1e-14)
    explicit = _run(robertson(), 40, 40, method="RK45", rtol=1e-4, atol=1e-14)
    assert abs(explicit.final("A") - ROBERTSON_T40["A"]) / ROBERTSON_T40["A"] < 1e-4
    assert explicit.metadata["solver_statistics"]["rhs_evaluations"] > (
        50 * implicit.metadata["solver_statistics"]["rhs_evaluations"]
    )


@pytest.mark.parametrize("method", [*STIFF_METHODS, "RK45", "DOP853"])
def test_tolerance_convergence_on_exponential_decay(method: str) -> None:
    """Global error of A(t) = exp(-k t) falls as rtol tightens and stays within ~100 x rtol."""
    k, t_end = 0.7, 6.0
    exact = math.exp(-k * t_end)
    errors = []
    for rtol in (1e-4, 1e-6, 1e-8, 1e-10):
        model = _build({"A": Q(1, "mM")}, [("decay", [("A", 1)], [], Q(k, "1/s"))])
        r = _run(model, t_end, t_end, method=method, rtol=rtol, atol=1e-16)
        errors.append(abs(r.final("A") - exact) / exact)
        assert errors[-1] < 100 * rtol, (rtol, errors[-1])
    assert errors[-1] < errors[0] / 1e3


def test_extreme_rate_ratio_stays_accurate() -> None:
    """Fast (1e6 /s) and slow (1e-6 /s) first-order decays in one system: stiffness ratio
    1e12. Each species must match its own exponential."""
    model = _build(
        {"F": Q(1, "mM"), "S": Q(1, "mM")},
        [
            ("fast", [("F", 1)], [], Q(1e6, "1/s")),
            ("slow", [("S", 1)], [], Q(1e-6, "1/s")),
        ],
    )
    r = _run(model, 1e5, 1e4, rtol=1e-8, atol=1e-14)
    assert abs(r.final("S") - math.exp(-0.1)) < 1e-7
    assert abs(r.final("F")) < 1e-12  # exp(-1e11) underflows; it must not go negative
    assert r.validation.is_valid


# --- Magnitudes and the absolute tolerance -----------------------------------------------


@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e9])
def test_relative_accuracy_is_scale_free_above_the_atol_floor(scale: float) -> None:
    """From 1 nM to 1e9 mM the decay is resolved to the default rtol regime (<1e-4)."""
    model = _build({"A": Q(scale, "mM")}, [("decay", [("A", 1)], [], Q(1, "1/s"))])
    r = _run(model, 5, 5)
    assert abs(r.final("A") / scale - math.exp(-5)) / math.exp(-5) < 1e-4
    assert not any(i.code == "solver.atol_resolution" for i in r.validation.issues)


def test_values_near_atol_are_flagged_and_fixed_by_lowering_atol() -> None:
    """At 1 fM (1e-12 mM, equal to the default atol in SI) a decay completes with ~16%
    error. The run must warn, and following the warning's advice must fix it."""
    model = _build({"A": Q(1e-12, "mM")}, [("decay", [("A", 1)], [], Q(1, "1/s"))])
    coarse = _run(model, 5, 5)
    codes = [i.code for i in coarse.validation.warnings]
    assert "solver.atol_resolution" in codes
    assert abs(coarse.final("A") / 1e-12 - math.exp(-5)) / math.exp(-5) > 0.01  # the hazard
    fine = _run(model, 5, 5, atol=1e-18)
    assert abs(fine.final("A") / 1e-12 - math.exp(-5)) / math.exp(-5) < 1e-4
    assert "solver.atol_resolution" not in [i.code for i in fine.validation.warnings]


# --- Steep and extreme Hill curves -------------------------------------------------------

XS = np.array([0.0, 1e-300, 1e-12, 1e-6, 0.5, 1.0, 2.0, 1e6, 1e150, 1e300])


@pytest.mark.parametrize("n", [0.5, 1.0, 4.0, 50.0, 200.0])
@pytest.mark.parametrize("K", [1e-9, 1.0, 1e6])
def test_hill_fraction_is_finite_bounded_and_monotone(n: float, K: float) -> None:
    act = hill_fraction(XS, K, n)
    rep = hill_fraction(XS, K, n, repression=True)
    for f in (act, rep):
        assert np.all(np.isfinite(f)) and np.all((f >= 0) & (f <= 1))
    assert np.all(np.diff(act) >= 0) and np.all(np.diff(rep) <= 0)
    assert act[0] == 0.0 and rep[0] == 1.0
    np.testing.assert_allclose(act + rep, 1.0, atol=1e-15)
    at_k = hill_fraction(np.array([K]), K, n)
    assert at_k[0] == pytest.approx(0.5, rel=1e-12)


def test_hill_fraction_is_bitwise_unchanged_where_the_literal_formula_is_finite() -> None:
    """Stored runs must keep reproducing: no change where the old formula was finite."""
    x = np.linspace(0, 5, 101)
    for n in (1.0, 2.0, 3.7):
        with np.errstate(all="ignore"):
            literal = x**n / (1.5**n + x**n)
        assert np.array_equal(hill_fraction(x, 1.5, n), literal)


@pytest.mark.parametrize("kind", [MappingKind.HILL, MappingKind.HILL_REPRESSION])
def test_steep_bridge_mapping_saturates_instead_of_returning_nan(kind: MappingKind) -> None:
    mapping = BridgeMapping(
        kind=kind,
        parameters={
            "baseline": Q(0.1, "1/h"),
            "amplitude": Q(1, "1/h"),
            "K": Q(1, "mM"),
            "n": Q(200, "1"),
        },
    )
    y = CompiledMapping(mapping)(np.array([0.0, 0.99, 1.01, 1e3])) * 3600
    assert np.all(np.isfinite(y))
    low, high = (0.1, 1.1) if kind is MappingKind.HILL else (1.1, 0.1)
    np.testing.assert_allclose(y[[0, -1]], [low, high], rtol=1e-12)


@pytest.mark.parametrize(
    ("mode", "regulator", "K", "n"),
    [
        ("activation", 100.0, 1.0, 200.0),  # x^n = 1e400 overflowed: inf / inf
        ("repression", 100.0, 1.0, 200.0),
        ("activation", 0.0, 1e-6, 60.0),  # K^n = 1e-360 underflowed: 0 / 0
        ("repression", 0.0, 1e-6, 60.0),
    ],
)
def test_steep_gene_regulation_simulates_to_the_exact_solution(
    mode: str, regulator: float, K: float, n: float
) -> None:
    """dP/dt = basal + vmax f(R) - kd P with constant R: P(t) = v/kd (1 - exp(-kd t))."""
    basal, vmax, kd, t_end = 0.1, 2.0, 0.5, 8.0
    model = gene_model(mode, regulator, "mM", basal=basal, vmax=vmax, K=K, n=n, kd=kd)
    r = _run(model, t_end, 1.0)
    on = (mode == "activation") == (regulator > K)
    v = basal + (vmax if on else 0.0)
    expected = v / kd * (1 - np.exp(-kd * r.times))
    np.testing.assert_allclose(r.series("P"), expected, rtol=1e-6, atol=1e-12)


# --- Near-zero substrate -----------------------------------------------------------------


def _mm_model(s0: float, km: float) -> ModelDefinition:
    from vitalis.domain.model import MechanismBinding, PortBinding

    model = ModelDefinition("mm depletion")
    s, p, e = (
        model.graph.add_entity(BiologicalEntity(entity_type=t, name=n))
        for n, t in [("S", "metabolite"), ("P", "metabolite"), ("E", "protein")]
    )
    model.add_binding(
        MechanismBinding(
            label="mm",
            mechanism_key="vitalis.kinetics.michaelis_menten",
            mechanism_version="1.0.0",
            ports={
                k: [PortBinding(entity_id=x.id)]
                for k, x in [("substrate", s), ("product", p), ("enzyme", e)]
            },
            parameters={"kcat": Q(10, "1/s"), "Km": Q(km, "mM")},
        )
    )
    for x, v in ((s, s0), (p, 0.0), (e, 0.1)):
        model.set_initial(x.id, Q(v, "mM"))
    return model


@pytest.mark.parametrize("km", [1e-6, 1.0])
def test_michaelis_menten_runs_to_exhaustion_without_negative_substrate(km: float) -> None:
    """Driving S to ~0 (far below Km, or with a tiny Km) must neither go negative nor lose
    mass. The integrated-rate law Km ln(S0/S) + (S0 - S) = kcat E t is checked where S is
    still resolvable."""
    s0, kcat, e = 1.0, 10.0, 0.1
    r = _run(_mm_model(s0, km), 30, 0.25, rtol=1e-10, atol=1e-16)
    s, p = r.series("S"), r.series("P")
    # round-off may undershoot zero by far less than atol (observed ~1e-34); the clamped
    # flux keeps it from growing, and validation accepts it
    assert s.min() > -1e-20 and r.validation.is_valid
    np.testing.assert_allclose(s + p, s0, rtol=1e-9)
    ok = s > 1e-6
    lhs = km * np.log(s0 / s[ok]) + (s0 - s[ok])
    np.testing.assert_allclose(lhs, kcat * e * r.times[ok], rtol=1e-6)


def test_zero_substrate_gives_zero_flux_not_nan() -> None:
    r = _run(_mm_model(0.0, 1e-6), 5, 1)
    assert np.all(r.series("S") == 0) and np.all(r.series("P") == 0)
