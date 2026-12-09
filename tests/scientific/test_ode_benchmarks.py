"""Reference benchmarks: deterministic solver vs analytical solutions."""

import numpy as np
import pytest
from scipy.special import lambertw

from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.scientific
C = Representation.CONCENTRATION


def _run(model, registry, t_end, dt, **cfg):  # type: ignore[no-untyped-def]
    compiled = compile_model(model, registry, C)
    config = SolverConfiguration(kind=SolverKind.ODE, t_end=t_end, observation_interval=dt, **cfg)
    result = Simulation(compiled, config, seed=0).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation
    return result


def test_first_order_decay(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    k, a0 = 0.3, 50.0
    model = reaction_model(
        {"A": Q(a0, "uM"), "B": Q(0, "uM")}, [("decay", [("A", 1)], [("B", 1)], Q(k, "1/s"))]
    )
    r = _run(model, registry, 20, 0.5)
    expected = a0 * np.exp(-k * r.times)
    assert np.allclose(r.series("A"), expected, rtol=1e-5, atol=1e-9)
    assert np.allclose(r.series("A") + r.series("B"), a0, rtol=1e-9)


def test_second_order_dimerization(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    # 2A -> B with v = k[A]^2: d[A]/dt = -2k[A]^2  =>  A(t) = A0 / (1 + 2 k A0 t)
    k, a0 = 1e4, 10e-6  # 1/(M*s), M
    model = reaction_model(
        {"A": Q(a0 * 1e6, "uM"), "B": Q(0, "uM")},
        [("dimer", [("A", 2)], [("B", 1)], Q(k, "1/(M*s)"))],
    )
    r = _run(model, registry, 50, 1)
    expected_uM = (a0 / (1 + 2 * k * a0 * r.times)) * 1e6
    assert np.allclose(r.series("A"), expected_uM, rtol=1e-5)
    assert np.allclose(r.series("A") + 2 * r.series("B"), a0 * 1e6, rtol=1e-9)


def test_reversible_isomerization_equilibrium(reaction_model, registry) -> None:  # type: ignore[no-untyped-def]
    kf, kr, total = 2.0, 0.5, 10.0
    model = reaction_model(
        {"A": Q(total, "mM"), "B": Q(0, "mM")},
        [
            ("fwd", [("A", 1)], [("B", 1)], Q(kf, "1/s")),
            ("rev", [("B", 1)], [("A", 1)], Q(kr, "1/s")),
        ],
    )
    r = _run(model, registry, 10, 0.1)
    expected_a = total * (kr + kf * np.exp(-(kf + kr) * r.times)) / (kf + kr)
    assert np.allclose(r.series("A"), expected_a, rtol=1e-5)
    assert r.final("B") / r.final("A") == pytest.approx(kf / kr, rel=1e-6)


def _mm_model(kcat: float, km_uM: float, s0: float, e0: float) -> ModelDefinition:
    model = ModelDefinition("mm")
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
            parameters={"kcat": Q(kcat, "1/s"), "Km": Q(km_uM, "uM")},
        )
    )
    for x, v in ((s, s0), (p, 0.0), (e, e0)):
        model.set_initial(x.id, Q(v, "uM"))
    return model


def test_michaelis_menten_matches_lambert_w_solution(registry) -> None:  # type: ignore[no-untyped-def]
    # Integrated MM rate law (Schnell & Mendoza 1997): S(t) = Km W[(S0/Km) exp((S0 - Vmax t)/Km)]
    kcat, km, s0, e0 = 10.0, 11.0, 100.0, 1.0
    r = _run(_mm_model(kcat, km, s0, e0), registry, 20, 0.5)
    vmax = kcat * e0
    expected = km * np.real(lambertw((s0 / km) * np.exp((s0 - vmax * r.times) / km)))
    assert np.allclose(r.series("S"), expected, rtol=1e-5, atol=1e-7)


def test_mass_action_scheme_approaches_qssa(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    # With [E]0 << [S]0 + Km the elementary scheme converges to Michaelis-Menten:
    # Km = (koff + kcat)/kon = 11 uM, Vmax = kcat [E]0 = 10 uM/s.
    full = _run(enzyme_model, registry, 20, 0.5)
    qssa = _run(_mm_model(10.0, 11.0, 100.0, 1.0), registry, 20, 0.5)
    assert np.max(np.abs(full.series("P") - qssa.series("P"))) < 0.02 * 100  # < 2% of S0


def test_results_insensitive_to_solver_tolerance_and_method(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    tight = _run(enzyme_model, registry, 20, 1, rtol=1e-10, atol=1e-14)
    loose = _run(enzyme_model, registry, 20, 1, rtol=1e-6, atol=1e-12)
    bdf = _run(enzyme_model, registry, 20, 1, method="BDF", rtol=1e-8)
    for other in (loose, bdf):
        assert np.allclose(tight.series("P"), other.series("P"), rtol=1e-3, atol=1e-3)


def test_ode_runs_are_bitwise_deterministic(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    assert (
        _run(enzyme_model, registry, 10, 1).data_hash()
        == _run(enzyme_model, registry, 10, 1).data_hash()
    )


@pytest.mark.scientific
@pytest.mark.parametrize("method", ["LSODA", "BDF", "DOP853"])
def test_dense_observation_grid_keeps_solver_accuracy(reaction_model, registry, method) -> None:  # type: ignore[no-untyped-def]
    """Regression guard: observing every 1 ms must not degrade accuracy.

    Restarting multistep integrators at each observation once cost ~1e-5 relative
    error at rtol=1e-8; observations are now read from dense output within segments.
    """
    model = reaction_model({"A": Q(10, "uM")}, [("decay", [("A", 1)], [], Q(0.5, "1/s"))])
    compiled = compile_model(model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(
        kind=SolverKind.ODE, t_end=4, observation_interval=0.001, method=method
    )
    result = Simulation(compiled, cfg, seed=0).run()
    exact = 10 * np.exp(-0.5 * result.times)
    assert np.max(np.abs(result.series("A") / exact - 1)) < 5e-7
    assert result.metadata["solver_statistics"]["integrator_restarts"] <= 4
