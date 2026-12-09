import json

import numpy as np
import pytest
from pydantic import ValidationError

from vitalis.domain.identifiers import new_id
from vitalis.domain.representation import Representation
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import (
    SEGMENT_OBSERVATIONS,
    CancellationToken,
    Simulation,
    validate_final_state,
)
from vitalis.simulation.lifecycle import InvalidTransitionError, Lifecycle, SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind
from vitalis.simulation.state import SimulationState

S = SimulationStatus


def test_lifecycle_transitions() -> None:
    lc = Lifecycle()
    for s in (S.VALIDATING, S.INITIALIZING, S.RUNNING, S.PAUSED, S.RUNNING, S.COMPLETED):
        lc.transition(s)
    assert lc.is_terminal
    with pytest.raises(InvalidTransitionError):
        lc.transition(S.RUNNING)
    with pytest.raises(InvalidTransitionError):
        Lifecycle().transition(S.COMPLETED)  # cannot complete without running
    assert lc.history[0][0] is S.CREATED


def test_solver_configuration() -> None:
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=1.0, observation_interval=0.3)
    assert np.allclose(cfg.observation_times(), [0, 0.3, 0.6, 0.9, 1.0])
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=1.0, observation_interval=0.25)
    assert np.allclose(cfg.observation_times(), [0, 0.25, 0.5, 0.75, 1.0])
    with pytest.raises(ValidationError):
        SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1, time_unit="uM")
    with pytest.raises(ValidationError):
        SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=2)
    with pytest.raises(ValidationError):
        cfg.t_end = 5  # type: ignore[misc]


def test_state_round_trip_preserves_rng_state() -> None:
    rng = np.random.Generator(np.random.PCG64(123))
    state = SimulationState(new_id(), 1.5, {"a": 1.0}, random_state=rng.bit_generator.state)
    restored = SimulationState.from_dict(json.loads(json.dumps(state.to_dict())))
    rng2 = np.random.Generator(np.random.PCG64(0))
    rng2.bit_generator.state = restored.random_state
    assert rng.random() == rng2.random()
    assert restored.entity_states == {"a": 1.0}


def test_solver_rejects_wrong_representation(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=1, observation_interval=1)
    result = Simulation(compiled, cfg, seed=1).run()
    assert result.status is S.FAILED
    assert "solver.representation" in result.validation.codes()


def test_cancellation_and_progress(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    # 3000 observations = 3 integration segments of SEGMENT_OBSERVATIONS each
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=30, observation_interval=0.01)
    token = CancellationToken()
    seen: list[float] = []

    def progress(fraction: float) -> None:
        seen.append(fraction)
        if fraction >= 0.5:
            token.cancel()

    result = Simulation(compiled, cfg, seed=1).run(cancel=token, progress=progress)
    assert result.status is S.CANCELLED
    # the interrupted segment is discarded: observations end at a segment boundary
    assert len(result.times) == 1 + SEGMENT_OBSERVATIONS * ((len(result.times) - 1) // 1000)
    assert result.times[-1] == pytest.approx(10.0)
    assert seen == sorted(seen) and 0 < seen[-1] < 1
    full = Simulation(compiled, cfg, seed=1).run()
    assert np.array_equal(full.values[: len(result.times)], result.values)


def test_unseeded_runs_record_their_seed(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1)
    sim = Simulation(compiled, cfg)
    assert isinstance(sim.seed, int) and 0 <= sim.seed < 2**63


def test_final_state_validation_detects_violations(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    y0 = compiled.y0
    good = np.vstack([y0, y0])
    assert validate_final_state(compiled, good).is_valid
    leaked = np.vstack([y0, y0 * 0.5])
    assert "result.conservation_violated" in validate_final_state(compiled, leaked).codes()
    negative = np.vstack([y0, y0 - 1.0])
    assert "result.negative_state" in validate_final_state(compiled, negative).codes()
    assert (
        "result.non_finite" in validate_final_state(compiled, np.vstack([y0, y0 * np.nan])).codes()
    )


def test_result_accessors(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=2, observation_interval=1)
    result = Simulation(compiled, cfg, seed=1).run()
    assert result.unit_of("S") == "uM"
    assert result.series("S")[0] == pytest.approx(100)
    assert [row["variable"] for row in result.summary()] == ["E", "ES", "P", "S"]
    with pytest.raises(KeyError):
        result.series("nope")
