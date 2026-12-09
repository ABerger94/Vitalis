"""Checkpoint/resume is bitwise identical; pause and cancel follow the lifecycle."""

import threading

import numpy as np
import pytest

from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.checkpoints import Checkpoint, decode_array, encode_array
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import RunControl, Simulation
from vitalis.simulation.events import Intervention
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

S = SimulationStatus
BOLUS = (Intervention(time=Q(12.5, "s"), target="S", operation="add", value=Q(20, "uM")),)


def test_array_encoding_roundtrip() -> None:
    a = np.array([[0.1, np.pi], [1e-300, -0.0]])
    b = decode_array(encode_array(a))
    assert b.tobytes() == a.tobytes() and b.shape == a.shape


def _interrupted(compiled, cfg, seed, tmp_path, interventions=(), stop_at=0.5):  # type: ignore[no-untyped-def]
    control = RunControl()
    saved: list[Checkpoint] = []
    sim = Simulation(compiled, cfg, seed=seed, interventions=interventions)

    def progress(fraction: float) -> None:
        if fraction >= stop_at:
            control.cancel()

    def keep(ck: Checkpoint) -> None:
        path = tmp_path / "ck.json"
        ck.save(path)
        saved.append(Checkpoint.load(path))  # through disk, as in real use

    partial = sim.run(control=control, progress=progress, checkpoint_every=3, on_checkpoint=keep)
    assert partial.status is S.CANCELLED and saved
    return saved[-1]


@pytest.mark.parametrize(
    ("kind", "rep", "interventions"),
    [
        (SolverKind.ODE, Representation.CONCENTRATION, ()),
        (SolverKind.ODE, Representation.CONCENTRATION, BOLUS),
        (SolverKind.STOCHASTIC_SSA, Representation.COUNT, ()),
    ],
)
def test_resume_is_bitwise_identical(
    enzyme_model, registry, tmp_path, kind, rep, interventions
) -> None:  # type: ignore[no-untyped-def]
    if rep is Representation.COUNT:
        from vitalis.biology.molecular.examples import build_birth_death_model

        model = build_birth_death_model()
    else:
        model = enzyme_model
    compiled = compile_model(model, registry, rep)
    # 3000 observations = 3 integration segments; checkpoints at segment ends
    cfg = SolverConfiguration(kind=kind, t_end=30, observation_interval=0.01)
    reference = Simulation(compiled, cfg, seed=11, interventions=interventions).run()
    ck = _interrupted(compiled, cfg, 11, tmp_path, interventions)
    assert 0 < ck.state.simulation_time < 30
    resumed = Simulation(compiled, cfg, seed=11, interventions=interventions).run(resume=ck)
    assert resumed.status is S.COMPLETED
    assert resumed.metadata["resumed_from_s"] == ck.state.simulation_time
    assert np.array_equal(resumed.times, reference.times)
    assert resumed.data_hash() == reference.data_hash()
    assert len(resumed.metadata["events"]) == len(interventions)


def test_pause_and_resume_transitions(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=20, observation_interval=0.1)
    control = RunControl()
    sim = Simulation(compiled, cfg, seed=0)
    paused = threading.Event()

    def progress(fraction: float) -> None:
        if fraction >= 0.5 and not paused.is_set():
            control.pause()
            paused.set()
            threading.Timer(0.05, control.resume).start()

    result = sim.run(control=control, progress=progress)
    assert result.status is S.COMPLETED
    states = [h[0] for h in sim.lifecycle.history]
    assert S.PAUSED in states and states[states.index(S.PAUSED) + 1] is S.RUNNING
    assert result.data_hash() == Simulation(compiled, cfg, seed=0).run().data_hash()


def test_cancel_while_paused(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    cfg = SolverConfiguration(kind=SolverKind.ODE, t_end=20, observation_interval=1)
    control = RunControl()

    def progress(fraction: float) -> None:
        if fraction >= 0.5 and not control.paused:
            control.pause()
            threading.Timer(0.05, control.cancel).start()

    result = Simulation(compiled, cfg, seed=0).run(control=control, progress=progress)
    assert result.status is S.CANCELLED
