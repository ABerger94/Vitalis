"""Discrete events and interventions: scheduling, units, conservation bookkeeping."""

import numpy as np
import pytest
from pydantic import ValidationError

from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.events import (
    EventQueue,
    Intervention,
    InterventionOperation,
    ScheduledEvent,
    apply_event,
    compile_interventions,
)
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

ODE = SolverConfiguration(kind=SolverKind.ODE, t_end=20, observation_interval=1)
SSA = SolverConfiguration(kind=SolverKind.STOCHASTIC_SSA, t_end=20, observation_interval=1)


def iv(op: str, target: str, value: Q, at: float) -> Intervention:  # type: ignore[valid-type]
    return Intervention(
        time=Q(at, "s"), target=target, operation=InterventionOperation(op), value=value
    )


def test_intervention_validation() -> None:
    with pytest.raises(ValidationError):
        Intervention(time=Q(1, "uM"), target="S", operation="add", value=Q(1, "uM"))
    with pytest.raises(ValidationError):
        Intervention(time=Q(1, "s"), target="S", operation="multiply", value=Q(2, "uM"))
    assert "add" in iv("add", "S", Q(5, "uM"), 3).describe()


def test_event_queue_orders_by_time_priority_and_sequence() -> None:
    q = EventQueue()
    for t, p, s in [(2.0, 0, 0), (1.0, 1, 1), (1.0, 0, 2), (1.0, 0, 3)]:
        q.push(ScheduledEvent(time=t, priority=p, sequence=s, kind="intervention"))
    assert q.times_in(0.0, 1.5) == [1.0]
    due = q.pop_due(1.0, 1e-12)
    assert [(e.priority, e.sequence) for e in due] == [(0, 2), (0, 3), (1, 1)]
    assert len(q) == 1 and q.pending()[0].time == 2.0
    restored = ScheduledEvent.from_dict(due[0].to_dict())
    assert restored == due[0]


def test_compile_interventions_converts_units_and_reports_errors(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    report, events = compile_interventions(
        compiled,
        [
            iv("add", "S", Q(50, "nM"), 1),
            iv("add", "nonexistent", Q(1, "uM"), 1),
            iv("add", "S", Q(1, "s"), 1),
            iv("set", "S", Q(-1, "uM"), 1),
        ],
    )
    assert report.codes() >= {
        "intervention.unknown_target",
        "units.incompatible",
        "intervention.negative",
    }
    assert events[0].payload["value_si"] == pytest.approx(50e-9 * 1e3)  # mol/m^3


def test_count_representation_rules(registry) -> None:  # type: ignore[no-untyped-def]
    from vitalis.biology.molecular.examples import build_birth_death_model

    compiled = compile_model(build_birth_death_model(), registry, Representation.COUNT)
    name = compiled.variables[0].name
    report, _ = compile_interventions(
        compiled,
        [iv("multiply", name, Q(0.5, "1"), 1), iv("add", name, Q(2.5, "molecule"), 1)],
    )
    assert report.codes() >= {"intervention.unsupported", "intervention.non_integer_count"}
    report, events = compile_interventions(compiled, [iv("add", name, Q(5, "molecule"), 1)])
    assert report.is_valid and events[0].payload["value_si"] == 5


def test_apply_event_clips_and_logs() -> None:
    ev = ScheduledEvent(
        time=1.0,
        priority=0,
        sequence=0,
        kind="intervention",
        payload={
            "index": 0,
            "variable": "X",
            "operation": "add",
            "value_si": -5.0,
            "description": "remove",
        },
    )
    y, entry = apply_event(np.array([2.0, 1.0]), ev)
    assert y[0] == 0.0 and entry["clipped_to_zero"] and entry["before_si"] == 2.0


@pytest.mark.scientific
def test_bolus_respects_conservation_and_changes_outcome(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    base = Simulation(compiled, ODE, seed=0).run()
    bolus = Simulation(
        compiled, ODE, seed=0, interventions=(iv("add", "S", Q(100, "uM"), 5.5),)
    ).run()
    # The bolus is not an observation time but splits the integration there.
    assert bolus.status is SimulationStatus.COMPLETED, bolus.validation
    assert len(bolus.metadata["events"]) == 1
    i = int(np.searchsorted(bolus.times, 5.0))
    # identical before the bolus up to integration round-off (the event splits the span)
    np.testing.assert_allclose(bolus.values[: i + 1], base.values[: i + 1], rtol=1e-6, atol=1e-9)
    total = bolus.series("S") + bolus.series("ES") + bolus.series("P")
    assert total[-1] == pytest.approx(200.0, rel=1e-6)  # S0 + bolus, in uM
    assert bolus.final("P") > base.final("P")


def test_event_at_observation_time_shows_post_event_state(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    res = Simulation(compiled, ODE, seed=0, interventions=(iv("set", "E", Q(0, "uM"), 0),)).run()
    assert res.series("E")[0] == 0.0
    res = Simulation(compiled, ODE, seed=0, interventions=(iv("set", "P", Q(7, "uM"), 4),)).run()
    assert res.series("P")[4] == pytest.approx(7.0)


def test_ssa_intervention_is_deterministic(registry) -> None:  # type: ignore[no-untyped-def]
    from vitalis.biology.molecular.examples import build_birth_death_model

    compiled = compile_model(build_birth_death_model(), registry, Representation.COUNT)
    name = compiled.variables[0].name
    ivs = (iv("add", name, Q(100, "molecule"), 10),)
    a = Simulation(compiled, SSA, seed=3, interventions=ivs).run()
    b = Simulation(compiled, SSA, seed=3, interventions=ivs).run()
    assert a.status is SimulationStatus.COMPLETED
    assert a.data_hash() == b.data_hash()
    assert a.series(name)[10] >= 100
