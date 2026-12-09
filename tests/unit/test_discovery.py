"""Discovery basics: observables, sweeps, condition comparisons, sensitivity."""

import math

import numpy as np
import pytest

from vitalis.application.experiments import (
    ExperimentCondition,
    ExperimentDefinition,
    run_experiment,
)
from vitalis.discovery.comparisons import compare_conditions, mean_trajectory
from vitalis.discovery.metrics import Observable
from vitalis.discovery.sensitivity import local_sensitivity, model_parameters
from vitalis.discovery.sweeps import make_sweep, sweep_values
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

K, A0, T = 0.5, 10.0, 4.0
ODE = SolverConfiguration(kind=SolverKind.ODE, t_end=T, observation_interval=0.001)


@pytest.fixture
def decay(reaction_model):  # type: ignore[no-untyped-def]
    return reaction_model({"A": Q(A0, "uM")}, [("decay", [("A", 1)], [], Q(K, "1/s"))])


def test_observable_parsing() -> None:
    assert str(Observable.parse("final:P")) == "final:P"
    assert str(Observable.parse(" time_to(0.9):ES ")) == "time_to(0.9):ES"
    assert Observable.parse("time_to:P").fraction == 0.5
    for bad in ("final P", "median:P", "max(2):P", "time_to(2):P"):
        with pytest.raises(ValueError):
            Observable.parse(bad)


@pytest.mark.scientific
def test_observables_match_analytical_decay(decay, registry) -> None:  # type: ignore[no-untyped-def]
    result = Simulation(compile_model(decay, registry, Representation.CONCENTRATION), ODE).run()
    a_t = A0 * math.exp(-K * T)
    ev = {
        s: Observable.parse(s).evaluate(result)
        for s in ("final:A", "max:A", "min:A", "auc:A", "mean:A", "time_to(0.5):A")
    }
    assert ev["final:A"] == pytest.approx(a_t, rel=1e-6)
    assert ev["max:A"] == pytest.approx(A0) and ev["min:A"] == pytest.approx(a_t, rel=1e-6)
    auc = A0 / K * (1 - math.exp(-K * T))
    assert ev["auc:A"] == pytest.approx(auc, rel=1e-6)
    assert ev["mean:A"] == pytest.approx(auc / T, rel=1e-6)
    t_half = -math.log((1 + math.exp(-K * T)) / 2) / K  # halfway between A0 and A(T)
    assert ev["time_to(0.5):A"] == pytest.approx(t_half, rel=1e-5)
    assert Observable.parse("auc:A").unit(result) == "uM*s"


@pytest.mark.scientific
def test_normalized_sensitivity_of_first_order_decay(decay, registry) -> None:  # type: ignore[no-untyped-def]
    # A(T) = A0 exp(-kT)  =>  d ln A(T) / d ln k = -kT  (exactly);  d AUC/AUC analytic
    report = local_sensitivity(
        decay, registry, Representation.CONCENTRATION, ODE, ["final:A", "auc:A"]
    )
    (final,) = report.ranked("final:A")
    assert final.parameter == "decay.k"
    assert final.normalized == pytest.approx(-K * T, rel=1e-5)
    assert final.absolute == pytest.approx(-T * A0 * math.exp(-K * T), rel=1e-5)
    e = math.exp(-K * T)
    expected_auc = -1 + K * T * e / (1 - e)
    (auc,) = report.ranked("auc:A")
    assert auc.normalized == pytest.approx(expected_auc, rel=1e-4)
    with pytest.raises(KeyError):
        local_sensitivity(
            decay, registry, Representation.CONCENTRATION, ODE, ["final:A"], parameters=["nope.k"]
        )


def test_model_parameters_lists_binding_parameters(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    assert set(model_parameters(enzyme_model)) == {"binding.k", "unbinding.k", "catalysis.k"}


def test_sweep_values() -> None:
    assert sweep_values(1, 3, 3) == [1.0, 2.0, 3.0]
    assert sweep_values(1, 100, 3, log=True) == pytest.approx([1, 10, 100])
    with pytest.raises(ValueError):
        sweep_values(0, 1, 3, log=True)


def test_make_sweep_is_full_factorial_branch(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    base = ExperimentDefinition.for_model(
        enzyme_model,
        name="base",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=1, observation_interval=1),
        base_seed=1,
    )
    sweep = make_sweep(
        base,
        "sweep",
        {
            "catalysis.k": [Q(v, "1/s") for v in sweep_values(5, 20, 3)],
            "S": [Q(10, "uM"), Q(100, "uM")],
        },
    )
    assert len(sweep.treatments) == 6 and sweep.parent_experiment_id == base.id
    assert len({t.name for t in sweep.treatments}) == 6
    t0 = sweep.treatments[0]
    assert "catalysis.k" in t0.parameter_overrides and "S" in t0.initial_overrides
    with pytest.raises(ValueError):
        make_sweep(base, "empty", {})


@pytest.mark.scientific
def test_compare_conditions_detects_rate_change(registry) -> None:  # type: ignore[no-untyped-def]
    from vitalis.biology.molecular.examples import build_birth_death_model

    model = build_birth_death_model()
    exp = ExperimentDefinition.for_model(
        model,
        name="noise",
        representation=Representation.COUNT,
        solver=SolverConfiguration(
            kind=SolverKind.STOCHASTIC_SSA, t_end=60, observation_interval=1
        ),
        treatments=(
            ExperimentCondition(
                name="double birth", parameter_overrides={"transcription.k": Q(2, "1/s")}
            ),
        ),
        replicates=8,
        base_seed=5,
    )
    outcomes = run_experiment(exp, model, registry)
    var = outcomes[0].result.variables[0].name
    cmp = compare_conditions(outcomes, f"mean:{var}")
    control, treated = cmp.conditions
    assert control.condition == "control" and control.n == 8
    assert treated.difference_vs_control == pytest.approx(treated.mean - control.mean)
    assert treated.mean / control.mean == pytest.approx(2.0, rel=0.25)  # steady state k/g
    assert treated.p_value is not None and treated.p_value < 0.01
    assert "control" in cmp.table()

    t, mean, sd = mean_trajectory([o.result for o in outcomes[:8]], var)
    assert t.shape == mean.shape == sd.shape and np.all(sd >= 0)
