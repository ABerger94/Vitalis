"""Scientific benchmarks for the agent-based cell-population engine (MVP criteria 7-10).

Each test checks the engine against a result that is known exactly or statistically.
"""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest

from vitalis.biology.cellular.examples import (
    DEATH,
    DIVISION,
    GROWTH,
    PASSIVE,
    UPTAKE,
    build_resource_limited_population,
    cellular,
    hill_synthesis,
    mass_action,
    population_scaffold,
    species,
)
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.domain.validation import ModelValidationError
from vitalis.simulation.factory import compile_for, create_simulation
from vitalis.simulation.lifecycle import SimulationStatus
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration, SolverError, SolverKind

pytestmark = pytest.mark.scientific


def run(
    model: ModelDefinition,
    t_end: float,
    interval: float,
    seed: int = 1,
    overrides: dict[str, object] | None = None,
    **cfg: object,
) -> SimulationResult:
    compiled = compile_for(
        model,
        default_registry(),
        Representation.CELL_POPULATION,
        parameter_overrides=overrides or {},
    )
    config = SolverConfiguration(
        kind=SolverKind.AGENT_BASED,
        t_end=t_end,
        observation_interval=interval,
        time_unit="h",
        **cfg,
    )
    result = create_simulation(compiled, config, seed=seed).run()
    assert result.status is SimulationStatus.COMPLETED, result.validation
    return result


def growth_model(
    n0: int,
    v0: float,
    mu: float,
    *,
    threshold: float | None = None,
    cv: float = 0.0,
    hazard: float | None = None,
) -> ModelDefinition:
    model, pop, cell, _ = population_scaffold("growth", environment=None)
    volume = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(
        cellular(
            "growth", GROWTH, {"cell": volume}, mu_max=Q(mu, "1/h"), ks=Q(1, "mM"), cost=Q(0, "mM")
        )
    )
    if threshold is not None:
        model.add_binding(
            cellular(
                "division",
                DIVISION,
                {"cell": volume},
                volume_threshold=Q(threshold, "fL"),
                partition_cv=Q(cv, "1"),
            )
        )
    if hazard is not None:
        model.add_binding(cellular("death", DEATH, {"cell": volume}, hazard=Q(hazard, "1/h")))
    model.set_initial(pop.id, Q(n0, "cells"), "count")
    model.set_initial(cell.id, Q(v0, "fL"), "volume")
    return model


def test_cell_volume_grows_exponentially() -> None:
    """Criterion 7: each cell carries its own state; dV/dt = mu V gives V0 exp(mu t)."""
    res = run(growth_model(5, 40.0, 0.3), t_end=10, interval=0.5)
    expected = 5 * 40.0 * np.exp(0.3 * res.times)
    np.testing.assert_allclose(res.series("Cells.biomass"), expected, rtol=1e-6)
    np.testing.assert_array_equal(res.series("Cells.count"), 5)


def test_synchronous_division_doubles_the_population() -> None:
    """Criterion 8: with equal partition, cells divide exactly at V = threshold."""
    mu = math.log(2)  # 50 fL -> 100 fL in exactly one hour
    res = run(growth_model(8, 50.0, mu, threshold=100.0), t_end=3.5, interval=0.5)
    counts = res.series("Cells.count")
    expected = 8 * 2 ** np.floor(res.times + 1e-9)
    # the observation at an exact division time may record either side; skip those
    off_event = np.abs(res.times - np.round(res.times)) > 1e-9
    np.testing.assert_array_equal(counts[off_event], expected[off_event])
    np.testing.assert_allclose(res.final("Cells.biomass"), 8 * 50 * np.exp(mu * 3.5), rtol=1e-6)
    lineage = res.agents.lineage  # type: ignore[union-attr]
    divided = lineage["fate"] == "divided"
    ends = lineage["end_time"][divided]
    np.testing.assert_allclose(ends, np.round(ends), atol=1e-6)


def test_constant_hazard_gives_exponential_survival() -> None:
    """Criterion 8: P(alive at t) = exp(-h t); 2000 cells, binomial 4-sigma bound."""
    n0, h, t = 2000, 0.1, 10.0
    res = run(growth_model(n0, 50.0, 0.0, hazard=h), t_end=t, interval=1.0, seed=7)
    p = math.exp(-h * t)
    sd = math.sqrt(n0 * p * (1 - p))
    assert abs(res.final("Cells.count") - n0 * p) < 4 * sd
    assert res.final("Cells.deaths") == n0 - res.final("Cells.count")
    # mean lifetime of cells that died, compared with the truncated exponential mean
    lineage = res.agents.lineage  # type: ignore[union-attr]
    died = lineage["end_time"][lineage["fate"] == "died"]
    truncated_mean = 1 / h - t * p / (1 - p)
    assert abs(died.mean() - truncated_mean) < 4 * (1 / h) / math.sqrt(died.size)


def test_division_partition_noise_conserves_volume() -> None:
    res = run(growth_model(10, 50.0, 0.5, threshold=100.0, cv=0.2), t_end=6, interval=0.25)
    np.testing.assert_allclose(
        res.series("Cells.biomass"), 10 * 50.0 * np.exp(0.5 * res.times), rtol=1e-6
    )
    snap = res.agents.cells_at(6.0)  # type: ignore[union-attr]
    assert snap["Cell.volume"].std() > 1.0  # unequal daughters
    assert snap["Cell.volume"].max() < 100.0 + 1e-6


def uptake_model(glucose: float = 1.0) -> ModelDefinition:
    model, pop, cell, env = population_scaffold("uptake", environment_volume=Q(0.05, "nL"))
    assert env is not None
    out, inside = species(model, env, "Glucose"), species(model, cell, "Glucose_in")
    volume = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(
        cellular(
            "uptake",
            UPTAKE,
            {
                "external": [PortBinding(entity_id=out.id)],
                "internal": [PortBinding(entity_id=inside.id)],
            },
            vmax=Q(3, "mM/h"),
            km=Q(0.5, "mM"),
        )
    )
    model.add_binding(
        cellular(
            "growth",
            GROWTH,
            {"cell": volume, "substrate": [PortBinding(entity_id=inside.id)]},
            mu_max=Q(0.6, "1/h"),
            ks=Q(0.3, "mM"),
            cost=Q(2, "mM"),
        )
    )
    model.add_binding(
        cellular(
            "division",
            DIVISION,
            {"cell": volume},
            volume_threshold=Q(100, "fL"),
            partition_cv=Q(0.1, "1"),
        )
    )
    model.set_initial(pop.id, Q(20, "cells"), "count")
    model.set_initial(cell.id, Q(60, "fL"), "volume")
    model.set_initial(out.id, Q(glucose, "mM"))
    model.set_initial(inside.id, Q(0, "mM"))
    return model


def test_uptake_and_growth_conserve_substrate() -> None:
    """Medium + intracellular + incorporated substrate stays constant (no deaths)."""
    res = run(uptake_model(), t_end=12, interval=1.0)
    env_fl = 0.05e6  # 0.05 nL in fL
    total = []
    for t, out, biomass in zip(
        res.times, res.series("Glucose"), res.series("Cells.biomass"), strict=True
    ):
        cells = res.agents.cells_at(float(t))  # type: ignore[union-attr]
        inside = float(np.sum(cells["Glucose_in"] * cells["Cell.volume"]))
        total.append(out * env_fl + inside + 2.0 * biomass)
    np.testing.assert_allclose(total, total[0], rtol=1e-6)
    assert res.final("Glucose") < 0.5  # the medium is being depleted


def test_population_responds_to_resource_availability() -> None:
    """Criterion 9: more glucose in the medium supports a larger population."""
    poor = run(uptake_model(glucose=0.5), t_end=16, interval=1.0)
    rich = run(uptake_model(glucose=2.0), t_end=16, interval=1.0)
    assert rich.final("Cells.biomass") > 1.5 * poor.final("Cells.biomass")
    assert rich.final("Cells.count") > poor.final("Cells.count")


def test_molecular_parameter_changes_population_outcome_through_bridges() -> None:
    """Criterion 10: halving glycolysis lowers ATP, which (via the ATP -> growth bridge)
    slows growth; nothing else connects the molecular parameter to the population."""
    model = build_resource_limited_population()
    normal = run(model, t_end=8, interval=1.0)
    impaired = run(model, t_end=8, interval=1.0, overrides={"glycolysis.k": Q(0.2, "1/h")})
    assert impaired.final("ATP (mean)") < 0.6 * normal.final("ATP (mean)")
    assert impaired.final("Cells.biomass") < 0.8 * normal.final("Cells.biomass")
    bridges = normal.metadata["bridges"]
    assert {b["label"] for b in bridges} == {"ATP -> growth rate", "ATP -> death hazard"}
    assert all(b["validation_status"] == "artificial" for b in bridges)


def test_bridge_mapping_parameter_override() -> None:
    model = build_resource_limited_population()
    base = run(model, t_end=6, interval=1.0)
    slower = run(
        model, t_end=6, interval=1.0, overrides={"ATP -> growth rate.amplitude": Q(0.2, "1/h")}
    )
    assert slower.final("Cells.biomass") < base.final("Cells.biomass")


def test_same_seed_is_bitwise_reproducible_and_seeds_differ() -> None:
    model = uptake_model()
    a, b = run(model, 10, 0.5, seed=3), run(model, 10, 0.5, seed=3)
    c = run(model, 10, 0.5, seed=4)
    assert a.data_hash() == b.data_hash()
    assert a.data_hash() != c.data_hash()


def test_resume_from_checkpoint_is_bitwise() -> None:
    """Checkpoints fall on integration-segment boundaries (every 1000 observations), so
    the run needs several segments; division, death and partition noise all draw from
    the restored random state."""
    model = growth_model(10, 50.0, 0.5, threshold=100.0, cv=0.2, hazard=0.05)
    compiled = compile_for(model, default_registry(), Representation.CELL_POPULATION)
    config = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=6, observation_interval=0.002, time_unit="h"
    )
    full = create_simulation(compiled, config, seed=5).run()
    checkpoints = []
    first = create_simulation(compiled, config, seed=5)
    first.run(checkpoint_every=1000, on_checkpoint=checkpoints.append)
    assert len(checkpoints) >= 2
    middle = checkpoints[1]
    resumed = create_simulation(compiled, config, seed=5).run(resume=middle)
    assert resumed.status is SimulationStatus.COMPLETED
    np.testing.assert_array_equal(resumed.values, full.values)
    assert resumed.data_hash() == full.data_hash()


def test_competing_death_causes_split_by_hazard() -> None:
    """Two constant hazards: each death is caused by 'a' with probability ha/(ha+hb)."""
    model, pop, cell, _ = population_scaffold("competing", environment=None)
    volume = [PortBinding(entity_id=cell.id, variable="volume")]
    model.add_binding(cellular("a", DEATH, {"cell": volume}, hazard=Q(0.3, "1/h")))
    model.add_binding(cellular("b", DEATH, {"cell": volume}, hazard=Q(0.1, "1/h")))
    model.set_initial(pop.id, Q(1500, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    res = run(model, t_end=10, interval=1.0, seed=11)
    a, b = res.final("Cells.deaths (a)"), res.final("Cells.deaths (b)")
    total = res.final("Cells.deaths")
    assert a + b == total
    assert abs(total - 1500 * (1 - math.exp(-0.4 * 10))) < 4 * math.sqrt(1500 * 0.25)
    p = 0.75
    assert abs(a / total - p) < 4 * math.sqrt(p * (1 - p) / total)
    causes = res.agents.lineage["cause"]  # type: ignore[union-attr]
    assert int(np.sum(causes == "a")) == a


def test_snapshot_stride_keeps_first_and_last_observation() -> None:
    model = growth_model(5, 50.0, 0.4, threshold=100.0, cv=0.1)
    full = run(model, t_end=5, interval=0.5)
    sparse = run(model, t_end=5, interval=0.5, snapshot_every=4)
    assert sparse.data_hash() != full.data_hash()
    np.testing.assert_array_equal(sparse.values, full.values)  # dynamics are unchanged
    kept = np.unique(sparse.agents.snapshots["time"])  # type: ignore[union-attr]
    np.testing.assert_allclose(kept, [0.0, 2.0, 4.0, 5.0])


def test_gene_regulation_protects_population_from_toxin(
    record_property: Callable[[str, object], None],
) -> None:
    """Replicated toxin challenge distinguishes intact, induction-off and knockout cells.

    These conditions are not treated as paired: changing detoxification changes the
    event history (division/death), so identically numbered RNG streams do not provide
    a valid common-random-number coupling. Independent replicate groups and Welch
    confidence intervals are used for treatment contrasts instead.
    """
    from scipy.stats import t as student_t

    from vitalis.biology.cellular.examples import build_stress_response_population
    from vitalis.simulation.events import Intervention

    model = build_stress_response_population()
    shock = Intervention(time=Q(6, "h"), target="Toxin", operation="add", value=Q(2, "mM"))
    conditions = {
        "control": compile_for(model, default_registry(), Representation.CELL_POPULATION),
        "induction_off": compile_for(
            model,
            default_registry(),
            Representation.CELL_POPULATION,
            parameter_overrides={"stress response.vmax": Q(0, "mM/h")},
        ),
        "knockout": compile_for(
            model,
            default_registry(),
            Representation.CELL_POPULATION,
            parameter_overrides={
                "stress response.basal": Q(0, "mM/h"),
                "stress response.vmax": Q(0, "mM/h"),
            },
        ),
    }
    config = SolverConfiguration(
        kind=SolverKind.AGENT_BASED, t_end=12, observation_interval=1, time_unit="h"
    )
    replicates = 40
    metrics = ("Cells.count", "Cells.deaths (toxicity)", "Toxin", "ATP (mean)", "Detox (mean)")
    observations: dict[str, dict[str, list[float]]] = {
        name: {metric: [] for metric in metrics} for name in conditions
    }
    for arm_index, (condition, compiled) in enumerate(conditions.items()):
        for replicate in range(replicates):
            # Disjoint seed ranges make the groups independent rather than falsely paired.
            seed = 10_000 + arm_index * replicates + replicate
            result = create_simulation(
                compiled, config, seed=seed, interventions=(shock,)
            ).run()
            assert result.status is SimulationStatus.COMPLETED, result.validation
            for metric in metrics:
                observations[condition][metric].append(result.final(metric))

    def mean_ci(values: list[float]) -> tuple[float, float, float, float]:
        sample = np.asarray(values, dtype=float)
        mean = float(sample.mean())
        sd = float(sample.std(ddof=1))
        margin = float(student_t.ppf(0.975, sample.size - 1) * sd / math.sqrt(sample.size))
        return mean, sd, mean - margin, mean + margin

    def welch_difference_ci(
        first: list[float], second: list[float]
    ) -> tuple[float, float, float]:
        """95% CI for mean(first) - mean(second), without assuming equal variances."""
        a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
        va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
        se2 = va / a.size + vb / b.size
        difference = float(a.mean() - b.mean())
        if se2 == 0.0:
            # Both groups are constant: the observed difference has no estimated
            # sampling uncertainty, so its interval collapses to that difference.
            return difference, difference, difference
        degrees = se2**2 / (
            (va / a.size) ** 2 / (a.size - 1) + (vb / b.size) ** 2 / (b.size - 1)
        )
        margin = float(student_t.ppf(0.975, degrees) * math.sqrt(se2))
        return difference, difference - margin, difference + margin

    summaries = {
        condition: {metric: mean_ci(values) for metric, values in group.items()}
        for condition, group in observations.items()
    }
    # Every reported endpoint has a replicate mean, sample SD and two-sided 95% CI.
    for group in summaries.values():
        for mean, sd, lower, upper in group.values():
            assert all(math.isfinite(x) for x in (mean, sd, lower, upper))
            assert sd >= 0 and lower <= mean <= upper

    # Persist the replicate summaries and all treatment contrasts in JUnit XML
    # when the test runner is configured to emit it.
    for condition, group in summaries.items():
        record_property(
            f"toxin_response.{condition}",
            repr(
                {
                    metric: {
                        "mean": values[0],
                        "sd": values[1],
                        "ci95": (values[2], values[3]),
                    }
                    for metric, values in group.items()
                }
            ),
        )
    contrasts = {
        metric: welch_difference_ci(
            observations["control"][metric], observations["induction_off"][metric]
        )
        for metric in metrics
    }
    record_property("toxin_response.control_minus_induction_off_welch95", repr(contrasts))

    # Intact induction materially improves survival under the same toxin challenge.
    count_delta = contrasts["Cells.count"]
    assert count_delta[1] > 0
    toxicity_delta = contrasts["Cells.deaths (toxicity)"]
    assert toxicity_delta[2] < 0
    toxin_delta = contrasts["Toxin"]
    assert toxin_delta[2] < 0

    # Expression is strongly induced in the intact arm; induction-off retains basal
    # expression, while knockout removes both basal and induced synthesis.
    control_detox = observations["control"]["Detox (mean)"]
    basal_detox = observations["induction_off"]["Detox (mean)"]
    knockout_detox = observations["knockout"]["Detox (mean)"]
    assert mean_ci(control_detox)[0] > 20 * mean_ci(basal_detox)[0]
    assert 0 < mean_ci(basal_detox)[0] < 0.034
    assert np.all(np.asarray(knockout_detox) == 0.0)

    # ATP consumption is a trade-off of resistance, not a primary pass/fail endpoint:
    # retain its estimate and uncertainty for inspection without forcing an effect size.
    assert summaries["control"]["ATP (mean)"][0] < summaries["induction_off"]["ATP (mean)"][0]


def test_snapshots_of_an_extinct_population_are_empty() -> None:
    res = run(growth_model(20, 50.0, 0.0, hazard=2.0), t_end=10, interval=1.0, seed=1)
    assert res.final("Cells.count") == 0
    agents = res.agents
    assert agents is not None
    assert agents.nearest_snapshot_time(10.0) == 10.0
    assert agents.cells_at(10.0)["cell_id"].size == 0
    assert agents.cells_at(0.0)["cell_id"].size == 20



def test_zero_division_threshold_is_rejected_during_compilation() -> None:
    model = growth_model(5, 50.0, 0.3, threshold=0.0)
    with pytest.raises(ModelValidationError, match="volume_threshold.*strictly positive"):
        compile_for(model, default_registry(), Representation.CELL_POPULATION)


def test_zero_substrate_saturation_constant_is_rejected_during_compilation() -> None:
    model = uptake_model()
    with pytest.raises(ModelValidationError, match="ks.*strictly positive"):
        compile_for(
            model,
            default_registry(),
            Representation.CELL_POPULATION,
            parameter_overrides={"growth.ks": Q(0, "mM")},
        )


@pytest.mark.parametrize(
    ("invalid_value", "message"),
    [
        (-1.0, "negative value"),
        (float("nan"), "non-finite"),
        (float("inf"), "non-finite"),
    ],
)
def test_dynamic_bridge_outputs_must_respect_target_parameter_domain(
    invalid_value: float, message: str
) -> None:
    """A bridge that is valid at t=0 must not bypass target bounds later in a run."""
    model = build_resource_limited_population()
    compiled = compile_for(model, default_registry(), Representation.CELL_POPULATION)
    simulation = create_simulation(
        compiled,
        SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=0.1, time_unit="h"
        ),
        seed=1,
    )
    bridge = next(b for b in compiled.bridges if b.target_parameter == "mu_max")
    object.__setattr__(
        bridge, "mapping", lambda x: np.full(np.asarray(x).shape, invalid_value)
    )
    result = simulation.run()
    assert result.status is SimulationStatus.FAILED
    assert "invalid runtime parameter or bridge" in str(result.validation)
    assert message in str(result.validation)


def test_zero_uptake_saturation_constant_is_rejected_during_compilation() -> None:
    model = uptake_model()
    with pytest.raises(ModelValidationError, match="km.*strictly positive"):
        compile_for(
            model,
            default_registry(),
            Representation.CELL_POPULATION,
            parameter_overrides={"uptake.km": Q(0, "mM")},
        )


def test_non_finite_population_state_is_rejected_before_derivative_evaluation() -> None:
    model = compile_for(
        growth_model(1, 50.0, 0.2),
        default_registry(),
        Representation.CELL_POPULATION,
    )
    simulation = create_simulation(
        model,
        SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=0.1, time_unit="h"
        ),
        seed=1,
    )
    invalid_x = model.x0.reshape(1, -1).copy()
    invalid_x[0, 0] = np.nan
    with pytest.raises(SolverError, match="non-finite"):
        simulation._derivatives(invalid_x, model.env0)


def test_non_positive_cell_volume_is_rejected_during_derivative_evaluation() -> None:
    model = compile_for(
        growth_model(1, 50.0, 0.2),
        default_registry(),
        Representation.CELL_POPULATION,
    )
    simulation = create_simulation(
        model,
        SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=0.1, time_unit="h"
        ),
        seed=1,
    )
    invalid_x = model.x0.reshape(1, -1).copy()
    invalid_x[0, model.volume_index] = 0.0
    with pytest.raises(SolverError, match="volume"):
        simulation._derivatives(invalid_x, model.env0)


def test_final_population_validation_checks_hazard_state() -> None:
    from vitalis.simulation.agents.engine import Population

    model = compile_for(
        growth_model(1, 50.0, 0.2),
        default_registry(),
        Representation.CELL_POPULATION,
    )
    simulation = create_simulation(
        model,
        SolverConfiguration(
            kind=SolverKind.AGENT_BASED, t_end=1, observation_interval=0.1, time_unit="h"
        ),
        seed=1,
    )
    population = Population(
        X=model.x0.reshape(1, -1).copy(),
        ids=np.array([0]),
        H=np.array([float("nan")]),
        E=np.array([1.0]),
        env=model.env0.copy(),
        next_id=1,
    )
    report = simulation._validate_final(population)
    assert not report.is_valid


def test_michaelis_menten_uptake_matches_analytic_depletion_curve() -> None:
    """A fixed-volume population follows the integrated Michaelis-Menten law.

    For dS/dt = -alpha * Vmax * S/(Km + S), integration gives
    Km*ln(S0/S) + (S0-S) = alpha*Vmax*t.
    """
    model, pop, cell, env = population_scaffold(
        "mm_reference", environment_volume=Q(0.05, "nL")
    )
    assert env is not None
    external, internal = species(model, env, "Substrate"), species(model, cell, "Internal")
    model.add_binding(
        cellular(
            "uptake",
            UPTAKE,
            {
                "external": [PortBinding(entity_id=external.id)],
                "internal": [PortBinding(entity_id=internal.id)],
            },
            vmax=Q(3.0, "mM/h"),
            km=Q(0.5, "mM"),
        )
    )
    n_cells, cell_volume, initial = 10, 50.0, 1.0
    model.set_initial(pop.id, Q(n_cells, "cells"), "count")
    model.set_initial(cell.id, Q(cell_volume, "fL"), "volume")
    model.set_initial(external.id, Q(initial, "mM"))
    model.set_initial(internal.id, Q(0.0, "mM"))

    result = run(model, t_end=10.0, interval=0.5)
    external_series = result.series("Substrate")
    # 0.05 nL = 50,000 fL; uptake capacity scales with total cell volume.
    alpha = n_cells * cell_volume / 50_000.0
    integrated_rate = alpha * 3.0 * result.times
    lhs = 0.5 * np.log(initial / external_series) + (initial - external_series)
    np.testing.assert_allclose(lhs, integrated_rate, rtol=1e-6, atol=1e-9)
    assert np.all(np.diff(external_series) < 0)
    assert np.all(external_series > 0)


def test_passive_transport_matches_analytic_compartment_equilibration() -> None:
    """Two well-mixed compartments equilibrate exponentially while conserving amount."""
    model, pop, cell, env = population_scaffold(
        "passive_reference", environment_volume=Q(0.05, "nL")
    )
    assert env is not None
    external, internal = species(model, env, "Signal"), species(model, cell, "Signal_in")
    model.add_binding(
        cellular(
            "passive transport",
            PASSIVE,
            {
                "external": [PortBinding(entity_id=external.id)],
                "internal": [PortBinding(entity_id=internal.id)],
            },
            rate=Q(2.0, "1/h"),
        )
    )
    n_cells, cell_volume, external_0, internal_0 = 10, 50.0, 1.0, 0.0
    model.set_initial(pop.id, Q(n_cells, "cells"), "count")
    model.set_initial(cell.id, Q(cell_volume, "fL"), "volume")
    model.set_initial(external.id, Q(external_0, "mM"))
    model.set_initial(internal.id, Q(internal_0, "mM"))

    result = run(model, t_end=6.0, interval=0.1)
    env_volume_fl = 50_000.0
    alpha = n_cells * cell_volume / env_volume_fl
    equilibrium = (external_0 + alpha * internal_0) / (1.0 + alpha)
    difference = (external_0 - internal_0) * np.exp(-2.0 * (1.0 + alpha) * result.times)
    expected_external = equilibrium + alpha / (1.0 + alpha) * difference
    np.testing.assert_allclose(result.series("Signal"), expected_external, rtol=1e-6, atol=1e-9)
    np.testing.assert_allclose(result.final("Signal"), equilibrium, rtol=1e-5)


def test_first_order_mass_action_decay_matches_analytic_solution() -> None:
    """For A -> ∅ with rate k[A], concentration follows A0 * exp(-k*t)."""
    model, pop, cell, _ = population_scaffold("first_order_decay", environment=None)
    substrate = species(model, cell, "A")
    model.add_binding(mass_action("A degradation", [(substrate, 1)], [], Q(0.7, "1/h")))
    model.set_initial(pop.id, Q(1, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    initial, rate = 2.0, 0.7
    model.set_initial(substrate.id, Q(initial, "mM"))

    result = run(model, t_end=5.0, interval=0.1)
    expected = initial * np.exp(-rate * result.times)
    np.testing.assert_allclose(result.series("A (mean)"), expected, rtol=1e-6, atol=1e-10)
    assert np.all(result.series("A (mean)") > 0)
    assert np.all(np.diff(result.series("A (mean)")) < 0)


def test_second_order_mass_action_decay_matches_analytic_solution() -> None:
    """For 2A -> ∅ with rate k[A]^2, A = A0 / (1 + 2*k*A0*t)."""
    model, pop, cell, _ = population_scaffold("second_order_decay", environment=None)
    substrate = species(model, cell, "A")
    model.add_binding(mass_action("A dimerization sink", [(substrate, 2)], [], Q(0.2, "1/(mM*h)")))
    model.set_initial(pop.id, Q(1, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    initial, rate = 1.5, 0.2
    model.set_initial(substrate.id, Q(initial, "mM"))

    result = run(model, t_end=5.0, interval=0.1)
    expected = initial / (1.0 + 2.0 * rate * initial * result.times)
    np.testing.assert_allclose(result.series("A (mean)"), expected, rtol=1e-6, atol=1e-10)
    assert np.all(result.series("A (mean)") > 0)
    assert np.all(np.diff(result.series("A (mean)")) < 0)


@pytest.mark.parametrize("mode", ["activation", "repression"])
def test_hill_gene_regulation_matches_analytic_transient_trajectory(mode: str) -> None:
    """A first-order decaying regulator gives a closed-form transient Hill response.

    With n=1 and R(t)=R0*exp(-lambda*t), the integrated activation fraction is
    log((K+R0)/(K+R(t)))/lambda; repression is its complement over the interval.
    """
    model, pop, cell, _ = population_scaffold(f"hill_{mode}", environment=None)
    regulator = species(model, cell, "Regulator")
    product = species(model, cell, "Product")
    model.add_binding(
        mass_action("regulator degradation", [(regulator, 1)], [], Q(0.4, "1/h"))
    )
    model.add_binding(
        hill_synthesis(
            f"{mode} expression",
            mode,
            product=product,
            regulator=regulator,
            basal=Q(0.2, "mM/h"),
            vmax=Q(1.2, "mM/h"),
            K=Q(1.0, "mM"),
            n=Q(1.0, "1"),
        )
    )
    model.set_initial(pop.id, Q(1, "cells"), "count")
    model.set_initial(cell.id, Q(50, "fL"), "volume")
    regulator_0, product_0, decay, half = 2.0, 0.1, 0.4, 1.0
    model.set_initial(regulator.id, Q(regulator_0, "mM"))
    model.set_initial(product.id, Q(product_0, "mM"))

    result = run(model, t_end=5.0, interval=0.1)
    regulator_t = regulator_0 * np.exp(-decay * result.times)
    integrated_activation = np.log((half + regulator_0) / (half + regulator_t)) / decay
    regulated_integral = (
        integrated_activation if mode == "activation" else result.times - integrated_activation
    )
    expected = product_0 + 0.2 * result.times + 1.2 * regulated_integral
    np.testing.assert_allclose(
        result.series("Product (mean)"), expected, rtol=1e-6, atol=1e-9
    )
    np.testing.assert_allclose(
        result.series("Regulator (mean)"), regulator_t, rtol=1e-6, atol=1e-9
    )


def test_first_order_stochastic_decay_matches_binomial_ensemble() -> None:
    """Gillespie A -> ∅ matches the exact binomial survivor distribution.

    Each of N0 molecules independently survives to t with probability exp(-k*t),
    so the final count is Binomial(N0, exp(-k*t)). Replicate trajectories test both
    the ensemble mean and variance rather than one seed's realization.
    """
    n0, rate, t_end, replicates = 500, 0.6, 2.0, 100
    model = ModelDefinition("stochastic first-order decay")
    substrate = model.graph.add_entity(
        BiologicalEntity(entity_type=EntityType.METABOLITE, name="A")
    )
    model.add_binding(mass_action("A degradation", [(substrate, 1)], [], Q(rate, "1/h")))
    model.set_initial(substrate.id, Q(n0, "molecules"))

    compiled = compile_for(model, default_registry(), Representation.COUNT)
    config = SolverConfiguration(
        kind=SolverKind.STOCHASTIC_SSA,
        t_end=t_end,
        observation_interval=0.2,
        time_unit="h",
    )

    survivors = np.array(
        [
            create_simulation(compiled, config, seed=seed).run().final("A")
            for seed in range(replicates)
        ],
        dtype=float,
    )
    p = math.exp(-rate * t_end)
    expected_mean = n0 * p
    expected_variance = n0 * p * (1.0 - p)
    mean_se = math.sqrt(expected_variance / replicates)

    assert np.all((0 <= survivors) & (survivors <= n0))
    assert abs(float(survivors.mean()) - expected_mean) < 5.0 * mean_se
    # The sample variance of a binomial ensemble is noisy; this deliberately broad
    # tolerance is a guard against a materially mis-scaled propensity, not a precision fit.
    assert abs(float(survivors.var(ddof=1)) - expected_variance) < 0.55 * expected_variance

    replay_a = create_simulation(compiled, config, seed=2026).run()
    replay_b = create_simulation(compiled, config, seed=2026).run()
    other_seed = create_simulation(compiled, config, seed=2027).run()
    assert replay_a.data_hash() == replay_b.data_hash()
    assert replay_a.data_hash() != other_seed.data_hash()


def test_deterministic_decay_matches_stochastic_ensemble_mean() -> None:
    """The ODE concentration trajectory is the large-copy-number SSA ensemble limit.

    A 1 mM solution in a 10 aL reference volume contains
    1e-3 mol/L * 1e-17 L * Avogadro = about 6,022 molecules. The two representations
    therefore use matched initial conditions after converting concentration to count; the deterministic curve is compared with the
    replicated SSA mean using the exact binomial standard error at each observation.
    """
    n0, rate, t_end, replicates = 6022, 0.5, 4.0, 80

    def decay_model(initial, name: str) -> ModelDefinition:
        model = ModelDefinition(name)
        substrate = model.graph.add_entity(
            BiologicalEntity(entity_type=EntityType.METABOLITE, name="A")
        )
        model.add_binding(
            mass_action("A degradation", [(substrate, 1)], [], Q(rate, "1/h"))
        )
        model.set_initial(substrate.id, initial)
        return model

    registry = default_registry()
    deterministic = compile_for(
        decay_model(Q(1.0, "mM"), "deterministic decay"),
        registry,
        Representation.CONCENTRATION,
    )
    stochastic = compile_for(
        decay_model(Q(n0, "molecules"), "stochastic decay"),
        registry,
        Representation.COUNT,
    )
    ode_config = SolverConfiguration(
        kind=SolverKind.ODE, t_end=t_end, observation_interval=0.2, time_unit="h"
    )
    ssa_config = SolverConfiguration(
        kind=SolverKind.STOCHASTIC_SSA, t_end=t_end, observation_interval=0.2, time_unit="h"
    )
    ode_result = create_simulation(deterministic, ode_config, seed=1).run()
    assert ode_result.status is SimulationStatus.COMPLETED, ode_result.validation

    ensemble = np.stack(
        [
            create_simulation(stochastic, ssa_config, seed=seed).run().series("A")
            for seed in range(replicates)
        ]
    )
    expected = n0 * np.exp(-rate * ode_result.times)
    survival = np.exp(-rate * ode_result.times)
    expected_sd = np.sqrt(n0 * survival * (1.0 - survival))
    standard_error = expected_sd / math.sqrt(replicates)

    np.testing.assert_allclose(ode_result.times, np.arange(0.0, t_end + 0.1, 0.2))
    np.testing.assert_allclose(ode_result.series("A"), survival, rtol=1e-7)
    assert np.all(np.abs(ensemble.mean(axis=0) - expected) < 5.0 * standard_error + 1.0)
