"""The vectorized flux kernel is bitwise identical to per-mechanism evaluation."""

import numpy as np
import pytest

from vitalis.domain.representation import Representation
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.kernels import SPARSE_THRESHOLD


def _network():  # type: ignore[no-untyped-def]
    import importlib.util
    import pathlib

    path = pathlib.Path(__file__).parents[2] / "scripts" / "benchmarks" / "simulation_baseline.py"
    spec = importlib.util.spec_from_file_location("simulation_baseline", path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.random_network


@pytest.mark.parametrize("n", [10, SPARSE_THRESHOLD + 50])
@pytest.mark.parametrize("rep", [Representation.CONCENTRATION, Representation.COUNT])
def test_kernel_matches_reference(registry, n, rep) -> None:  # type: ignore[no-untyped-def]
    random_network = _network()
    model = random_network(n, counts=rep is Representation.COUNT, seed=n)
    compiled = compile_model(model, registry, rep)
    rng = np.random.default_rng(0)
    for _ in range(5):
        y = compiled.y0 * rng.uniform(0.1, 2.0, size=compiled.y0.shape)
        if rep is Representation.COUNT:
            y = np.floor(y)
        assert np.array_equal(compiled.fluxes(y), compiled.reference_fluxes(y))
    if rep is Representation.COUNT:
        y = np.floor(compiled.y0)
        assert np.all(compiled.propensities(y) >= 0)


def test_enzyme_kernel_matches_reference(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    compiled = compile_model(enzyme_model, registry, Representation.CONCENTRATION)
    assert np.array_equal(compiled.fluxes(compiled.y0), compiled.reference_fluxes(compiled.y0))
