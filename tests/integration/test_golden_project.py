"""Compatibility with projects saved by earlier versions.

``tests/data/golden_project`` was written by an earlier version of VITALIS (see
scripts/make_golden_project.py) and is never regenerated casually. Every later version
must open it, verify its stored results against their recorded hashes, and reproduce
every run bit for bit. A failure here means a change altered numerical results or the
storage format for existing users; that needs a documented migration, not a new golden
project.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from vitalis.application.projects import Project
from vitalis.domain.provenance import numpy_simd_dispatch

pytestmark = pytest.mark.integration

GOLDEN = Path(__file__).resolve().parents[1] / "data" / "golden_project"
RECORDED_SIMD = json.loads((GOLDEN.parent / "golden_environment.json").read_text())[
    "numpy_simd_dispatch"
]
#: Allowed relative difference when NumPy dispatches to other SIMD kernels than the
#: recording machine (their exp/log/power differ in the last bit; measured ~1e-15 relative).
CROSS_SIMD_RTOL = 1e-9


@pytest.fixture
def golden(tmp_path: Path) -> Path:
    root = tmp_path / "golden"
    shutil.copytree(GOLDEN, root)  # reproduce() writes an audit entry: never touch the original
    return root


def test_golden_project_opens_and_its_results_verify(golden: Path) -> None:
    with Project.open(golden) as project:
        names = {e["name"] for e in project.list_experiments()}
        assert names == {"golden ODE", "golden SSA", "golden cells"}
        for row in project.list_models():
            model = project.load_model(row["id"], row["version"])
            assert model.content_hash() == row["content_hash"], row["name"]
        runs = project.list_runs()
        assert len(runs) == 6
        for record in runs:
            result = project.load_result(record.id)  # raises if the stored file was altered
            assert result.data_hash() == record.result_hash


def test_every_golden_run_reproduces_bit_for_bit(golden: Path) -> None:
    """Covers ODE, stochastic (SSA) and cell-population runs, the latter with Hill
    regulation, Hill bridges, passive transport, competing deaths and an intervention.

    Bit-for-bit only holds on the recording machine's SIMD targets: NumPy picks its
    vectorized kernels by CPU (e.g. AVX-512 or AVX2), and those differ in the last bit.
    Elsewhere every run must still agree to CROSS_SIMD_RTOL of its largest value.
    """
    if sys.platform != "linux":
        pytest.skip(
            "golden hashes were recorded on Linux x86-64; other platforms' math libraries "
            "may differ in the last bit (same-platform reproducibility is tested elsewhere)"
        )
    same_simd = numpy_simd_dispatch() == RECORDED_SIMD
    with Project.open(golden) as project:
        for record in project.list_runs():
            report = project.reproduce(record.id)
            if same_simd:
                assert report.reproduced, (record.condition, report.problems)
                assert report.max_abs_difference == 0.0
                continue
            assert report.problems in ([], [DIFFERS]), (record.condition, report.problems)
            assert report.max_abs_difference is not None, (record.condition, "shape changed")
            scale = float(np.max(np.abs(project.load_result(record.id).values)))
            assert report.max_abs_difference <= CROSS_SIMD_RTOL * scale, (
                record.condition,
                report.max_abs_difference,
                scale,
            )


DIFFERS = "re-executed observations differ from the recorded result"
