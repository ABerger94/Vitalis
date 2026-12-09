"""SBML Test Suite conformance: every case is passed or explicitly rejected, never failed.

The suite is LGPL-licensed and not vendored. Fetch cases into a cache first:

    python scripts/sbml_test_suite.py fetch 1 1821

The test runs over the cache at ``$VITALIS_SBML_SUITE`` (default
``~/.cache/vitalis/sbml-test-suite``) and is skipped when it is absent.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

pytest.importorskip("libsbml")

from vitalis.interop.sbml.conformance import run_suite

CACHE = Path(
    os.environ.get("VITALIS_SBML_SUITE", Path.home() / ".cache" / "vitalis" / "sbml-test-suite")
)


@pytest.mark.skipif(not CACHE.is_dir(), reason=f"SBML Test Suite cache not found at {CACHE}")
def test_no_case_imports_and_then_disagrees() -> None:
    outcomes = run_suite(CACHE)
    assert outcomes, "the cache holds no cases"
    failures = [f"{o.case}: {'; '.join(o.reasons)}" for o in outcomes if o.outcome == "fail"]
    assert not failures, "\n".join(failures)
    rejected = [o for o in outcomes if o.outcome == "rejected"]
    assert all(o.reasons for o in rejected), "every rejection must say why"
