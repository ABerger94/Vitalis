"""Download SBML Test Suite semantic cases and score the VITALIS importer against them.

The test suite is LGPL-licensed, so its files are not committed to this repository; they
are downloaded into a local cache (default: ~/.cache/vitalis/sbml-test-suite).

    python scripts/sbml_test_suite.py fetch 1 1821      # download cases 00001-01821
    python scripts/sbml_test_suite.py score             # run every cached case
    python scripts/sbml_test_suite.py score --verbose   # with reasons per case

``tests/integration/test_sbml_conformance.py`` runs the cached cases when present and
requires zero ``fail`` outcomes.
"""

from __future__ import annotations

import argparse
import collections
import os
import sys
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://raw.githubusercontent.com/sbmlteam/sbml-test-suite/release/cases/semantic"
DEFAULT_CACHE = Path(
    os.environ.get("VITALIS_SBML_SUITE", Path.home() / ".cache" / "vitalis" / "sbml-test-suite")
)
LEVELS = ("l3v2", "l3v1", "l2v4")


def _get(url: str) -> bytes | None:
    try:
        with urllib.request.urlopen(url, timeout=30) as resp:
            return bytes(resp.read())
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return None
        raise


def fetch_case(n: int, cache: Path) -> str:
    name = f"{n:05d}"
    d = cache / name
    if (d / f"{name}-results.csv").exists():
        return "cached"
    files: dict[str, bytes] = {}
    for suffix in ("settings.txt", "results.csv"):
        data = _get(f"{BASE}/{name}/{name}-{suffix}")
        if data is None:
            return "missing"
        files[f"{name}-{suffix}"] = data
    for lv in LEVELS:
        data = _get(f"{BASE}/{name}/{name}-sbml-{lv}.xml")
        if data is not None:
            files[f"{name}-sbml-{lv}.xml"] = data
            break
    else:
        return "no sbml"
    d.mkdir(parents=True, exist_ok=True)
    for fname, data in files.items():
        (d / fname).write_bytes(data)
    return "fetched"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("first", type=int)
    f.add_argument("last", type=int)
    s = sub.add_parser("score")
    s.add_argument("--verbose", "-v", action="store_true")
    args = ap.parse_args(argv)
    cache: Path = args.cache

    if args.cmd == "fetch":
        cache.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(max_workers=16) as pool:
            statuses = list(
                pool.map(lambda n: fetch_case(n, cache), range(args.first, args.last + 1))
            )
        print(dict(collections.Counter(statuses)), "->", cache)
        return 0

    from vitalis.interop.sbml.conformance import run_suite

    outcomes = run_suite(cache)
    counts = collections.Counter(o.outcome for o in outcomes)
    reasons: collections.Counter[str] = collections.Counter()
    for o in outcomes:
        if o.outcome == "rejected":
            for r in o.reasons:
                reasons[r.split(":", 1)[0].split("[")[0].strip()] += 1
        if args.verbose or o.outcome == "fail":
            print(o.case, o.outcome, *o.reasons[:3], sep="\n    ")
    print(f"\n{len(outcomes)} cases: {dict(counts)}")
    print("rejections by reason:")
    for reason, n in reasons.most_common():
        print(f"  {n:5d}  {reason}")
    return 1 if counts.get("fail") else 0


if __name__ == "__main__":
    sys.exit(main())
