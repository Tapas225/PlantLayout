"""One command to check that everything works on this computer.

    python -m src.selfcheck            # about 3-5 minutes
    python -m src.selfcheck --fast     # skip the slower tools (about 1-2 minutes)

It checks the Python version and packages, runs all automatic tests, and
then runs every tool once on small settings, in a scratch folder
(results/_selfcheck/, deleted again unless --keep). At the end it prints
PASS or FAIL for each step. Your real results are not touched.
"""

from __future__ import annotations

import argparse
import importlib
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = ("numpy", "scipy", "pandas", "matplotlib", "tabulate", "pytest")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fast", action="store_true", help="skip the slower tools")
    parser.add_argument("--keep", action="store_true", help="keep results/_selfcheck/ afterwards")
    args = parser.parse_args(argv)

    results: list[tuple[str, str, float, str]] = []
    print("PlantLayout self-check\n", flush=True)

    # 1. Python and packages
    ok = sys.version_info >= (3, 11)
    results.append(("Python 3.11 or newer", "PASS" if ok else "FAIL", 0.0, sys.version.split()[0]))
    missing = []
    versions = []
    for name in REQUIRED:
        try:
            module = importlib.import_module(name)
            versions.append(f"{name} {getattr(module, '__version__', '?')}")
        except ImportError:
            missing.append(name)
    results.append(("Required packages", "FAIL" if missing else "PASS", 0.0,
                    ("missing: " + ", ".join(missing) + " -> pip install -r requirements.txt") if missing
                    else ", ".join(versions)))
    try:
        import ortools  # noqa: F401
        has_cp = True
        results.append(("Optional: ortools (constraint programming)", "PASS", 0.0, ortools.__version__))
    except ImportError:
        has_cp = False
        results.append(("Optional: ortools (constraint programming)", "SKIP", 0.0,
                        "not installed: pip install -r requirements-optional.txt (only needed for E6)"))
    if not ok or missing:
        return _report(results)

    scratch = ROOT / "results" / "_selfcheck"
    shutil.rmtree(scratch, ignore_errors=True)
    scratch.mkdir(parents=True)
    quick = scratch / "quick"
    py = [sys.executable, "-m"]

    steps = [
        ("Automatic tests (pytest)", py + ["pytest", "-q", "-p", "no:cacheprovider"], False),
        ("Main pipeline, quick (src.run --quick)", py + ["src.run", "--quick", "--out", str(quick)], False),
        ("Report figures (src.report_figures)", py + ["src.report_figures", "--run", str(quick), "--out",
                                                      str(scratch / "figures"), "--skip-capacity"], False),
        ("Plan viewer (src.make_viewer)", py + ["src.make_viewer", "--run", str(quick), "--out",
                                                str(scratch / "viewer.html"), "--seeds", "2"]
         + (["--cp", "--cp-time-limit", "20"] if has_cp and not args.fast else []), False),
        ("Alternative plans (src.alternatives)", py + ["src.alternatives", "--run", str(quick), "--steps", "2000",
                                                      "--out", str(scratch / "alternatives")], False),
        ("Variant run: spacing tolerance", py + ["src.run", "--quick", "--variant", "spacing_tolerance", "--out",
                                                 str(scratch / "tolerance")], True),
        ("Variant run: spread rule", py + ["src.run", "--quick", "--variant", "spread", "--out",
                                           str(scratch / "spread")], True),
        ("LNS experiment, E4 (src.lns_experiment)", py + ["src.lns_experiment", "--baseline", str(quick),
                                                          "--seeds", "1", "--out", str(scratch / "lns")], True),
        ("Baselines, E5 (src.baseline_experiment)", py + ["src.baseline_experiment", "--baseline", str(quick),
                                                          "--seeds", "1", "--sa-iterations", "500", "--out",
                                                          str(scratch / "e5")], True),
        ("SA length pilot (src.sa_length_pilot)", py + ["src.sa_length_pilot", "--run", str(quick), "--seeds", "1",
                                                        "--lengths", "500", "1000", "--workers", "1", "--out",
                                                        str(scratch / "pilot")], True),
        ("Other plant list and beds (example_other)", py + ["src.run", "--config", "config/example_other.toml",
                                                            "--quick", "--out", str(scratch / "other")], True),
    ]
    if has_cp:
        steps.append(("Constraint programming, E6 (src.cp_experiment)",
                      py + ["src.cp_experiment", "--run", str(quick), "--beds", "1x1", "2x2", "--time-limit", "10",
                            "--out", str(scratch / "e6")], True))
    for name, command, slow in steps:
        if slow and args.fast:
            results.append((name, "SKIP", 0.0, "skipped with --fast"))
            continue
        print(f"... {name}", flush=True)
        start = time.perf_counter()
        run = subprocess.run(command, cwd=ROOT, capture_output=True, text=True)
        seconds = time.perf_counter() - start
        detail = ""
        if run.returncode == 0 and name.startswith("Automatic tests"):
            detail = (run.stdout.strip().splitlines() or [""])[-1]
        if run.returncode != 0:
            tail = (run.stderr or run.stdout).strip().splitlines()[-6:]
            detail = " | ".join(tail)
        results.append((name, "PASS" if run.returncode == 0 else "FAIL", seconds, detail))

    # violations in the quick run
    try:
        import pandas as pd

        records = pd.read_csv(quick / "records.csv")
        v = int(records.hard_violations.fillna(0).sum())
        results.append(("Hard-rule violations in the quick run", "PASS" if v == 0 else "FAIL", 0.0, f"{v} violations"))
    except Exception as error:  # noqa: BLE001
        results.append(("Hard-rule violations in the quick run", "FAIL", 0.0, str(error)))

    if not args.keep:
        shutil.rmtree(scratch, ignore_errors=True)
    return _report(results)


def _report(results) -> int:
    print("\nResult")
    width = max(len(r[0]) for r in results)
    for name, status, seconds, detail in results:
        time_text = f"{seconds:6.1f} s" if seconds else "        "
        print(f"  {status:4}  {name:<{width}}  {time_text}  {detail}")
    failed = [r for r in results if r[1] == "FAIL"]
    print("\nAll checks passed." if not failed else f"\n{len(failed)} check(s) FAILED - see the lines above.")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
