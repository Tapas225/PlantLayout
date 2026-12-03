"""Collect E3 sensitivity runs into one table.

Usage: python -m src.e3_summary results/baseline results/e3_*
Writes results/e3_summary.csv and prints a markdown table.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def summarize(run_dir: Path) -> list[dict[str, object]]:
    records = pd.read_csv(run_dir / "records.csv")
    capacity = pd.read_csv(run_dir / "capacity.csv").set_index("geometry")
    variant_file = run_dir / "variant.txt"
    name = variant_file.read_text(encoding="utf-8").split(":")[0] if variant_file.exists() else "baseline"
    rows = []
    main = records[records.experiment == "capacity_N"]
    for geometry, frame in main.groupby("geometry", sort=False):
        sa = frame[frame.method == "greedy_sa"]
        greedy = frame[frame.method == "greedy_constrained"]
        rows.append({
            "variant": name,
            "geometry": geometry,
            "capacity_N": int(capacity.loc[geometry, "capacity_N"]),
            "median_E_greedy": float(greedy.energy.median()),
            "median_E_sa": float(sa.energy.median()),
            "median_I": float(sa.improvement.median()),
            "share_improved": float(np.mean(sa.energy < sa.start_energy - 1e-12)),
            "grouping_sa": float(sa.grouping.median()),
            "height_sa": float(sa.height_structure.median()),
            "flowering_sa": float(sa.local_flowering.median()),
            "structural_sa": float(sa.structural_plants.median()),
            "violations": int(frame.hard_violations.sum()),
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    dirs = [Path(a) for a in (argv if argv is not None else sys.argv[1:])]
    table = pd.DataFrame([row for d in dirs if (d / "records.csv").exists() for row in summarize(d)])
    out = ROOT / "results" / "e3_summary.csv"
    table.to_csv(out, index=False)
    print(table.to_markdown(index=False, floatfmt=".4g"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
