"""Pilot run for the SA length (the proposal: parameters "will be tuned
using pilot runs").

For each bed and seed: one greedy plan, then SA from that same plan with
different numbers of iterations (temperature and cooling automatic, as in
the main runs). Reports the median gain over greedy, its bootstrap 95 %
interval and the runtime, so the length can be chosen where the curve
flattens.

    python -m src.sa_length_pilot --run results/baseline --seeds 5 --out results/pilot_sa_length
"""

from __future__ import annotations

import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from .analysis import bootstrap_median_ci
from .annealing import simulated_annealing
from .greedy import greedy_insert
from .report_figures import ROOT, Setup, bed_label

LENGTHS = [5_000, 10_000, 20_000, 50_000, 100_000, 200_000]


def _one(args):
    run_dir, bed, seed, lengths = args
    setup = Setup(Path(run_dir))
    context = setup.context(bed)
    geometry = setup.geometry(bed)
    greedy = greedy_insert(geometry, setup.taxa, setup.plant_lists[bed], setup.spacing, setup.structural,
                           seed=seed, context=context, functional_types=setup.functional_types)
    rows = []
    for n in lengths:
        start = time.perf_counter()
        sa = simulated_annealing(greedy.layout, geometry, setup.taxa, setup.spacing, setup.structural, seed=seed,
                                 context=context, iterations=n, initial_temperature="auto",
                                 cooling_rate="auto", initial_acceptance=0.05)
        rows.append({"bed": bed, "seed": seed, "iterations": n, "greedy": greedy.energy,
                     "sa": sa.best_energy, "gain": (greedy.energy - sa.best_energy) / greedy.energy,
                     "runtime_s": time.perf_counter() - start})
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--run", type=Path, default=ROOT / "results/baseline")
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--lengths", type=int, nargs="*", default=LENGTHS)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--out", type=Path, default=ROOT / "results/pilot_sa_length")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    setup = Setup(args.run)
    jobs = [(str(args.run), bed, seed, args.lengths) for bed in setup.beds for seed in range(args.seeds)]
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for part in pool.map(_one, jobs):
            rows += part
            print(f"  {part[0]['bed']} seed {part[0]['seed']} done", flush=True)
    data = pd.DataFrame(rows)
    data.to_csv(args.out / "records.csv", index=False)

    summary = []
    for (bed, n), f in data.groupby(["bed", "iterations"]):
        low, high = bootstrap_median_ci(f.gain)
        summary.append({"bed": bed, "iterations": n, "median_gain": f.gain.median(), "CI95_low": low,
                        "CI95_high": high, "median_runtime_s": f.runtime_s.median()})
    summary = pd.DataFrame(summary)
    summary.to_csv(args.out / "summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    for bed, f in summary.groupby("bed", sort=False):
        ax.plot(f.iterations, 100 * f.median_gain, marker="o", lw=2, label=bed_label(bed))
        ax.fill_between(f.iterations, 100 * f.CI95_low, 100 * f.CI95_high, alpha=0.15)
    ax.set_xscale("log")
    ax.set_xlabel("SA iterations (log scale)")
    ax.set_ylabel("Gain over greedy (%), median")
    ax.set_title(f"SA length pilot: {args.seeds} seeds per bed, shaded = bootstrap 95 % interval", fontsize=10)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.out / "sa_length.png", dpi=200)
    (args.out / "summary.md").write_text(
        "# SA length pilot\n\n" + summary.to_markdown(index=False, floatfmt=".4g") + "\n", encoding="utf-8")
    print(summary.to_markdown(index=False, floatfmt=".4g"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
