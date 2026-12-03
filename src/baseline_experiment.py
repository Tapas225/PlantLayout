"""E5: is the rule-based greedy better than planting practice and a
published placement method? (separate from the main pipeline)

Three starts, each with and without SA:

  practice   Veitshöchheim mixed planting: structural plants first, then
             random order on random allowed cells (src/baselines.py)
  varpod     VARPOD-inspired: biggest plants first, random cell weighted by
             the rule score (src/baselines.py)
  greedy     our most-constrained-first greedy, best cell

Part A (capacity N of the run): how many of the N plants each start
places, and how often it places all of them within 50 tries.
Part B (supplied list, where all starts fit): rule score of the start and
after SA (same iterations for every start), with Wilcoxon tests, Holm
correction, bootstrap intervals and effect sizes.

    python -m src.baseline_experiment                   # 20 seeds, about 8 min
    python -m src.baseline_experiment --seeds 3         # quick check
    python -m src.baseline_experiment --baseline results/other --out results/e5_other

Output in results/e5_baselines/: records_capacity.csv, records_quality.csv,
e5.md, figures/.
"""

from __future__ import annotations

import argparse
import time
import tomllib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .analysis import _one_sided, bootstrap_median_ci, effect_label, holm, rank_biserial
from .annealing import simulated_annealing
from .baselines import baseline_insert, plants_placed
from .greedy import greedy_insert
from .report_figures import (GREY, INK, MUTED, GROUP_LEVELS, ROOT, Setup, _groups, _level, bed_label, draw_bed,
                             squared_cell_distances)
from .rules import RuleContext, hard_constraint_violations

STARTS = ("practice", "varpod", "greedy")
LABELS = {"practice": "Practice (random mix)", "varpod": "VARPOD-style", "greedy": "Rule-based greedy"}
MAX_ATTEMPTS = 50


def supplied_context(setup: Setup, bed: str) -> RuleContext:
    s = setup.settings
    return RuleContext.build(setup.geometry(bed), setup.taxa, setup.counts, setup.spacing, setup.structural,
                             weights=setup.weights, functional_types=setup.functional_types,
                             pair_rule=s.pair_rule, hard_spacing_factor=s.hard_spacing_factor)


def _start(setup: Setup, context: RuleContext, counts, seed: int, start: str):
    if start == "greedy":
        result = greedy_insert(context.geometry, setup.taxa, counts, setup.spacing, setup.structural,
                               seed=seed, context=context, functional_types=setup.functional_types)
        return result, 1
    return baseline_insert(context, setup.taxa, counts, seed=seed, start=start, max_attempts=MAX_ATTEMPTS)


def _job(args):
    run_dir, bed, seed, sa = args
    setup = Setup(Path(run_dir))
    rows_a, rows_b, layouts = [], [], {}
    # Part A: capacity N
    context = setup.context(bed)
    counts = setup.plant_lists[bed]
    n = sum(counts.values())
    for start in STARTS:
        if start == "greedy":
            g = greedy_insert(context.geometry, setup.taxa, counts, setup.spacing, setup.structural, seed=seed,
                              context=context, functional_types=setup.functional_types, stop_on_failure=False)
            placed, attempts, feasible = n - g.failed_placements, 1, g.feasible
        else:
            placed = plants_placed(context, counts, seed=seed, start=start)
            result, attempts = baseline_insert(context, setup.taxa, counts, seed=seed, start=start,
                                               max_attempts=MAX_ATTEMPTS)
            feasible = result.feasible
        rows_a.append({"bed": bed, "seed": seed, "start": start, "N": n, "placed_one_try": placed,
                       "all_placed_within_tries": feasible, "tries": attempts})
    # Part B: supplied list, start and + SA
    context = supplied_context(setup, bed)
    for start in STARTS:
        t0 = time.perf_counter()
        result, attempts = _start(setup, context, setup.counts, seed, start)
        t_start = time.perf_counter() - t0
        row = {"bed": bed, "seed": seed, "start": start, "N": sum(setup.counts.values()), "tries": attempts,
               "feasible": result.feasible, "start_energy": result.energy, "start_runtime_s": t_start}
        if result.feasible:
            t0 = time.perf_counter()
            annealed = simulated_annealing(result.layout, context.geometry, setup.taxa, setup.spacing,
                                           setup.structural, seed=seed, context=context, **sa)
            row.update(sa_energy=annealed.best_energy, sa_runtime_s=time.perf_counter() - t0,
                       violations=hard_constraint_violations(annealed.layout, context.geometry, setup.spacing)
                       + hard_constraint_violations(result.layout, context.geometry, setup.spacing))
            for term, value in annealed.best_breakdown.__dict__.items():
                row[f"sa_{term}"] = value
            for term, value in result.breakdown.__dict__.items():
                row[f"start_{term}"] = value
            if seed == 0:
                layouts[(bed, start)] = (result.layout, annealed.layout)
        rows_b.append(row)
    return rows_a, rows_b, layouts


def comparison_tables(quality: pd.DataFrame) -> pd.DataFrame:
    """Greedy vs. each other start, before and after SA (one-sided Wilcoxon,
    H_a: the other start has a higher score; Holm over all tests)."""
    rows = []
    for bed, f in quality.groupby("bed", sort=False):
        for stage in ("start", "sa"):
            p = f.pivot(index="seed", columns="start", values=f"{stage}_energy").dropna()
            g = p["greedy"].to_numpy()
            for other in ("practice", "varpod"):
                o = p[other].to_numpy()
                gain = (o - g) / o
                low, high = bootstrap_median_ci(gain)
                r = rank_biserial(o, g)
                rows.append({
                    "bed": bed, "stage": "start only" if stage == "start" else "after SA",
                    "comparison": f"greedy vs {other}", "seeds": len(p),
                    "median_other": float(np.median(o)), "median_greedy": float(np.median(g)),
                    "median_gain_%": 100 * float(np.median(gain)),
                    "CI95_gain_%": f"[{100 * low:.1f}, {100 * high:.1f}]",
                    "greedy_better_share": float(np.mean(g < o - 1e-12)),
                    "p": _one_sided(o, g), "effect_r": r, "effect": effect_label(r),
                })
    table = pd.DataFrame(rows)
    table["p_holm"] = holm(table["p"].tolist())
    return table


def figure_scores(quality: pd.DataFrame, beds: list[str], out: Path) -> None:
    colors = {"practice": "#9a9994", "varpod": "#eb6834", "greedy": "#2a78d6"}
    fig, axes = plt.subplots(1, len(beds), figsize=(3.4 * len(beds), 3.6), sharey=True, squeeze=False)
    rng = np.random.default_rng(0)
    for ax, bed in zip(axes[0], beds):
        f = quality[quality.bed == bed]
        for k, start in enumerate(STARTS):
            for j, stage in enumerate(("start", "sa")):
                v = f.loc[f.start == start, f"{stage}_energy"].dropna().to_numpy()
                x = k + (j - 0.5) * 0.36
                ax.scatter(x + rng.uniform(-0.07, 0.07, len(v)), v, s=9, color=colors[start],
                           alpha=0.45 if stage == "start" else 0.95, edgecolors="none", zorder=2)
                ax.plot([x - 0.12, x + 0.12], [np.median(v)] * 2, color=INK, lw=1.8, zorder=3)
        ax.set_xticks(range(len(STARTS)), [LABELS[s].replace(" (", "\n(") for s in STARTS], fontsize=7.5)
        ax.set_title(bed_label(bed), fontsize=10, color=INK)
        ax.grid(axis="y", alpha=0.3)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0][0].set_ylabel("Rule score (lower = better)")
    fig.suptitle("Each start alone (left, light) and after SA (right, dark); black bar = median",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.text(0.01, 0.005, "Supplied plant list, same SA iterations for every start, one dot per seed.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(out / "e5_scores.png", dpi=200)
    plt.close(fig)


def figure_maps(setup: Setup, layouts: dict, bed: str, out: Path) -> None:
    context = supplied_context(setup, bed)
    colors = {key: color for key, _, color in GROUP_LEVELS}
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 6.4) if context.geometry.shape[0] > context.geometry.shape[1]
                             else (9.6, 3.8))
    for ax, start in zip(axes, STARTS):
        layout = layouts[(bed, start)][0]
        groups, cells = _groups(layout, context)
        draw_bed(ax, context)
        in_group = np.zeros(len(layout.taxa), dtype=bool)
        tally = dict.fromkeys(colors, 0)
        for grp in groups:
            level = _level(grp["deviation"])
            tally[level] += 1
            m = grp["members"]
            in_group[m] = True
            if len(m) > 1:
                d2 = squared_cell_distances(cells[m], cells[m])
                for a in range(len(m)):
                    for b in range(a + 1, len(m)):
                        if d2[a, b] <= grp["thr2"] + 1e-9:
                            p, q = layout.positions_m[m[a]], layout.positions_m[m[b]]
                            ax.plot([p[0], q[0]], [p[1], q[1]], color=colors[level], lw=1.4, alpha=0.85, zorder=2)
            for i in m:
                ax.plot(*layout.positions_m[i], "o", ms=4, color=colors[level], mec="white", mew=0.5, zorder=3)
        for i in np.flatnonzero(~in_group):
            ax.plot(*layout.positions_m[i], "o", ms=3, color=GREY, zorder=1)
        ax.set_title(f"{LABELS[start]}\nright-size groups: {tally['right']} of {sum(tally.values())}",
                     fontsize=9, color=INK)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=lab) for _, lab, c in GROUP_LEVELS]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle(f"{bed_label(bed)} bed, seed 0, supplied list: the three starts before SA",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(out / f"e5_maps_{bed}.png", dpi=200)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--baseline", default="results/baseline")
    parser.add_argument("--out", default="results/e5_baselines")
    parser.add_argument("--seeds", type=int, default=20)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--sa-iterations", type=int, default=None,
                        help="SA iterations (default: [optimization] of the run's config)")
    args = parser.parse_args(argv)

    run_dir = (ROOT / args.baseline) if not Path(args.baseline).is_absolute() else Path(args.baseline)
    out = (ROOT / args.out) if not Path(args.out).is_absolute() else Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    setup = Setup(run_dir)
    config = tomllib.loads((run_dir / "config.toml").read_text(encoding="utf-8"))
    opt = dict(config.get("optimization", {}))
    sa = dict(iterations=int(args.sa_iterations or opt.get("iterations", 20_000)),
              initial_temperature=opt.get("initial_temperature", "auto"),
              cooling_rate=opt.get("cooling_rate", "auto"),
              initial_acceptance=float(opt.get("initial_acceptance", 0.05)),
              final_temperature_ratio=float(opt.get("final_temperature_ratio", 1e-3)))

    jobs = [(str(run_dir), bed, seed, sa) for bed in setup.beds for seed in range(args.seeds)]
    rows_a, rows_b, layouts = [], [], {}
    started = time.perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for a, b, lay in pool.map(_job, jobs):
            rows_a += a
            rows_b += b
            layouts.update(lay)
            print(f"  {a[0]['bed']} seed {a[0]['seed']} done", flush=True)
    capacity = pd.DataFrame(rows_a)
    quality = pd.DataFrame(rows_b)
    capacity.to_csv(out / "records_capacity.csv", index=False)
    quality.to_csv(out / "records_quality.csv", index=False)

    cap_table = capacity.groupby(["bed", "start"], sort=False).agg(
        N=("N", "first"), median_placed=("placed_one_try", "median"), min_placed=("placed_one_try", "min"),
        share_all_placed=("all_placed_within_tries", "mean"), median_tries=("tries", "median")).reset_index()
    feas = quality.groupby(["bed", "start"], sort=False).agg(
        share_feasible=("feasible", "mean"), median_tries=("tries", "median"),
        median_start_runtime_s=("start_runtime_s", "median")).reset_index()
    tests = comparison_tables(quality[quality.feasible])
    violations = int(quality.violations.fillna(0).sum())

    md = [
        "# E5: rule-based greedy vs. planting practice and a VARPOD-style start\n",
        f"Run: `{setup.run_dir.name}`, {args.seeds} seeds per bed, SA {sa['iterations']} iterations for every "
        f"start. Up to {MAX_ATTEMPTS} tries per start (like VARPOD, a failed try is repeated with a new sub-seed). "
        f"Runtime {time.perf_counter() - started:.0f} s.\n",
        "## Part A: how many plants fit at the capacity N\n",
        "`median_placed` = plants placed in one try (plants with no allowed cell are skipped); "
        "`share_all_placed` = seeds where all N plants were placed within the tries.\n",
        cap_table.to_markdown(index=False, floatfmt=".3g"),
        "\n## Part B: rule score at the supplied list\n",
        feas.to_markdown(index=False, floatfmt=".3g"),
        "\nOne-sided Wilcoxon (H_a: the other start scores higher than greedy), Holm over all tests. "
        "Gain = (other - greedy) / other. Effect size r = rank-biserial correlation.\n",
        tests.to_markdown(index=False, floatfmt=".4g"),
        f"\n## Hard-constraint violations\n\nTotal: {violations}\n",
    ]
    (out / "e5.md").write_text("\n".join(md), encoding="utf-8")
    figure_scores(quality[quality.feasible], setup.beds, out / "figures")
    for bed in setup.beds:
        if all((bed, s) in layouts for s in STARTS):
            figure_maps(setup, layouts, bed, out / "figures")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
