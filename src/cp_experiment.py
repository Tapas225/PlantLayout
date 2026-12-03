"""E6: constraint programming check of the capacity (RQ2), and how CP scales.

For every bed (plain beds from 1 x 1 m up to the full test beds):
1. the capacity of our method (greedy, as in the main runs);
2. CP Model A (grid) and Model B (interval boxes) from src/cp_models.py:
   is a plan with N plants possible? Starting at the greedy capacity, N goes
   up in steps of 5, then by bisection, until CP proves "impossible"
   (INFEASIBLE) or runs out of time (UNKNOWN);
3. runtime, model size and the answer per solve.
Same plant list proportions as the run (largest remainder at each N), same
hard rules. Every CP plan is checked again with our own rule checker.

    python -m src.cp_experiment                      # all beds, 60 s per solve
    python -m src.cp_experiment --time-limit 20 --beds 1x1 2x2 rectangle

Needs: pip install ortools. Output: results/e6_cp/.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .capacity import counts_for_total
from .cp_models import solve_grid, solve_interval
from .experiments import capacity_for_geometry
from .geometry import geometry_from_mask
from .greedy import greedy_insert
from .report_figures import GREY, INK, MUTED, ROOT, Setup, bed_label, draw_bed
from .rules import RuleContext, energy, hard_constraint_violations

PLAIN = ["1x1", "2x1", "2x2", "3x2", "4x3", "5x4", "5x5"]  # width x depth in metres
MODELS = {"A: grid": solve_grid, "B: interval": solve_interval}


def bed_geometry(setup: Setup, name: str):
    if name in PLAIN:
        w, d = (float(v) for v in name.split("x"))
        cells = lambda m: int(round(m / setup.cell))
        return geometry_from_mask(np.ones((cells(d), cells(w)), dtype=bool), setup.cell)
    return setup.geometry(name)


def greedy_capacity(setup: Setup, geometry) -> int:
    s = setup.settings
    target = max(1, int(geometry.plantable_cells * setup.cell ** 2 * 10))  # far above what fits
    result = capacity_for_geometry(geometry, setup.taxa, setup.counts, setup.spacing, setup.structural,
                                   seeds=[0, 1, 2, 3, 4], target=target, pair_rule=s.pair_rule,
                                   hard_spacing_factor=s.hard_spacing_factor,
                                   functional_types=setup.functional_types)
    return int(result.capacity)


def search_upward(setup: Setup, geometry, model: str, start: int, time_limit: float, log) -> tuple[int, str, list]:
    """Largest N with a CP plan, starting at ``start`` (greedy capacity).
    Returns (best N found, what stopped the search, rows)."""
    rows, best, stop = [], 0, ""

    def solve(n):
        counts = counts_for_total(setup.counts, n)
        r = MODELS[model](geometry, counts, setup.spacing, time_limit=time_limit)
        violations = hard_constraint_violations(r.layout, geometry, setup.spacing) if r.layout else None
        rows.append({"model": model, "N": n, "status": r.status, "solve_s": r.seconds, "build_s": r.build_seconds,
                     "variables": r.variables, "constraints": r.constraints, "violations": violations})
        log(f"    {model} N={n}: {r.status} ({r.seconds:.1f} s)")
        return r

    low = start
    r = solve(low)
    if not r.found:  # the model is stricter than the rule: go down
        while low > 1 and not r.found:
            low -= 1 if low <= 10 else max(1, low // 20)
            r = solve(low)
        return (low if r.found else 0), ("found below greedy" if r.found else r.status), rows
    best, step = low, 5
    high = None
    while high is None:
        r = solve(best + step)
        if r.found:
            best += step
        else:
            high, stop = best + step, r.status
    while high - best > 1:  # bisection between a found and a not-found N
        mid = (best + high) // 2
        r = solve(mid)
        if r.found:
            best = mid
        else:
            high, stop = mid, r.status
    return best, stop, rows


def figures(summary: pd.DataFrame, time_limit: float, out: Path) -> None:
    """Capacity per bed and CP runtime by bed size."""
    args_time = time_limit
    # figure 1: capacity per bed, greedy vs CP
    fig, ax = plt.subplots(figsize=(7.6, 3.8))
    x = np.arange(len(summary))
    ax.bar(x - 0.25, summary.greedy_N, 0.25, color="#2a78d6", label="Greedy (our method)")
    ax.bar(x, summary.A_max_N, 0.25, color="#eb6834", label="CP model A (grid, exact rule)")
    ax.bar(x + 0.25, summary.B_max_N, 0.25, color="#9a9994", label="CP model B (boxes, stricter)")
    ax.set_xticks(x, [bed_label(b) if b not in PLAIN else b.replace("x", " × ") + " m" for b in summary.bed],
                  fontsize=8, rotation=0)
    ax.set_ylabel("Plants that fit")
    ax.set_yscale("log")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("How many plants fit: greedy capacity vs. the most CP could place", fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(out / "figures" / "e6_capacity.png", dpi=200)
    plt.close(fig)

    # figure 2: solve time vs bed size at the greedy capacity
    fig, ax = plt.subplots(figsize=(7.6, 3.6))
    ordered = summary.sort_values("cells")
    for key, color, label in (("A", "#eb6834", "Model A (grid)"), ("B", "#9a9994", "Model B (boxes)")):
        ax.plot(ordered.cells, ordered[f"{key}_solve_s_at_greedy_N"].clip(lower=1e-3), "o-", color=color,
                label=label, lw=1.8)
    ax.axhline(args_time, color=MUTED, lw=1, ls=":")
    ax.text(summary.cells.min(), args_time * 1.15, f"time limit {args_time:.0f} s", fontsize=7.5,
            color=MUTED)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Plantable cells (20 cm grid, log scale)")
    ax.set_ylabel("Seconds (log scale)")
    ax.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.set_title("Time to find a plan at the greedy capacity, by bed size", fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(out / "figures" / "e6_runtime.png", dpi=200)
    plt.close(fig)



def figure_cp_vs_greedy(setup: Setup, bed: str, n: int, time_limit: float, out: Path) -> list[str]:
    """A CP plan (hard rules only) next to the greedy and greedy + SA plans
    with the same N plants, with their rule scores."""
    from .annealing import simulated_annealing

    geometry = setup.geometry(bed)
    counts = counts_for_total(setup.counts, n)
    context = RuleContext.build(geometry, setup.taxa, counts, setup.spacing, setup.structural,
                                weights=setup.weights, functional_types=setup.functional_types)
    cp = solve_grid(geometry, counts, setup.spacing, time_limit=time_limit)
    g = greedy_insert(geometry, setup.taxa, counts, setup.spacing, setup.structural, seed=0, context=context,
                      functional_types=setup.functional_types)
    if not (cp.found and g.feasible):
        return []
    sa = simulated_annealing(g.layout, geometry, setup.taxa, setup.spacing, setup.structural, seed=0,
                             context=context, iterations=20_000, initial_temperature="auto",
                             cooling_rate="auto", initial_acceptance=0.05)
    e_cp = energy(cp.layout, context).weighted(setup.weights)
    type_color = {"Gerüstbildner": "#2a78d6", "Begleitart": "#eb6834", "Bodendecker": "#1baf7a"}
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 6.8))
    for ax, layout, title in ((axes[0], cp.layout, f"CP model A\nrule score {e_cp:.3f}"),
                              (axes[1], g.layout, f"Greedy\nrule score {g.energy:.3f}"),
                              (axes[2], sa.layout, f"Greedy + SA\nrule score {sa.best_energy:.3f}")):
        draw_bed(ax, context)
        for p, t in zip(layout.positions_m, layout.taxa):
            ax.plot(*p, "o", ms=3.6, color=type_color.get(setup.functional_types.get(t), GREY), mec="white", mew=0.4)
        ax.set_title(title, fontsize=9, color=INK)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in type_color.items()]
    handles.append(plt.Line2D([], [], marker="o", ls="", color=GREY, label="no type"))
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8)
    fig.suptitle(f"Same {n} plants: CP keeps only the hard rules, so its plan scores far worse on the design rules",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.savefig(out / "figures" / f"e6_cp_vs_greedy_{bed}.png", dpi=200)
    plt.close(fig)
    return [f"\n## CP plan vs. greedy plans ({bed_label(bed)}, {n} plants, seed 0)\n",
            f"Rule score (lower = better): CP model A {e_cp:.4f}, greedy {g.energy:.4f}, "
            f"greedy + SA {sa.best_energy:.4f}.\n"]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", default="results/baseline")
    parser.add_argument("--beds", nargs="*", default=None, help=f"default: {' '.join(PLAIN)} + the run's beds")
    parser.add_argument("--time-limit", type=float, default=60.0, help="seconds per CP solve")
    parser.add_argument("--out", default="results/e6_cp")
    args = parser.parse_args(argv)
    run_dir = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out = Path(args.out) if Path(args.out).is_absolute() else ROOT / args.out
    (out / "figures").mkdir(parents=True, exist_ok=True)
    setup = Setup(run_dir)
    beds = args.beds or PLAIN + setup.beds
    log = lambda m: print(m, flush=True)

    summary, solves, plans = [], [], {}
    for bed in beds:
        geometry = bed_geometry(setup, bed)
        area = geometry.plantable_cells * setup.cell ** 2
        t0 = time.perf_counter()
        n_greedy = greedy_capacity(setup, geometry)
        t_greedy = time.perf_counter() - t0
        log(f"{bed}: {area:.0f} m², greedy capacity {n_greedy} ({t_greedy:.1f} s)")
        row = {"bed": bed, "area_m2": area, "cells": geometry.plantable_cells, "greedy_N": n_greedy,
               "greedy_capacity_s": t_greedy}
        for model in MODELS:
            best, stop, rows = search_upward(setup, geometry, model, n_greedy, args.time_limit, log)
            for r in rows:
                r["bed"] = bed
            solves += rows
            at_greedy = rows[0]
            key = model[0]
            row.update({f"{key}_max_N": best, f"{key}_stopped_by": stop,
                        f"{key}_vs_greedy": best - n_greedy,
                        f"{key}_solve_s_at_greedy_N": at_greedy["solve_s"],
                        f"{key}_status_at_greedy_N": at_greedy["status"],
                        f"{key}_variables": at_greedy["variables"]})
        summary.append(row)
        pd.DataFrame(summary).to_csv(out / "summary.csv", index=False)
        pd.DataFrame(solves).to_csv(out / "solves.csv", index=False)

    summary = pd.DataFrame(summary)
    solves = pd.DataFrame(solves)
    violations = int(solves.violations.fillna(0).sum())

    figures(summary, args.time_limit, out)

    lines_scores = []
    if setup.beds and setup.beds[0] in set(summary.bed):
        bed = setup.beds[0]
        n = int(summary.loc[summary.bed == bed, "greedy_N"].iloc[0])
        lines_scores = figure_cp_vs_greedy(setup, bed, n, args.time_limit, out)

    md = ["# E6: constraint programming check of the capacity\n",
          f"Run `{run_dir.name}`, time limit {args.time_limit:.0f} s per solve, OR-Tools CP-SAT. "
          "`max_N` = most plants CP placed; `stopped_by` = INFEASIBLE (proven impossible at the next N) or "
          "UNKNOWN (time limit). Model B uses square boxes and is stricter than the real rule.\n",
          summary.to_markdown(index=False, floatfmt=".3g"),
          f"\nHard-rule violations in all CP plans (checked with our own checker): {violations}\n",
          *lines_scores]
    (out / "e6.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
