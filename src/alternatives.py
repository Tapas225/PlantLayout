"""Several good, different plans for the designer (MCMC sampling).

Idea from interior-layout work (Merrell et al. 2011): turn the rule score E
into a probability over plans,

    p(plan) ∝ exp(-E(plan) / T),

and draw plans from it with Markov chain Monte Carlo (Metropolis). Good
plans are likely, bad ones rare, and T sets how far the chain wanders.
SA is the same chain with T falling to almost 0, so it ends in ONE plan;
here T stays fixed, the chain keeps moving around good plans, and we keep
several that are good AND clearly different.

Steps:
1. Start from a finished greedy + SA plan (the best plan of that seed).
2. Run Metropolis at a fixed T with the same moves as SA (shift, swap,
   group). T is set so that a typical worse move is accepted with
   probability ``acceptance`` (default 2 %).
3. Every ``thin`` steps keep the current plan as a sample if its score is
   within ``tolerance`` of the start (default: at most 3 % worse).
4. Pick ``k`` plans: the start, then each time the sample farthest from
   the plans already picked (max-min layout distance in metres).

    python -m src.alternatives                       # rectangle, seed 0, 3 plans
    python -m src.alternatives --bed path --seed 4 --k 4 --tolerance 0.05
"""

from __future__ import annotations

import argparse
import math
import random
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .annealing import MOVES, _apply_random_move, estimate_initial_temperature
from .experiments import layout_distance
from .rules import Layout, RuleContext
from .state import LayoutState


@dataclass(frozen=True)
class Alternatives:
    plans: list[Layout]
    energies: list[float]
    distances_m: np.ndarray  # pairwise layout distance of the picked plans
    temperature: float
    samples: pd.DataFrame  # every kept sample: step, energy, distance to start, kept


def sample_alternatives(start: Layout, context: RuleContext, *, seed: int, steps: int = 30_000,
                        thin: int = 250, k: int = 3, tolerance: float = 0.03, acceptance: float = 0.02,
                        shift_radius_cells: int = 5, group_shift_cells: int = 2) -> Alternatives:
    rng = random.Random(seed)
    state = LayoutState.from_layout(context, start)
    temperature = estimate_initial_temperature(state, random.Random(seed + 7), shift_radius_cells,
                                               group_shift_cells, acceptance=acceptance)
    e0 = current = state.energy()
    limit = e0 * (1 + tolerance)
    samples, plans, energies = [], [], []
    for step in range(1, steps + 1):
        move = rng.choice(MOVES)
        undo = _apply_random_move(state, move, rng, shift_radius_cells, group_shift_cells)
        if undo is not None:
            energy = state.energy()
            delta = energy - current
            if delta <= 0 or rng.random() < math.exp(-delta / temperature):
                current = energy
            else:
                undo()
        if step % thin == 0:
            layout = state.to_layout()
            keep = current <= limit + 1e-12
            samples.append({"step": step, "energy": current, "relative_to_start_%": 100 * (current / e0 - 1),
                            "distance_to_start_m": layout_distance(start, layout), "within_tolerance": keep})
            if keep:
                plans.append(layout)
                energies.append(current)

    picked, picked_e = [start], [e0]
    while len(picked) < k and plans:
        gaps = [min(layout_distance(p, q) for q in picked) for p in plans]
        best = int(np.argmax(gaps))
        if gaps[best] <= 1e-9:
            break
        picked.append(plans.pop(best))
        picked_e.append(energies.pop(best))
    d = np.array([[layout_distance(a, b) if i != j else 0.0 for j, b in enumerate(picked)]
                  for i, a in enumerate(picked)])
    return Alternatives(picked, picked_e, d, temperature, pd.DataFrame(samples))


def pick_from_seeds(plans: list[Layout], energies: list[float], *, k: int = 3,
                    tolerance: float = 0.03) -> tuple[list[int], np.ndarray]:
    """Several good, different plans from independent runs (one per seed):
    the best plan, then each time the plan within ``tolerance`` of the best
    score that is farthest from the plans already picked."""
    e = np.asarray(energies, dtype=float)
    best = int(np.argmin(e))
    eligible = [i for i in range(len(plans)) if e[i] <= e[best] * (1 + tolerance) + 1e-12]
    picked = [best]
    while len(picked) < k and len(picked) < len(eligible):
        rest = [i for i in eligible if i not in picked]
        gaps = [min(layout_distance(plans[i], plans[j]) for j in picked) for i in rest]
        picked.append(rest[int(np.argmax(gaps))])
    d = np.array([[layout_distance(plans[a], plans[b]) if a != b else 0.0 for b in picked] for a in picked])
    return picked, d


def main(argv: list[str] | None = None) -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .report_figures import GREY, GROUP_LEVELS, INK, MUTED, ROOT, Setup, _groups, _level, bed_label, draw_bed

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", default="results/baseline")
    parser.add_argument("--bed", default=None, help="default: the run's first bed")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--k", type=int, default=3)
    parser.add_argument("--steps", type=int, default=30_000)
    parser.add_argument("--tolerance", type=float, default=0.03)
    parser.add_argument("--acceptance", type=float, default=0.02)
    parser.add_argument("--method", choices=("seeds", "mcmc"), default="seeds",
                        help="seeds: pick from the independent runs (default, more different plans); "
                             "mcmc: sample around one plan")
    parser.add_argument("--out", default="results/alternatives")
    args = parser.parse_args(argv)

    run_dir = Path(args.run) if Path(args.run).is_absolute() else ROOT / args.run
    out = Path(args.out) if Path(args.out).is_absolute() else ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    setup = Setup(run_dir)
    bed = args.bed or setup.beds[0]
    context = setup.context(bed)
    from .rules import energy

    seed_ids = sorted({int(p.stem.split("_seed")[1].split("_")[0])
                       for p in (run_dir / "layouts").glob(f"{bed}_seed*_greedy_sa.csv")})
    seed_plans = [setup.layout(bed, s, "greedy_sa") for s in seed_ids]
    seed_e = [energy(p, context, check=False).weighted(context.weights) for p in seed_plans]
    seed_gap = float(np.median([layout_distance(a, b) for i, a in enumerate(seed_plans) for b in seed_plans[:i]]))

    # both methods, for the comparison table
    picked, d_seeds = pick_from_seeds(seed_plans, seed_e, k=args.k, tolerance=args.tolerance)
    start_index = int(np.argmin(seed_e)) if args.method == "seeds" else seed_ids.index(args.seed)
    alt = sample_alternatives(seed_plans[start_index], context, seed=args.seed, steps=args.steps, k=args.k,
                              tolerance=args.tolerance, acceptance=args.acceptance)
    if args.method == "seeds":
        plans = [seed_plans[i] for i in picked]
        energies = [seed_e[i] for i in picked]
        distances = d_seeds
        labels = [f"seed {seed_ids[i]}" for i in picked]
    else:
        plans, energies, distances = alt.plans, alt.energies, alt.distances_m
        labels = [f"sample {i}" for i in range(len(plans))]

    tag = f"{bed}_{args.method}"
    alt.samples.to_csv(out / f"mcmc_samples_{bed}.csv", index=False)
    for i, plan in enumerate(plans):
        pd.DataFrame({"taxon": plan.taxa, "x_m": plan.positions_m[:, 0], "y_m": plan.positions_m[:, 1]}).to_csv(
            out / f"plan_{tag}_{i + 1}.csv", index=False)

    colors = {key: color for key, _, color in GROUP_LEVELS}
    n = len(plans)
    tall = context.geometry.shape[0] > context.geometry.shape[1]
    fig, axes = plt.subplots(1, n, figsize=(3.2 * n, 6.4 if tall else 3.8), squeeze=False)
    for i, (ax, plan, e) in enumerate(zip(axes[0], plans, energies)):
        groups, _ = _groups(plan, context)
        draw_bed(ax, context)
        in_group = np.zeros(len(plan.taxa), dtype=bool)
        for grp in groups:
            m = grp["members"]
            in_group[m] = True
            for j in m:
                ax.plot(*plan.positions_m[j], "o", ms=4, color=colors[_level(grp["deviation"])], mec="white",
                        mew=0.5, zorder=3)
        for j in np.flatnonzero(~in_group):
            ax.plot(*plan.positions_m[j], "o", ms=3, color=GREY, zorder=1)
        rel = 100 * (e / energies[0] - 1)
        title = f"Plan 1 ({labels[0]}, best)" if i == 0 else \
            f"Plan {i + 1} ({labels[i]}): {rel:+.1f} %,\n{distances[0, i]:.2f} m from plan 1"
        ax.set_title(f"{title}\nscore {e:.4f}", fontsize=8.5, color=INK)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=lab) for _, lab, c in GROUP_LEVELS]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle(f"{n} good, different plans for the {bed_label(bed).lower()} bed, "
                 f"all within {100 * args.tolerance:.0f} % of the best score", x=0.01, ha="left", fontsize=10,
                 color=INK)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(out / f"alternatives_{tag}.png", dpi=200)
    plt.close(fig)

    mcmc_d = alt.distances_m[0, 1:]
    lines = [
        f"# Alternative plans: {bed_label(bed)} bed\n",
        f"Shown: method **{args.method}**, {len(plans)} plans, each at most {100 * args.tolerance:.0f} % worse "
        "than the best.\n",
        "| Plan | From | Score | vs. plan 1 | Distance to plan 1 (m) |",
        "| --- | --- | --- | --- | --- |",
    ]
    for i, e in enumerate(energies):
        lines.append(f"| {i + 1} | {labels[i]} | {e:.4f} | {100 * (e / energies[0] - 1):+.1f} % | "
                     f"{distances[0, i]:.2f} |")
    lines += [
        "\n## The two methods compared\n",
        "| Method | How | Plans found | Distance to plan 1 (m) |",
        "| --- | --- | --- | --- |",
        f"| Seeds | pick from the {len(seed_plans)} independent greedy + SA runs | {len(picked)} | "
        + ", ".join(f"{x:.2f}" for x in d_seeds[0, 1:]) + " |",
        f"| MCMC | Metropolis at fixed T = {alt.temperature:.3g} around the best plan, {args.steps} steps; "
        f"{int(alt.samples.within_tolerance.sum())} of {len(alt.samples)} samples within tolerance | "
        f"{len(alt.plans)} | " + (", ".join(f"{x:.2f}" for x in mcmc_d) or "none") + " |",
        f"\nFor scale: two greedy + SA plans from different seeds are a median {seed_gap:.2f} m apart "
        "(mean distance from each plant to the nearest plant of the same species in the other plan).\n",
    ]
    (out / f"alternatives_{tag}.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
