"""Build the interactive plan viewer (one HTML file) from a finished run.

Usage (from the repository root, after a baseline run):

    python -m src.make_viewer                  # results/baseline -> results/plan_viewer.html
    python -m src.make_viewer --seeds 10

    python -m src.make_viewer --cp             # also constraint programming plans

Open the HTML file in any browser. It shows two plans side by side, coloured
by plant type, bloom month, group status, height or SA changes, with plant
details on hover or click. "Compare" switches between:
- greedy vs. greedy + SA, per seed;
- alternative plans (several good, different plans to choose from);
- constraint programming plans (with --cp), before and after SA.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .report_figures import ROOT, Setup, _groups, _level

LEVEL_CODE = {"right": 0, "close": 1, "far": 2, "none": 3}


def plan_entry(layout, context, weights, index: dict) -> dict:
    """One plan for the viewer: cells, taxa, group status and rule scores."""
    from .rules import energy

    groups, _ = _groups(layout, context)
    level, gid = ["none"] * len(layout.taxa), [-1] * len(layout.taxa)
    for k, group in enumerate(groups):
        for i in group["members"]:
            level[i], gid[i] = _level(group["deviation"]), k
    b = energy(layout, context, check=False)
    cells = np.rint(layout.positions_m / context.cell_size_m).astype(int)
    return dict(
        x=cells[:, 0].tolist(), y=cells[:, 1].tolist(), t=[index[n] for n in layout.taxa],
        g=gid, lv=[LEVEL_CODE[v] for v in level], n=len(layout.taxa), block=context.block_cells,
        score=dict(total=round(b.weighted(weights), 4), grouping=round(b.grouping, 4),
                   height=round(b.height_structure, 4), flowering=round(b.local_flowering, 4),
                   structural=round(b.structural_plants, 4), spread=round(b.spread, 4)),
    )


def _alternatives(setup: Setup, area: str, context, index, plans, pairs, k: int = 3, tolerance: float = 0.03):
    """Several good, different plans: picked from the independent seed runs."""
    from .alternatives import pick_from_seeds
    from .rules import energy

    ids = sorted({int(p.stem.split("_seed")[1].split("_")[0])
                  for p in (setup.run_dir / "layouts").glob(f"{area}_seed*_greedy_sa.csv")})
    if len(ids) < 2:
        return
    layouts = [setup.layout(area, i, "greedy_sa") for i in ids]
    scores = [energy(l, context, check=False).weighted(setup.weights) for l in layouts]
    picked, dist = pick_from_seeds(layouts, scores, k=k, tolerance=tolerance)
    for rank, i in enumerate(picked):
        plans[f"alt{rank + 1}"] = plan_entry(layouts[i], context, setup.weights, index)
    best = scores[picked[0]]
    for rank in range(1, len(picked)):
        i = picked[rank]
        pairs.append(dict(
            group="alt", label=f"Plan 1 vs. plan {rank + 1}", left="alt1", right=f"alt{rank + 1}", derived=False,
            lt=f"Plan 1 (seed {ids[picked[0]]}, best)",
            rt=f"Plan {rank + 1} (seed {ids[i]}): {100 * (scores[i] / best - 1):+.1f} %",
            note=f"{dist[0, rank]:.2f} m apart",
            about=(f"Good, clearly different plans to choose from: each at most {100 * tolerance:.0f} % worse than "
                   "the best, picked from the independent greedy + SA runs so that they differ as much as "
                   "possible (distance = mean distance from each plant to the nearest plant of the same "
                   "species in the other plan)."),
        ))


def _cp_plans(setup: Setup, area: str, index, plans, pairs, time_limit: float, iterations: int):
    """Constraint programming plans (hard rules only), before and after SA."""
    import pandas as pd

    from .annealing import simulated_annealing
    from .capacity import counts_for_total
    from .cp_models import solve_grid
    from .rules import RuleContext

    s = setup.settings
    if s.pair_rule != "mean" or s.hard_spacing_factor != 1.0:
        print(f"  {area}: CP plans skipped (CP models the strict mean pair rule only)")
        return
    geometry = setup.geometry(area)
    n_bed = sum(setup.plant_lists[area].values())
    targets = [n_bed]
    summary = ROOT / "results/e6_cp/summary.csv"
    if summary.exists():
        table = pd.read_csv(summary)
        row = table[table.bed == area]
        if len(row) and int(row.A_max_N.iloc[0]) > n_bed:
            targets.append(int(row.A_max_N.iloc[0]))
    for n in targets:
        counts = counts_for_total(setup.counts, n)
        context = RuleContext.build(geometry, setup.taxa, counts, setup.spacing, setup.structural,
                                    weights=setup.weights, functional_types=setup.functional_types)
        cp = solve_grid(geometry, counts, setup.spacing, time_limit=time_limit)
        if not cp.found:
            print(f"  {area}: CP found no plan with {n} plants in {time_limit:.0f} s")
            continue
        sa = simulated_annealing(cp.layout, geometry, setup.taxa, setup.spacing, setup.structural, seed=0,
                                 context=context, iterations=iterations, initial_temperature="auto",
                                 cooling_rate="auto", initial_acceptance=0.05)
        plans[f"cp{n}"] = plan_entry(cp.layout, context, setup.weights, index)
        plans[f"cpsa{n}"] = plan_entry(sa.layout, context, setup.weights, index)
        about_cp = ("Constraint programming (OR-Tools) places plants using the hard rules only. ")
        if n == n_bed and "0_sa" in plans:
            pairs.append(dict(group="cp", label=f"{n} plants: CP vs. greedy + SA", left=f"cp{n}", right="0_sa",
                              derived=False, lt="CP plan (hard rules only)", rt="Greedy + SA (seed 0)", note="",
                              about=about_cp + "Same number of plants as our method: CP keeps the hard rules "
                                    "but ignores the design rules, so its score is much worse."))
        pairs.append(dict(group="cp", label=f"{n} plants: CP → CP + SA", left=f"cp{n}", right=f"cpsa{n}",
                          derived=True, lt="CP plan", rt=f"CP plan after SA ({iterations:,} steps)", note="",
                          about=about_cp + (f"{n} plants is the most CP could place in 60 s, more than our "
                                            f"greedy ({n_bed}). " if n > n_bed else "")
                          + "SA then repairs the design: more plants are possible, but at a cost in design quality."))
        print(f"  {area}: CP plan with {n} plants added")


def viewer_data(setup: Setup, seeds: list[int], *, alternatives: bool = True, cp: bool = False,
                cp_time_limit: float = 60.0) -> dict:
    types = setup.functional_types
    names = sorted(setup.counts)
    traits = setup.context(setup.beds[0]).traits
    fallbacks = set(setup.spacing) - {n for n, t in setup.taxa.items() if t.numeric_values("Pflanzabstand von")}
    taxa = []
    for name in names:
        t = traits[name]
        taxa.append(dict(
            name=name, type=types.get(name, "?"), spacing_cm=round(t.spacing_m * 100),
            height_cm=None if not np.isfinite(t.height_cm) else round(float(t.height_cm), 1),
            bloom=sorted(t.bloom_months),
            sociability=" or ".join(f"{a}-{b}" for a, b in t.intervals) or None,
            fallback=name in fallbacks,
        ))
    index = {n: i for i, n in enumerate(names)}
    iterations = 20_000
    try:
        import tomllib
        iterations = int(tomllib.loads((setup.run_dir / "config.toml").read_text(encoding="utf-8"))
                         ["optimization"]["iterations"])
    except (OSError, KeyError, ValueError):
        pass
    areas = {}
    for area in setup.beds:
        context = setup.context(area)
        plans, pairs = {}, []
        for seed in seeds:
            plans[f"{seed}_greedy"] = plan_entry(setup.layout(area, seed, "greedy_constrained"), context,
                                                 setup.weights, index)
            plans[f"{seed}_sa"] = plan_entry(setup.layout(area, seed, "greedy_sa"), context, setup.weights, index)
            pairs.append(dict(group="sa", label=f"Seed {seed}", left=f"{seed}_greedy", right=f"{seed}_sa",
                              derived=True, lt="Greedy plan", rt="After Simulated Annealing", note="",
                              about="Our method: the greedy plan (left) and the same plan after SA (right)."))
        if alternatives:
            _alternatives(setup, area, context, index, plans, pairs)
        if cp:
            _cp_plans(setup, area, index, plans, pairs, cp_time_limit, iterations)
        geometry = context.geometry
        areas[area] = dict(
            rows=geometry.shape[0], cols=geometry.shape[1],
            mask=["".join("1" if v else "0" for v in row) for row in geometry.mask],
            block=context.block_cells, N=sum(setup.plant_lists[area].values()),
            season=sorted(context.season), group_factor=context.group_radius_factor, plans=plans, pairs=pairs,
        )
    excluded = setup.settings.excluded
    list_name = (setup.run_dir / "plant_list.txt").read_text(encoding="utf-8").strip() \
        if (setup.run_dir / "plant_list.txt").exists() else "?"
    subtitle = (f"Plant list {list_name} ({sum(setup.counts.values())} listed plants"
                + (f", without {', '.join(excluded)}" if excluded else "")
                + f", scaled to the capacity of each bed), {setup.cell * 100:.0f} cm grid.")
    config_target = 500
    try:
        import tomllib
        config_target = tomllib.loads((setup.run_dir / "config.toml").read_text(encoding="utf-8"))["project"]["target_plants"]
    except (OSError, KeyError):
        pass
    return dict(cell_m=setup.cell, taxa=taxa, areas=areas, seeds=seeds, subtitle=subtitle,
                source=f"{setup.run_dir.relative_to(ROOT) if setup.run_dir.is_relative_to(ROOT) else setup.run_dir}",
                target=config_target, weights={k: v for k, v in setup.weights.__dict__.items() if v})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", default="results/baseline")
    parser.add_argument("--out", default="results/plan_viewer.html")
    parser.add_argument("--seeds", type=int, default=5, help="number of seeds to include (default 5)")
    parser.add_argument("--no-alternatives", action="store_true", help="leave out the alternative plans")
    parser.add_argument("--cp", action="store_true",
                        help="add constraint programming plans (needs ortools; about 1-2 min per bed)")
    parser.add_argument("--cp-time-limit", type=float, default=60.0)
    args = parser.parse_args(argv)
    setup = Setup(ROOT / args.run)
    available = sorted({int(p.stem.split("_seed")[1].split("_")[0]) for p in (setup.run_dir / "layouts").glob("*.csv")})
    data = viewer_data(setup, available[: args.seeds], alternatives=not args.no_alternatives, cp=args.cp,
                       cp_time_limit=args.cp_time_limit)
    template = (Path(__file__).parent / "viewer_template.html").read_text(encoding="utf-8")
    out = ROOT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(template.replace("__DATA__", json.dumps(data, separators=(",", ":"))), encoding="utf-8")
    print(f"Wrote {out} ({out.stat().st_size // 1024} KB). Open it in a browser.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
