"""E4: LNS with growth vs. greedy + SA (separate from the main pipeline).

Usage (from the repository root, after a baseline run):

    python -m src.lns_experiment                      # 20 seeds, about 10 min
    python -m src.lns_experiment --seeds 3            # quick check
    python -m src.lns_experiment --scale 5 --out results/e4_lns_x5   # both 5x longer

It reuses the baseline's plant counts (capacity N per bed), so no new
capacity search is needed. For each bed and seed it runs greedy, SA
(20,000 iterations), LNS without growth and LNS with growth, all from
the same greedy start. LNS settings come from [lns] in the config; the
yes/no switch there (enabled) is NOT needed for this experiment.

Output in results/e4_lns/: records.csv, layouts/, e4.md (H4, H5 tables),
proportions.csv, figures/map_<bed>_seed0.png.
"""

from __future__ import annotations

import argparse
import time
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

from .analysis import _one_sided, effect_label, holm, rank_biserial
from .experiments import AnnealingSettings, RunOutput, run_experiments
from .lns import LNSSettings
from .plots import comparison_map
from .reanalyze import proportions_vs_supplied
from .analysis import bootstrap_median_ci
from .report_figures import ROOT, Setup
from .rules import RuleContext


def h4_table(records: pd.DataFrame) -> pd.DataFrame:
    """H4: LNS (same N, same time) reaches a lower score than SA."""
    rows = []
    for bed, f in records.groupby("geometry", sort=False):
        p = f.pivot(index="seed", columns="method", values="energy")
        rt = f.pivot(index="seed", columns="method", values="runtime_s")
        imp = f.pivot(index="seed", columns="method", values="improvement")
        sa, lns = p["greedy_sa"].to_numpy(), p["greedy_lns"].to_numpy()
        r = rank_biserial(sa, lns)
        rows.append({
            "bed": bed, "seeds": len(p),
            "median_I_sa": float(imp["greedy_sa"].median()),
            "median_I_lns": float(imp["greedy_lns"].median()),
            "CI95_I_lns": "[{:.3f}, {:.3f}]".format(*bootstrap_median_ci(imp["greedy_lns"])),
            "lns_better_share": float(np.mean(lns < sa - 1e-12)),
            "p": _one_sided(sa, lns), "effect_r": r, "effect": effect_label(r),
            "median_runtime_sa_s": float(rt["greedy_sa"].median()),
            "median_runtime_lns_s": float(rt["greedy_lns"].median()),
        })
    table = pd.DataFrame(rows)
    table["p_holm"] = holm(table["p"].tolist())
    table["H4_supported"] = (table["median_I_lns"] > table["median_I_sa"]) & (table["p_holm"] < 0.05) \
        & (table["lns_better_share"] >= 0.75)
    return table


def h5_table(records: pd.DataFrame, proportions: pd.DataFrame) -> pd.DataFrame:
    """H5: with growth, LNS places more plants than the greedy capacity."""
    rows = []
    for bed, f in records.groupby("geometry", sort=False):
        g = f[f.method == "greedy_lns_growth"]
        n0 = int(f[f.method == "greedy_constrained"].plants_placed.iloc[0])
        gain = g.plants_placed.to_numpy() - n0
        worst_pp = float(proportions.loc[("capacity_N", bed, "greedy_lns_growth"), "max_share_pp"])
        rows.append({
            "bed": bed, "capacity_N0": n0,
            "median_N_final": float(np.median(g.plants_placed)),
            "min_N_final": int(g.plants_placed.min()), "max_N_final": int(g.plants_placed.max()),
            "median_gain_plants": float(np.median(gain)),
            "median_gain_pct": float(np.median(gain) / n0 * 100),
            "share_seeds_grown": float(np.mean(gain > 0)),
            "worst_max_share_pp": worst_pp,
            "violations": int(g.hard_violations.sum()),
        })
    table = pd.DataFrame(rows)
    table["H5_supported"] = (table.median_gain_plants > 0) & (table.violations == 0) & (table.worst_max_share_pp < 1.0)
    return table


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--baseline", default="results/baseline")
    parser.add_argument("--config", default="config/example_C.toml")
    parser.add_argument("--out", default="results/e4_lns")
    parser.add_argument("--seeds", type=int, default=20)
    parser.add_argument("--scale", type=float, default=1.0,
                        help="multiply both budgets (SA iterations and LNS rebuilds), e.g. 5")
    args = parser.parse_args(argv)

    setup = Setup(ROOT / args.baseline)
    config = tomllib.loads((ROOT / args.config).read_text(encoding="utf-8"))
    lns_cfg = {k: v for k, v in config.get("lns", {}).items() if k != "enabled"}
    lns_cfg["iterations"] = int(round(lns_cfg.get("iterations", 200) * args.scale))
    lns = LNSSettings(**{**lns_cfg, "growth": True})
    opt = dict(config["optimization"])
    opt["iterations"] = int(round(opt["iterations"] * args.scale))
    annealing = AnnealingSettings(**opt)
    seeds = list(range(args.seeds))
    out = ROOT / args.out
    (out / "layouts").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(exist_ok=True)
    for name in ("config.toml", "run_inputs.json", "plant_list.txt"):
        if (setup.run_dir / name).exists():
            (out / name).write_text((setup.run_dir / name).read_text(encoding="utf-8"), encoding="utf-8")
    (out / "masks").mkdir(exist_ok=True)
    from .geometry import write_mask_csv
    for bed in setup.beds:
        write_mask_csv(setup.geometry(bed).mask, out / "masks" / f"{bed}.csv")
    (out / "lns_settings.txt").write_text(f"{lns}\n", encoding="utf-8")

    geometries = {b: setup.geometry(b) for b in setup.beds}
    output = RunOutput()
    started = time.perf_counter()
    run_experiments(
        geometries, setup.taxa, setup.plant_lists, setup.spacing, setup.structural,
        seeds=seeds, weights=setup.weights, annealing=annealing, output=output,
        methods=("constrained", "sa"), experiment="capacity_N",
        functional_types=setup.functional_types, lns=lns, supplied_counts=setup.counts,
        progress=lambda g, s: print(f"  {g} seed {s} done ({time.perf_counter() - started:.0f}s)", flush=True),
    )
    records = pd.DataFrame([r.as_dict() for r in output.records])
    records.to_csv(out / "records.csv", index=False)
    for (bed, seed, method), layout in output.layouts.items():
        pd.DataFrame({"x_m": layout.positions_m[:, 0], "y_m": layout.positions_m[:, 1], "taxon": layout.taxa}) \
            .to_csv(out / "layouts" / f"{bed}_seed{seed}_{method}.csv", index=False)
    (out / "plant_counts.csv").write_text((setup.run_dir / "plant_counts.csv").read_text(encoding="utf-8"), encoding="utf-8")

    proportions = proportions_vs_supplied(out, setup.counts)
    proportions.to_csv(out / "proportions.csv")
    h4 = h4_table(records[records.method.isin(["greedy_sa", "greedy_lns"])])
    h5 = h5_table(records, proportions)
    terms = (records.groupby(["geometry", "method"], sort=False)
             [["plants_placed", "energy", "grouping", "height_structure", "local_flowering",
               "structural_plants", "runtime_s"]].median())
    fmt = dict(index=False, floatfmt=".4g")
    text = [
        f"# E4: LNS with growth vs. greedy + SA ({len(seeds)} seeds per bed, budget x{args.scale:g}: "
        f"SA {annealing.iterations} iterations, LNS {lns.iterations} rebuilds)",
        f"LNS settings: {lns}",
        "## H4: LNS vs. SA, same plants, about the same time\n\n"
        "One-sided paired Wilcoxon (SA score > LNS score), Holm across beds, rank-biserial r.\n\n"
        + h4.to_markdown(**fmt),
        "## H5: growth beyond the greedy capacity\n\n"
        "Plants placed by LNS with growth vs. the capacity N0 from the baseline; proportions vs. "
        "the supplied list (worst run, percentage points).\n\n" + h5.to_markdown(**fmt),
        "Note: scores of plans with different numbers of plants are not directly comparable "
        "(the rules are averages over plants and groups), so H4 compares only plans with the same N.",
        f"## Hard-constraint violations\n\nTotal over all {len(records)} runs: {int(records.hard_violations.sum())}",
        "## Median results per method\n\n" + terms.to_markdown(floatfmt=".4f"),
    ]
    (out / "e4.md").write_text("\n\n".join(text) + "\n", encoding="utf-8")

    for bed in setup.beds:
        layouts = {label: output.layouts[(bed, seeds[0], m)] for label, m in (
            ("Greedy", "greedy_constrained"), ("Greedy + SA", "greedy_sa"),
            ("LNS", "greedy_lns"), ("LNS with growth", "greedy_lns_growth"))}
        context = setup.context(bed)
        comparison_map(out / "figures" / f"map_{bed}_seed{seeds[0]}.png", layouts, context,
                       f"{bed}, seed {seeds[0]}: N = {', '.join(str(len(l.taxa)) for l in layouts.values())}")
    print(f"\nDone in {time.perf_counter() - started:.0f}s. Results: {out}\n")
    print((out / "e4.md").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
