"""Command-line entry point: capacity search -> E1/E2 -> results folder.

Usage (from the repository root):

    python -m src.run                         # full run from config/example_C.toml
    python -m src.run --quick                 # 3 seeds, 2,000 SA iterations
    python -m src.run --config other.toml --out results/my_run
    python -m src.run --variant pair_max      # E3 variant from [variants.*]
    python -m src.run --list A                # another plant list from [lists.*]

A variant changes one modeling choice and runs capacity + E2 only.

Outputs in the results folder: records.csv, capacity.csv, hypotheses.md,
layouts/*.csv, figures/*.png and a copy of the configuration.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
import tomllib
from datetime import datetime
from pathlib import Path

import pandas as pd

from .analysis import package_versions
from .reanalyze import write_hypotheses
from .lns import LNSSettings
from .capacity import counts_for_total, spacing_map
from .experiments import (
    AnnealingSettings,
    RunOutput,
    capacity_for_geometry,
    layout_stability,
    run_experiments,
)
from .geometry import resolve_geometry, taxa_that_cannot_fit, write_mask_csv
from .pilot import prepare_exclusion_pilot
from .plant_data import load_plant_list
from .plots import comparison_map, improvement_chart, monthly_coverage_chart, trace_chart
from .rules import RuleContext, RuleWeights

ROOT = Path(__file__).resolve().parents[1]
MONTH_ABBR = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def monthly_coverage_table(records: pd.DataFrame) -> pd.DataFrame:
    """Median monthly coverage per experiment, geometry and method."""
    rows = []
    for _, r in records[records.feasible & (records.monthly_coverage.fillna("") != "")].iterrows():
        for item in r.monthly_coverage.split(";"):
            month, share = item.split(":")
            rows.append({"experiment": r.experiment, "geometry": r.geometry, "method": r.method,
                         "month": MONTH_ABBR[int(month) - 1], "order": int(month), "share": float(share)})
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    table = frame.groupby(["experiment", "geometry", "method", "order", "month"]).share.median().unstack(["order", "month"])
    table.columns = [month for _, month in table.columns]
    return table


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="config/example_C.toml")
    parser.add_argument("--out", default=None, help="results folder (default: results/<timestamp>)")
    parser.add_argument("--quick", action="store_true", help="3 seeds and 2,000 SA iterations")
    parser.add_argument("--geometries", nargs="*", default=None)
    parser.add_argument("--variant", default=None, help="name of a [variants.<name>] block (E3)")
    parser.add_argument("--list", dest="plant_list", default=None,
                        help="name of a [lists.<name>] block (default: [inputs], list C)")
    args = parser.parse_args(argv)

    config_path = (ROOT / args.config) if not Path(args.config).is_absolute() else Path(args.config)
    config = tomllib.loads(config_path.read_text(encoding="utf-8"))
    variant = {}
    if args.variant:
        variant = config.get("variants", {})[args.variant]
        print(f"E3 variant {args.variant}: {variant}")
    out = Path(args.out) if args.out else ROOT / config["outputs"]["results_dir"] / datetime.now().strftime("%Y%m%d_%H%M%S")
    out.mkdir(parents=True, exist_ok=True)
    (out / "layouts").mkdir(exist_ok=True)
    (out / "figures").mkdir(exist_ok=True)
    shutil.copy(config_path, out / "config.toml")
    if args.variant:
        (out / "variant.txt").write_text(f"{args.variant}: {variant}\n", encoding="utf-8")
    if args.quick:
        (out / "quick.txt").write_text("quick run: 3 seeds, 2,000 SA iterations\n", encoding="utf-8")

    project, inputs = config["project"], dict(config["inputs"])
    list_name = args.plant_list or inputs.get("list_name", "C")
    if args.plant_list:
        inputs.update(config.get("lists", {})[args.plant_list])
        print(f"Plant list {args.plant_list}: {inputs['traits_csv']}")
    (out / "plant_list.txt").write_text(list_name + "\n", encoding="utf-8")
    # The exact inputs of this run, so later analysis (figures, viewer,
    # reanalyze) reloads the same plant list, also for --list runs.
    (out / "run_inputs.json").write_text(json.dumps({"list_name": list_name, "inputs": inputs}, indent=2),
                                         encoding="utf-8")
    plant_list = load_plant_list(inputs, ROOT)
    taxa, counts = plant_list.taxa, dict(plant_list.quantities)
    excluded = set(config.get("pilot", {}).get("exclude_taxa", [])) | set(variant.get("exclude_taxa", []))
    if excluded:
        taxa, counts = prepare_exclusion_pilot(taxa, counts, excluded_taxa=excluded)
        print(f"PILOT: excluding {sorted(excluded)} ({sum(counts.values())} listed plants)")
    fallbacks = {**config.get("spacing_fallbacks_cm", {}), **variant.get("spacing_fallbacks_cm", {})}
    spacing = spacing_map(
        taxa, fallbacks_cm=fallbacks, trait=variant.get("spacing_trait", "Pflanzabstand von")
    )
    structural = plant_list.structural & set(counts)
    functional_types = plant_list.functional_types
    (out / "versions.txt").write_text(package_versions(), encoding="utf-8")
    weights = RuleWeights(**{**config.get("weights", {}), **variant.get("weights", {})})
    pair_rule = variant.get("pair_rule", config.get("model", {}).get("pair_rule", "mean"))
    hard_factor = float(variant.get("hard_spacing_factor", config.get("model", {}).get("hard_spacing_factor", 1.0)))
    experiments_cfg = config.get("experiments", {})
    lns_cfg = dict(config.get("lns", {}))
    # Yes/no switch for the new algorithm: [lns] enabled = true adds LNS as
    # a third method next to greedy and SA. Off by default.
    lns_settings = None
    if lns_cfg.pop("enabled", False) and not variant:
        lns_settings = LNSSettings(**lns_cfg)
        print(f"LNS enabled: {lns_settings}")

    seeds = config["randomness"]["seeds"]
    capacity_seeds = config["randomness"].get("capacity_seeds", seeds)
    opt = {**config["optimization"], **{k: v for k, v in variant.items() if k in ("shift_radius_cells", "group_shift_cells", "iterations")}}
    if args.quick:
        seeds, capacity_seeds = seeds[:3], capacity_seeds[:3]
        opt["iterations"] = 2_000
        if lns_settings is not None:  # shorten LNS the same way as SA (1/10)
            from dataclasses import replace as _replace
            lns_settings = _replace(lns_settings, iterations=max(10, lns_settings.iterations // 10))
    annealing = AnnealingSettings(**opt)
    geometry_names = args.geometries or config.get("geometries", {}).get("names", ["rectangle", "path", "hole"])
    cell = variant.get("cell_size_m", project["cell_size_m"])
    geometries = {name: resolve_geometry(name, cell, config.get("areas", {}), ROOT) for name in geometry_names}
    (out / "masks").mkdir(exist_ok=True)
    for name, geometry in geometries.items():  # the exact beds of this run
        write_mask_csv(geometry.mask, out / "masks" / f"{name}.csv")
    target = project["target_plants"]

    # RQ2: capacity per geometry.
    started = time.perf_counter()
    capacity_rows, plant_lists = [], {}
    for name, geometry in geometries.items():
        too_wide = taxa_that_cannot_fit(geometry, {t: spacing[t] for t in counts})
        if too_wide:
            print(f"WARNING: bed '{name}' is too narrow for {', '.join(too_wide)} (half the planting distance "
                  f"is more than the widest spot, {geometry.clearance_m.max():.2f} m). The capacity of this bed "
                  "stops where the plant list asks for the first of these plants.", flush=True)
        result = capacity_for_geometry(
            geometry, taxa, counts, spacing, structural,
            seeds=capacity_seeds, target=target, weights=weights, pair_rule=pair_rule,
            hard_spacing_factor=hard_factor, functional_types=functional_types,
        )
        plant_lists[name] = counts_for_total(counts, result.capacity)
        capacity_rows.append({
            "geometry": name,
            "plantable_m2": geometry.plantable_cells * cell**2,
            "capacity_N": result.capacity,
            "target_N": target,
            "checks": " ".join(f"{n}:{'ok' if ok else 'fail'}" for n, ok in result.checks),
        })
        print(f"capacity {name}: N = {result.capacity}  ({time.perf_counter() - started:.0f}s)", flush=True)
    capacity = pd.DataFrame(capacity_rows)
    capacity.to_csv(out / "capacity.csv", index=False)
    lists = pd.DataFrame(plant_lists).fillna(0).astype(int)
    lists.index.name = "taxon"
    lists.to_csv(out / "plant_counts.csv")

    # E1 + E2.
    output = RunOutput()
    progress = lambda g, s: print(f"  {g} seed {s} done ({time.perf_counter() - started:.0f}s)", flush=True)
    run_experiments(
        geometries, taxa, plant_lists, spacing, structural,
        seeds=seeds, weights=weights, annealing=annealing, output=output, progress=progress,
        pair_rule=pair_rule, hard_spacing_factor=hard_factor, plant_list=list_name,
        functional_types=functional_types, lns=lns_settings, supplied_counts=dict(counts),
        restarts=variant.get("restarts", 0) if variant else experiments_cfg.get("restarts", 0),
        methods=("constrained", "sa") if variant else ("constrained", "random", "sa"),
        experiment="capacity_N",
    )
    if not variant and experiments_cfg.get("e1_at_supplied_list", False):
        # E1 and E2 again at the supplied list size (proposal alternative:
        # "quantities of the supplied list"), where random order can succeed.
        supplied_output = RunOutput()
        run_experiments(
            geometries, taxa, dict(counts), spacing, structural,
            seeds=seeds, weights=weights, annealing=annealing, output=supplied_output,
            pair_rule=pair_rule, hard_spacing_factor=hard_factor, plant_list=list_name,
            functional_types=functional_types,
            methods=("constrained", "random", "sa"), experiment="supplied_N",
        )
        output.records.extend(supplied_output.records)
        for (geometry, seed, method), layout in supplied_output.layouts.items():
            output.layouts[(f"{geometry}_suppliedN", seed, method)] = layout
    records = pd.DataFrame([r.as_dict() for r in output.records])
    records.to_csv(out / "records.csv", index=False)
    for (geometry, seed, method), layout in output.layouts.items():
        pd.DataFrame({
            "x_m": layout.positions_m[:, 0], "y_m": layout.positions_m[:, 1], "taxon": layout.taxa,
        }).to_csv(out / "layouts" / f"{geometry}_seed{seed}_{method}.csv", index=False)

    stability = pd.DataFrame(layout_stability(output))
    stability.to_csv(out / "stability.csv", index=False)
    coverage = monthly_coverage_table(records)
    coverage.to_csv(out / "monthly_coverage.csv")
    write_hypotheses(out)  # all tables: see src/reanalyze.py

    # Figures: maps for the first seed, improvement chart, SA trace.
    first = seeds[0]
    for name, geometry in geometries.items():
        context = RuleContext.build(geometry, taxa, plant_lists[name], spacing, structural, weights=weights)
        layouts = {
            label: output.layouts[(name, first, method)]
            for label, method in (("Greedy (constrained)", "greedy_constrained"), ("Greedy + SA", "greedy_sa"))
            if (name, first, method) in output.layouts
        }
        comparison_map(out / "figures" / f"map_{name}_seed{first}.png", layouts, context,
                       f"{name}, N = {sum(plant_lists[name].values())}, seed {first}")
        if (name, first) in output.traces:
            trace_chart(out / "figures" / f"trace_{name}_seed{first}.png", output.traces[(name, first)],
                        f"SA energy, {name}, seed {first}")
    improvement_chart(out / "figures" / "improvement.png", records[records.experiment == "capacity_N"])
    monthly_coverage_chart(out / "figures" / "monthly_coverage.png", coverage)

    print(f"\nDone in {time.perf_counter() - started:.0f}s. Results: {out}")
    print((out / "hypotheses.md").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
