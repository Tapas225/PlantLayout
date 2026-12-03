"""Rebuild the analysis of finished runs from their saved files (no rerun).

Usage (from the repository root):

    python -m src.reanalyze results/baseline results/e3_*

For each folder it reads records.csv, the layouts, capacity.csv,
stability.csv and the saved config.toml, recomputes every table
(hypotheses, area comparison, effect sizes, runtime, proportions, season
profile) and rewrites hypotheses.md. The plans and scores are not changed.
"""

from __future__ import annotations

import json
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .analysis import (
    fallback_share,
    add_effect_sizes,
    area_comparison,
    hypothesis_tables,
    runtime_table,
    season_profile,
)
from .capacity import spacing_map
from .geometry import build_geometry
from .pilot import prepare_exclusion_pilot
from .plant_data import load_plant_list
from .geometry import resolve_geometry
from .rules import RuleContext, RuleWeights

ROOT = Path(__file__).resolve().parents[1]
MONTHS = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def run_inputs(run_dir: Path) -> dict:
    """The plant-list inputs a run used: run_inputs.json (written by every
    run since 2026-11-21), else the [inputs] of its saved config."""
    saved = run_dir / "run_inputs.json"
    if saved.exists():
        return json.loads(saved.read_text(encoding="utf-8"))["inputs"]
    config = tomllib.loads((run_dir / "config.toml").read_text(encoding="utf-8"))
    return dict(config["inputs"])


@dataclass
class RunSettings:
    """Every setting needed to rebuild the rule model of a finished run."""

    taxa: dict
    counts: dict  # supplied list after exclusions
    spacing: dict
    structural: set
    functional_types: dict
    weights: RuleWeights
    pair_rule: str
    hard_spacing_factor: float
    cell_size_m: float
    variant: str
    excluded: list
    beds: list
    plant_lists: dict
    areas: dict
    restarts: int
    inputs: dict

    def geometry(self, run_dir: Path, bed: str):
        return resolve_geometry(bed, self.cell_size_m, self.areas, ROOT, mask_dir=run_dir / "masks")

    def context(self, run_dir: Path, bed: str) -> RuleContext:
        return RuleContext.build(
            self.geometry(run_dir, bed), self.taxa, self.plant_lists[bed], self.spacing, self.structural,
            weights=self.weights, pair_rule=self.pair_rule, hard_spacing_factor=self.hard_spacing_factor,
            functional_types=self.functional_types,
        )


def load_run(run_dir: Path) -> RunSettings:
    """Rebuild the settings of a finished run from its folder (config copy,
    variant, run_inputs.json, plant_counts.csv, masks/)."""
    config = tomllib.loads((run_dir / "config.toml").read_text(encoding="utf-8"))
    counts, taxa, spacing, structural, variant_name, excluded = supplied_list(run_dir)
    variant = config.get("variants", {}).get(variant_name, {}) if variant_name else {}
    model = config.get("model", {})
    lists = pd.read_csv(run_dir / "plant_counts.csv", index_col=0)
    return RunSettings(
        taxa=taxa, counts=counts, spacing=spacing, structural=structural,
        functional_types=load_plant_list(run_inputs(run_dir), ROOT).functional_types,
        weights=RuleWeights(**{**config.get("weights", {}), **variant.get("weights", {})}),
        pair_rule=variant.get("pair_rule", model.get("pair_rule", "mean")),
        hard_spacing_factor=float(variant.get("hard_spacing_factor", model.get("hard_spacing_factor", 1.0))),
        cell_size_m=float(variant.get("cell_size_m", config["project"]["cell_size_m"])),
        variant=variant_name, excluded=excluded, beds=list(lists.columns),
        plant_lists={g: lists[g].to_dict() for g in lists.columns}, areas=config.get("areas", {}),
        restarts=int(variant.get("restarts", config.get("experiments", {}).get("restarts", 0))),
        inputs=run_inputs(run_dir),
    )


def supplied_list(run_dir: Path) -> tuple[dict, dict, dict, set, str]:
    """Supplied counts (after exclusions), taxa, spacing, structural, variant."""
    config = tomllib.loads((run_dir / "config.toml").read_text(encoding="utf-8"))
    variant_name, variant = "", {}
    if (run_dir / "variant.txt").exists():
        variant_name = (run_dir / "variant.txt").read_text(encoding="utf-8").split(":")[0]
        variant = config.get("variants", {}).get(variant_name, {})
    plant_list = load_plant_list(run_inputs(run_dir), ROOT)
    excluded = set(config.get("pilot", {}).get("exclude_taxa", [])) | set(variant.get("exclude_taxa", []))
    taxa, counts = plant_list.taxa, dict(plant_list.quantities)
    if excluded:
        taxa, counts = prepare_exclusion_pilot(taxa, counts, excluded_taxa=excluded)
    fallbacks = {**config.get("spacing_fallbacks_cm", {}), **variant.get("spacing_fallbacks_cm", {})}
    spacing = spacing_map(taxa, fallbacks_cm=fallbacks, trait=variant.get("spacing_trait", "Pflanzabstand von"))
    structural = plant_list.structural & set(counts)
    return counts, taxa, spacing, structural, variant_name, sorted(excluded)


def proportions_vs_supplied(run_dir: Path, supplied: dict) -> pd.DataFrame:
    """How far each plan's taxon shares are from Marco's supplied list.

    total_variation = half the sum of absolute share differences;
    max_share_pp = largest difference of one taxon, in percentage points.
    """
    total = sum(supplied.values())
    rows = []
    for path in sorted((run_dir / "layouts").glob("*.csv")):
        stem = path.stem
        bed, rest = stem.split("_seed", 1)
        seed, method = rest.split("_", 1)
        taxa = pd.read_csv(path).taxon
        n = len(taxa)
        if not n:
            continue
        share = taxa.value_counts() / n
        diff = np.array([share.get(t, 0.0) - c / total for t, c in supplied.items()])
        experiment = "supplied_N" if bed.endswith("_suppliedN") else "capacity_N"
        rows.append(dict(experiment=experiment, geometry=bed.replace("_suppliedN", ""), seed=int(seed),
                         method=method, plants=n, total_variation=np.abs(diff).sum() / 2,
                         max_share_pp=np.abs(diff).max() * 100))
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    return (frame.groupby(["experiment", "geometry", "method"], sort=False)
            .agg(plants=("plants", "max"), total_variation=("total_variation", "max"),
                 max_share_pp=("max_share_pp", "max")))


def write_hypotheses(run_dir: Path) -> Path:
    records = pd.read_csv(run_dir / "records.csv")
    capacity = pd.read_csv(run_dir / "capacity.csv")
    stability = pd.read_csv(run_dir / "stability.csv") if (run_dir / "stability.csv").exists() else pd.DataFrame()
    coverage = (pd.read_csv(run_dir / "monthly_coverage.csv", index_col=[0, 1, 2])
                if (run_dir / "monthly_coverage.csv").exists() else pd.DataFrame())
    supplied, taxa, spacing, structural, variant, excluded = supplied_list(run_dir)
    lists = pd.read_csv(run_dir / "plant_counts.csv", index_col=0)
    plant_lists = {g: lists[g].to_dict() for g in lists.columns}

    tables = add_effect_sizes(records, hypothesis_tables(records))
    areas = area_comparison(records)
    runtimes = runtime_table(records)
    proportions = proportions_vs_supplied(run_dir, supplied)
    proportions.to_csv(run_dir / "proportions.csv")
    traits = RuleContext.build(build_geometry("rectangle"), taxa, supplied, spacing, structural).traits  # traits only
    season = season_profile({**plant_lists, "supplied list": supplied}, traits)
    season.to_csv(run_dir / "season_profile.csv", index=False)
    terms = (records[records.feasible & (records.experiment == "capacity_N")]
             .groupby(["geometry", "method"], sort=False)
             [["energy", "grouping", "height_structure", "local_flowering", "structural_plants",
               "spacing_term", "runtime_s"]].median())
    violations = int(records["hard_violations"].sum())

    fmt = dict(index=False, floatfmt=".4g")
    quick = ", QUICK TEST ONLY (3 seeds, short SA)" if (run_dir / "quick.txt").exists() else ""
    parts = [f"# Results (pilot{', E3 variant ' + variant if variant else ''}{quick})\n"]
    if excluded:
        parts.append(f"Excluded taxa: {', '.join(excluded)}\n")
    parts.append("## RQ2: capacity\n\n" + capacity.drop(columns="checks", errors="ignore").to_markdown(index=False))
    parts.append("## Deviation from the supplied list's proportions (RQ2, worst run)\n\n"
                 "total_variation = half the sum of absolute share differences; max_share_pp = largest "
                 "difference of one taxon's share, in percentage points.\n\n" + proportions.to_markdown(floatfmt=".3f"))
    fallbacks = fallback_share({**plant_lists, "supplied list": supplied}, taxa)
    fallbacks.to_csv(run_dir / "fallback_share.csv", index=False)
    parts.append("## Plants that depend on a fallback planting distance\n\n"
                 "Taxa without a planting distance in the trait table use the value from "
                 "`[spacing_fallbacks_cm]` in the config.\n\n" + fallbacks.to_markdown(index=False, floatfmt=".1f"))
    parts.append("## E2: H1 and H2 (greedy vs. greedy + SA)\n\n" + tables["E2_H1_H2"].to_markdown(**fmt))
    if len(areas):
        parts.append("## H1, second part: is the gain larger on the path and hole beds?\n\n"
                     "One-sided Mann-Whitney U on the improvement I, Holm correction. Kruskal-Wallis across "
                     f"all beds: p = {areas.attrs.get('kruskal_p', float('nan')):.4g}\n\n" + areas.to_markdown(**fmt))
    parts.append("Effect size r = rank-biserial correlation (|r| >= 0.5 large, >= 0.3 medium, >= 0.1 small).")
    if len(tables["E1_H3"]):
        parts.append("## E1: H3 (insertion order)\n\n" + tables["E1_H3"].to_markdown(**fmt))
    if len(tables["restart_baseline"]):
        parts.append("## Budget check: SA vs. best of greedy restarts (same time)\n\n"
                     + tables["restart_baseline"].to_markdown(**fmt))
    if len(stability):
        parts.append("## Layout stability (mean distance between plans of different seeds, m)\n\n"
                     + stability.to_markdown(index=False, floatfmt=".3f"))
    parts.append(f"## Hard-constraint violations\n\nTotal over all {len(records)} runs: {violations}")
    if len(coverage):
        parts.append("## Monthly flowering coverage (median share of occupied blocks with flowers)\n\n"
                     + coverage.to_markdown(floatfmt=".2f"))
    order = [m for m in MONTHS if m in set(season.month)]
    parts.append("## Season-wide flowering (reported only; fixed by the plant list)\n\n"
                 + season.pivot(index="month", columns="bed", values="taxa_in_bloom").reindex(order).to_markdown()
                 + "\n\nTaxa in bloom per month. Share of plants in bloom: season_profile.csv.")
    parts.append("## Median energy terms (capacity N)\n\n" + terms.to_markdown(floatfmt=".4f"))
    parts.append("## Runtime (median seconds per run)\n\n" + runtimes.to_markdown(floatfmt=".2f"))
    out = run_dir / "hypotheses.md"
    out.write_text("\n\n".join(parts) + "\n", encoding="utf-8")
    return out


def main(argv: list[str] | None = None) -> int:
    dirs = [Path(a) for a in (argv if argv is not None else sys.argv[1:])]
    for run_dir in dirs:
        if (run_dir / "records.csv").exists():
            print(f"rewrote {write_hypotheses(run_dir)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
