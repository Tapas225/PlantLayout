"""Statistics for the hypotheses H1-H3 (paired Wilcoxon tests, Holm)."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import binomtest, wilcoxon


def holm(p_values: list[float]) -> list[float]:
    """Holm-Bonferroni adjusted p-values (same order as the input)."""
    order = np.argsort(p_values)
    m = len(p_values)
    adjusted = np.empty(m)
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p_values[index]))
        adjusted[index] = running
    return adjusted.tolist()


def _one_sided(x: np.ndarray, y: np.ndarray) -> float:
    """p-value for H_a: x > y (paired). 1.0 when all differences are zero."""
    if len(x) == 0 or np.allclose(x - y, 0):
        return 1.0
    return float(wilcoxon(x, y, alternative="greater", zero_method="wilcox").pvalue)


def mcnemar_exact(fail_a: np.ndarray, fail_b: np.ndarray) -> float:
    """One-sided exact McNemar test, H_a: b fails more often than a."""
    only_b = int(np.sum(~fail_a & fail_b))
    only_a = int(np.sum(fail_a & ~fail_b))
    if only_a + only_b == 0:
        return 1.0
    return float(binomtest(only_b, only_a + only_b, 0.5, alternative="greater").pvalue)


def bootstrap_median_ci(values, level: float = 0.95, resamples: int = 10_000,
                        seed: int = 12345) -> tuple[float, float]:
    """Percentile bootstrap confidence interval of the median.

    Resamples the runs with replacement, takes the median of each resample
    and returns the (1-level)/2 and (1+level)/2 percentiles. A fixed seed
    keeps the interval reproducible. (Promised in the proposal: improvements
    are summarized by median, IQR and bootstrap confidence interval.)"""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan"), float("nan")
    if len(x) == 1:
        return float(x[0]), float(x[0])
    rng = np.random.default_rng(seed)
    medians = np.median(x[rng.integers(0, len(x), size=(resamples, len(x)))], axis=1)
    alpha = (1 - level) / 2
    low, high = np.quantile(medians, [alpha, 1 - alpha])
    return float(low), float(high)


def hypothesis_tables(records: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """H1/H2 (E2), H3 (E1) and the restart budget check."""
    rows_e2, rows_e1, rows_rs = [], [], []
    for (experiment, geometry), frame in records.groupby(["experiment", "geometry"], sort=False):
        pivot = frame.pivot(index="seed", columns="method", values="energy")
        sa = frame[frame.method == "greedy_sa"].set_index("seed")
        if len(sa):
            greedy = sa["start_energy"].to_numpy()
            final = sa["energy"].to_numpy()
            improvement = sa["improvement"].to_numpy()
            rows_e2.append({
                "experiment": experiment,
                "geometry": geometry,
                "runs": len(sa),
                "median_I": float(np.median(improvement)),
                "IQR_I": float(np.subtract(*np.percentile(improvement, [75, 25]))),
                "CI95_low_I": bootstrap_median_ci(improvement)[0],
                "CI95_high_I": bootstrap_median_ci(improvement)[1],
                "share_improved": float(np.mean(final < greedy - 1e-12)),
                "p": _one_sided(greedy, final),
            })
        restarts = frame[frame.method == "greedy_restarts"].set_index("seed")
        if len(restarts) and len(sa):
            common = sa.index.intersection(restarts.index)
            r_e, s_e = restarts.loc[common, "energy"].to_numpy(), sa.loc[common, "energy"].to_numpy()
            rows_rs.append({
                "geometry": geometry,
                "runs": len(common),
                "median_E_restarts": float(np.median(r_e)),
                "median_E_sa": float(np.median(s_e)),
                "sa_better_share": float(np.mean(s_e < r_e - 1e-12)),
                "median_gain_vs_restarts": float(np.median((r_e - s_e) / r_e)),
                "CI95_low_gain": bootstrap_median_ci((r_e - s_e) / r_e)[0],
                "CI95_high_gain": bootstrap_median_ci((r_e - s_e) / r_e)[1],
                "median_runtime_restarts_s": float(restarts.loc[common, "runtime_s"].median()),
                "median_runtime_sa_s": float(sa.loc[common, "runtime_s"].median()),
                "p_sa_better": _one_sided(r_e, s_e),
            })
        if not {"greedy_constrained", "greedy_random"} <= set(frame.method):
            continue
        failed = frame.pivot(index="seed", columns="method", values="failed_placements")
        both = pivot[["greedy_constrained", "greedy_random"]].dropna()
        fail_c = failed["greedy_constrained"].to_numpy() > 0
        fail_r = failed["greedy_random"].to_numpy() > 0
        rows_e1.append({
            "experiment": experiment,
            "N": int(frame["plants_target"].iloc[0]),
            "geometry": geometry,
            "seeds": len(failed),
            "both_feasible": len(both),
            "median_E_constrained": float(both["greedy_constrained"].median()) if len(both) else np.nan,
            "median_E_random": float(both["greedy_random"].median()) if len(both) else np.nan,
            "mean_failed_constrained": float(failed["greedy_constrained"].mean()),
            "mean_failed_random": float(failed["greedy_random"].mean()),
            "feasible_random": float((failed["greedy_random"] == 0).mean()),
            "p_energy": _one_sided(both["greedy_random"].to_numpy(), both["greedy_constrained"].to_numpy()),
            "p_failures_mcnemar": mcnemar_exact(fail_c, fail_r),
        })
    e2, e1, rs = pd.DataFrame(rows_e2), pd.DataFrame(rows_e1), pd.DataFrame(rows_rs)
    if len(e2):
        e2["p_holm"] = holm(e2["p"].tolist())
        e2["H1_supported"] = (e2["median_I"] > 0) & (e2["p_holm"] < 0.05)
        e2["H2_supported"] = e2["share_improved"] >= 0.75
    if len(e1):
        e1["p_energy_holm"] = holm(e1["p_energy"].tolist())
        e1["p_failures_holm"] = holm(e1["p_failures_mcnemar"].tolist())
    if len(rs):
        rs["p_holm"] = holm(rs["p_sa_better"].tolist())
    return {"E2_H1_H2": e2, "E1_H3": e1, "restart_baseline": rs}


# ------------------------------------------------- additions (audit 2026-11-21)

from scipy.stats import kruskal, mannwhitneyu  # noqa: E402


def rank_biserial(x: np.ndarray, y: np.ndarray) -> float:
    """Matched-pairs rank-biserial correlation for x vs. y (effect size of
    the Wilcoxon signed-rank test): +1 = x larger in every pair, 0 = no
    effect, -1 = y larger in every pair."""
    d = np.asarray(x, float) - np.asarray(y, float)
    d = d[np.abs(d) > 1e-12]
    if not len(d):
        return 0.0
    ranks = pd.Series(np.abs(d)).rank().to_numpy()
    return float((ranks[d > 0].sum() - ranks[d < 0].sum()) / ranks.sum())


def effect_label(r: float) -> str:
    a = abs(r)
    return "large" if a >= 0.5 else "medium" if a >= 0.3 else "small" if a >= 0.1 else "none"


def add_effect_sizes(records: pd.DataFrame, tables: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    """Add rank-biserial effect sizes to the E2, E1 and restart tables."""
    e2 = tables["E2_H1_H2"]
    if len(e2):
        rs = []
        for _, row in e2.iterrows():
            sa = records[(records.experiment == row.experiment) & (records.geometry == row.geometry)
                         & (records.method == "greedy_sa")]
            rs.append(rank_biserial(sa.start_energy.to_numpy(), sa.energy.to_numpy()))
        e2["effect_r"] = rs
        e2["effect"] = [effect_label(r) for r in rs]
    e1 = tables["E1_H3"]
    if len(e1):
        rs = []
        for _, row in e1.iterrows():
            f = records[(records.experiment == row.experiment) & (records.geometry == row.geometry)]
            p = f.pivot(index="seed", columns="method", values="energy")[["greedy_random", "greedy_constrained"]].dropna()
            rs.append(rank_biserial(p.greedy_random.to_numpy(), p.greedy_constrained.to_numpy()) if len(p) else np.nan)
        e1["effect_r_energy"] = rs
    rb = tables["restart_baseline"]
    if len(rb):
        rs = []
        for _, row in rb.iterrows():
            f = records[(records.geometry == row.geometry) & records.method.isin(["greedy_sa", "greedy_restarts"])
                        & (records.experiment == records.experiment.iloc[0])]
            p = f.pivot(index="seed", columns="method", values="energy").dropna()
            rs.append(rank_biserial(p.greedy_restarts.to_numpy(), p.greedy_sa.to_numpy()))
        rb["effect_r"] = rs
        rb["effect"] = [effect_label(r) for r in rs]
    return tables


def area_comparison(records: pd.DataFrame, experiment: str = "capacity_N") -> pd.DataFrame:
    """H1, second part: is the SA gain larger on the path and hole beds than
    on the rectangle? One-sided Mann-Whitney U per pair, Holm correction,
    plus a Kruskal-Wallis test across all beds."""
    sa = records[(records.experiment == experiment) & (records.method == "greedy_sa")]
    gains = {g: f.improvement.to_numpy() for g, f in sa.groupby("geometry")}
    rows = []
    if "rectangle" in gains:
        for other in ("path", "hole"):
            if other in gains:
                test = mannwhitneyu(gains[other], gains["rectangle"], alternative="greater")
                n1, n2 = len(gains[other]), len(gains["rectangle"])
                rows.append({
                    "comparison": f"{other} > rectangle",
                    "median_I_other": float(np.median(gains[other])),
                    "median_I_rectangle": float(np.median(gains["rectangle"])),
                    "p": float(test.pvalue),
                    "effect_r": float(2 * test.statistic / (n1 * n2) - 1),  # rank-biserial for U
                })
    table = pd.DataFrame(rows)
    if len(table):
        table["p_holm"] = holm(table["p"].tolist())
        table["supported"] = table["p_holm"] < 0.05
    if len(gains) >= 3:
        kw = kruskal(*gains.values())
        table.attrs["kruskal_p"] = float(kw.pvalue)
    return table


def runtime_table(records: pd.DataFrame) -> pd.DataFrame:
    """Median runtime in seconds per experiment, bed and method."""
    return (records.groupby(["experiment", "geometry", "method"], sort=False)
            .runtime_s.median().unstack("method").round(2))


def proportion_table(records: pd.DataFrame) -> pd.DataFrame:
    """Deviation of realized taxon shares from the target shares (RQ2)."""
    f = records[records.feasible]
    return (f.groupby(["experiment", "geometry", "method"], sort=False)
            [["proportion_deviation", "max_share_deviation"]].max())


def fallback_share(plant_lists: dict, taxa, trait: str = "Pflanzabstand von") -> pd.DataFrame:
    """How many plants depend on a fallback planting distance (no value in
    the trait table). Promised in the proposal: "The proportion of plants
    depending on such fallback values will be reported." """
    fallback = sorted(n for n, t in taxa.items() if not t.numeric_values(trait))
    rows = []
    for bed, counts in plant_lists.items():
        total = sum(counts.values())
        on_fallback = {n: int(counts.get(n, 0)) for n in fallback if counts.get(n, 0)}
        rows.append({
            "bed": bed, "plants": int(total), "plants_on_fallback": sum(on_fallback.values()),
            "share_%": 100 * sum(on_fallback.values()) / total if total else float("nan"),
            "taxa": ", ".join(f"{n} ({k})" for n, k in on_fallback.items()) or "none",
        })
    return pd.DataFrame(rows)


def season_profile(plant_lists: dict, traits) -> pd.DataFrame:
    """Global flowering over the season (proposal: 'only reported'): number
    of taxa and share of plants in bloom per month, per bed's plant list."""
    months = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    rows = []
    for bed, counts in plant_lists.items():
        total = sum(counts.values())
        for m in range(1, 13):
            names = [n for n, c in counts.items() if c > 0 and m in traits[n].bloom_months]
            if names:
                rows.append({"bed": bed, "month": months[m - 1], "taxa_in_bloom": len(names),
                             "share_of_plants": sum(counts[n] for n in names) / total})
    return pd.DataFrame(rows)


def package_versions() -> str:
    import platform
    import sys

    import matplotlib
    import scipy

    return (f"python {sys.version.split()[0]} ({platform.platform()})\n"
            f"numpy {np.__version__}\nscipy {scipy.__version__}\npandas {pd.__version__}\n"
            f"matplotlib {matplotlib.__version__}\n")
