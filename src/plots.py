"""Planting maps and result charts (static matplotlib figures for the report)."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402

from .geometry import GridGeometry  # noqa: E402
from .rules import Layout, RuleContext  # noqa: E402

# One-hue ordinal ramp (blue 250 -> 700) for bloom start month.
BLUES = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf",
         "#1c5cab", "#184f95", "#104281", "#0d366b"]
INK, MUTED, GRID = "#1f1f1d", "#6b6a66", "#d9d8d4"
SERIES = "#2a78d6"
MONTH_ABBR = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def _style(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8)


def plot_layout(ax, layout: Layout, context: RuleContext, title: str) -> None:
    """Discs of radius d_i/2 coloured by bloom start month; dot size = height."""
    geometry: GridGeometry = context.geometry
    cs = geometry.cell_size_m
    rows, cols = geometry.shape
    ax.imshow(
        np.where(geometry.mask, np.nan, 1.0), origin="lower", cmap=ListedColormap(["#e7e6e2"]),
        extent=(-cs / 2, cols * cs - cs / 2, -cs / 2, rows * cs - cs / 2),
    )
    months = sorted(context.season)
    picks = np.linspace(0, len(BLUES) - 1, len(months)).round().astype(int)
    colors = [BLUES[i] for i in picks]
    color_of = {m: colors[i] for i, m in enumerate(months)}
    heights = [context.traits[n].height_cm for n in layout.taxa]
    finite = [h for h in heights if np.isfinite(h)]
    hmax = max(finite) if finite else 1.0
    for (x, y), name, h in zip(layout.positions_m, layout.taxa, heights):
        trait = context.traits[name]
        start = min(trait.bloom_months & context.season, default=None)
        face = color_of.get(start, "#c9c8c4")
        ax.add_patch(Circle((x, y), trait.spacing_m / 2, facecolor=face, edgecolor="white",
                            linewidth=0.6, alpha=0.9))
        if np.isfinite(h):
            ax.plot(x, y, "o", ms=1.5 + 4.5 * h / hmax, color="white", mec=INK, mew=0.3)
    ax.set_xlim(-cs / 2, cols * cs - cs / 2)
    ax.set_ylim(-cs / 2, rows * cs - cs / 2)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    ax.set_xlabel("x (m)", fontsize=8, color=MUTED)
    _style(ax)
    return color_of


def comparison_map(path: Path, layouts: Mapping[str, Layout], context: RuleContext, suptitle: str) -> None:
    fig, axes = plt.subplots(1, len(layouts), figsize=(3.2 * len(layouts) + 1.2, 6.2))
    axes = np.atleast_1d(axes)
    color_of = {}
    for ax, (title, layout) in zip(axes, layouts.items()):
        color_of = plot_layout(ax, layout, context, title)
    axes[0].set_ylabel("y (m)", fontsize=8, color=MUTED)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=8, color=c) for c in color_of.values()]
    fig.legend(handles, [MONTH_ABBR[m - 1] for m in color_of], title="Bloom start",
               loc="center right", fontsize=8, title_fontsize=8, frameon=False)
    fig.suptitle(suptitle + "  (disc = planting distance, white dot size = height, grey = not plantable)",
                 fontsize=9, color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 0.88, 0.96))
    fig.savefig(path, dpi=160)
    plt.close(fig)


def improvement_chart(path: Path, records: pd.DataFrame) -> None:
    """Relative improvement I of SA over its greedy start, one dot per seed."""
    sa = records[records.method == "greedy_sa"]
    geometries = list(dict.fromkeys(sa.geometry))
    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    rng = np.random.default_rng(0)
    for i, g in enumerate(geometries):
        values = sa[sa.geometry == g].improvement.to_numpy() * 100
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(values)), values, s=22, color=SERIES,
                   edgecolor="white", linewidth=0.8, zorder=3)
        median = np.median(values)
        ax.plot([i - 0.25, i + 0.25], [median, median], color=INK, lw=2, zorder=4)
        ax.annotate(f"median {median:.1f}%", (i + 0.28, median), fontsize=8, color=INK, va="center")
    ax.axhline(0, color=GRID, lw=1)
    ax.set_xticks(range(len(geometries)), geometries)
    ax.set_xlim(-0.5, len(geometries) - 0.1)
    ax.set_ylabel("Improvement over greedy start (%)", fontsize=8, color=MUTED)
    ax.set_title("E2: Simulated Annealing vs. its greedy start (one dot per seed)",
                 fontsize=9, color=INK, loc="left")
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def trace_chart(path: Path, trace, title: str) -> None:
    trace = np.asarray(trace, dtype=float)
    fig, ax = plt.subplots(figsize=(5.5, 3.0))
    ax.plot(trace[:, 0], trace[:, 2], color="#9ec5f4", lw=1.5, label="current")
    ax.plot(trace[:, 0], trace[:, 3], color="#1c5cab", lw=2, label="best so far")
    ax.set_xlabel("Iteration", fontsize=8, color=MUTED)
    ax.set_ylabel("Energy", fontsize=8, color=MUTED)
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    ax.legend(fontsize=8, frameon=False)
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def monthly_coverage_chart(path: Path, coverage: pd.DataFrame) -> None:
    """Share of occupied blocks with flowers per month: greedy vs. SA."""
    if coverage.empty:
        return
    frame = coverage.reset_index()
    frame = frame[frame.experiment == "capacity_N"]
    order = {"rectangle": 0, "path": 1, "hole": 2}
    geometries = sorted(dict.fromkeys(frame.geometry), key=lambda g: order.get(g, 9))
    months = [c for c in coverage.columns]
    fig, axes = plt.subplots(1, len(geometries), figsize=(3.4 * len(geometries), 3.0), sharey=True)
    axes = np.atleast_1d(axes)
    # Greedy is drawn as a wide band under SA, so identical lines stay visible.
    styles = {
        "greedy_random": dict(color="#d9d8d4", lw=1.5, ls="--", marker="o", ms=3, label="Greedy, random order"),
        "greedy_constrained": dict(color="#9ec5f4", lw=6, solid_capstyle="round", label="Greedy (constrained)"),
        "greedy_sa": dict(color=SERIES, lw=1.8, marker="o", ms=4, label="Greedy + SA"),
    }
    for ax, geometry in zip(axes, geometries):
        for method, style in styles.items():
            row = frame[(frame.geometry == geometry) & (frame.method == method)]
            if len(row):
                values = row[months].to_numpy(dtype=float)[0] * 100
                ax.plot(range(len(months)), values, **style)
        ax.set_xticks(range(len(months)), months, fontsize=7)
        ax.set_ylim(0, 105)
        ax.set_title(geometry, fontsize=9, color=INK, loc="left")
        ax.yaxis.grid(True, color=GRID, lw=0.5)
        _style(ax)
    axes[0].set_ylabel("Blocks with flowers (%)", fontsize=8, color=MUTED)
    axes[-1].legend(fontsize=8, frameon=False, loc="lower center")
    fig.suptitle("Monthly flowering coverage: share of bed blocks with a plant in bloom (median of 20 seeds). "
                 "Greedy and SA overlap; April and October are limited by the plant list.",
                 fontsize=9, color=INK, x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(path, dpi=160)
    plt.close(fig)
