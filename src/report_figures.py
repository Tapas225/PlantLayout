"""Report figures 1-6: easy-to-read pictures of how the method works.

Usage (from the repository root, after a baseline run):

    python -m src.report_figures                       # all figures
    python -m src.report_figures --geometry path --seed 3
    python -m src.report_figures --skip-capacity       # skip the slow figure 4

Figures go to results/report_figures/ (PNG, 200 dpi):

1. fig1_before_after_<area>.png   what SA changed: moved and swapped plants
2. fig2_groups_<area>.png         groups of the same plant: right size or not
3. fig3_energy_breakdown.png      which rule the score comes from, per method
4. fig4_capacity_curve.png        how many plants fit (rule greedy vs. packing)
5. fig5_flowering_months_<area>.png  what flowers where, month by month
6. fig6_sa_vs_restarts.png        when SA beats simply re-running greedy
"""

from __future__ import annotations

import argparse
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, Patch, Rectangle  # noqa: E402

from .capacity import counts_for_total, spacing_map  # noqa: E402
from .geometry import build_geometry  # noqa: E402
from .greedy import greedy_insert  # noqa: E402
from .pilot import prepare_exclusion_pilot  # noqa: E402
from .plant_data import load_dataset, structural_taxa  # noqa: E402
from .rules import (  # noqa: E402
    Layout,
    RuleContext,
    RuleWeights,
    cluster_labels,
    interval_deviation_array,
    layout_cells,
    squared_cell_distances,
)
from .state import LayoutState  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]

# Colours (validated reference palette; see the dataviz notes in plots.py).
INK, MUTED, GRID, BED = "#1f1f1d", "#6b6a66", "#d9d8d4", "#f4f3f0"
GREY, GREY_DARK = "#c9c8c4", "#9a9994"
ACCENT = "#2a78d6"
ACCENT_LIGHT = "#9ec5f4"
GOOD, BAD = "#0ca30c", "#d03b3b"
TERM_COLORS = {  # four rules = four kinds -> categorical slots 1-4
    "grouping": "#2a78d6",
    "height_structure": "#eb6834",
    "local_flowering": "#1baf7a",
    "structural_plants": "#eda100",
}
TERM_NAMES = {
    "grouping": "Grouping",
    "height_structure": "Height variety",
    "local_flowering": "Flowers in every block",
    "structural_plants": "Structural plants spread",
}
METHOD_NAMES = {
    "greedy_constrained": "Greedy",
    "greedy_restarts": "Best of 17 greedy runs",
    "greedy_sa": "Greedy + SA",
}
AREA_ORDER = ["rectangle", "path", "hole"]  # the three test beds (fallback order only)
MONTHS = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titlelocation": "left",
    "axes.edgecolor": GRID, "axes.labelcolor": MUTED, "xtick.color": MUTED,
    "ytick.color": MUTED, "figure.dpi": 100, "savefig.dpi": 200,
    "savefig.bbox": "tight", "legend.frameon": False,
})


# ------------------------------------------------------------------ setup


class Setup:
    """Everything needed to rebuild the rule context of a finished run."""

    def __init__(self, run_dir: Path) -> None:
        from .reanalyze import load_run

        self.run_dir = run_dir
        self.settings = load_run(run_dir)
        s = self.settings
        self.taxa, self.counts, self.spacing = s.taxa, s.counts, s.spacing
        self.structural, self.functional_types = s.structural, s.functional_types
        self.weights, self.cell = s.weights, s.cell_size_m
        self.plant_lists = s.plant_lists
        self.beds = s.beds  # the beds of this run, in run order
        self.restarts = s.restarts
        self.records = pd.read_csv(run_dir / "records.csv")

    def geometry(self, area: str):
        return self.settings.geometry(self.run_dir, area)

    def context(self, area: str) -> RuleContext:
        return self.settings.context(self.run_dir, area)

    def layout(self, area: str, seed: int, method: str) -> Layout:
        frame = pd.read_csv(self.run_dir / "layouts" / f"{area}_seed{seed}_{method}.csv")
        return Layout(frame[["x_m", "y_m"]].to_numpy(), tuple(frame.taxon))

    def record(self, area: str, seed: int, method: str) -> pd.Series:
        r = self.records
        row = r[(r.experiment == "capacity_N") & (r.geometry == area) & (r.seed == seed) & (r.method == method)]
        return row.iloc[0]


# ---------------------------------------------------------------- helpers


def bed_label(area: str) -> str:
    """'round_pond' -> 'Round pond'."""
    return area.replace("_", " ").replace("-", " ").capitalize()


def pair_figure(context: RuleContext, header_in: float, footer_in: float):
    """Two plans side by side (or above each other for long, flat beds),
    sized to the bed's shape so square or odd beds get no empty space.
    Returns fig, axes and the header/footer as figure fractions."""
    rows, cols = context.geometry.shape
    aspect = cols / rows  # width / height
    if aspect > 1.6:
        panel_h = min(7.0 / aspect, 4.0)
        fig, axes = plt.subplots(2, 1, figsize=(7.6, 2 * panel_h + 1.2 + header_in + footer_in),
                                 gridspec_kw=dict(hspace=0.0))
        fig._stacked = True
    else:
        panel_h = min(3.6 / aspect, 7.6)
        fig, axes = plt.subplots(1, 2, figsize=(7.6, panel_h + 0.6 + header_in + footer_in))
    h = fig.get_figheight()
    return fig, axes, 1 - header_in / h, footer_in / h


def finish_pair(fig, top: float, bottom: float) -> None:
    fig.tight_layout(rect=(0, bottom, 1, top))
    if getattr(fig, "_stacked", False):  # tight_layout ignores equal-aspect axes when stacking
        h = fig.get_figheight()
        gap = 0.75  # inches between the two plans (ticks + next title)
        box = max(((top - bottom) * h - 0.35 - gap) / 2, 0.2)
        fig.subplots_adjust(top=top - 0.3 / h, bottom=bottom + 0.05 / h, hspace=gap / box)


def draw_bed(ax, context: RuleContext) -> None:
    """Plantable area in light beige, path/hole in grey, no axes clutter."""
    g = context.geometry
    cs = g.cell_size_m
    rows, cols = g.shape
    extent = (-cs / 2, cols * cs - cs / 2, -cs / 2, rows * cs - cs / 2)
    image = np.where(g.mask[..., None], np.array([0xF4, 0xF3, 0xF0]) / 255, np.array([0xD9, 0xD8, 0xD4]) / 255)
    ax.imshow(image, origin="lower", extent=extent, interpolation="nearest")
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks(range(0, int(cols * cs) + 1))
    ax.set_yticks(range(0, int(rows * cs) + 1))
    ax.tick_params(length=0, labelsize=7)
    for side in ax.spines.values():
        side.set_visible(False)


def disc(ax, xy, radius, face, edge="white", lw=0.6, alpha=1.0, z=2):
    ax.add_patch(Circle(xy, radius, facecolor=face, edgecolor=edge, linewidth=lw, alpha=alpha, zorder=z))


def save(fig, path: Path) -> Path:
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")
    return path


# ------------------------------------------- figure 1: what SA changed


def fig1_before_after(setup: Setup, area: str, seed: int, out: Path) -> Path:
    context = setup.context(area)
    before = setup.layout(area, seed, "greedy_constrained")
    after = setup.layout(area, seed, "greedy_sa")
    e_before = setup.record(area, seed, "greedy_constrained").energy
    e_after = setup.record(area, seed, "greedy_sa").energy
    radius = {n: context.traits[n].spacing_m / 2 for n in context.traits}
    # SA keeps every plant's index: a changed position = moved, a changed
    # species at the same spot = swapped.
    moved = np.any(np.abs(before.positions_m - after.positions_m) > 1e-6, axis=1)
    swapped = np.array([a != b for a, b in zip(before.taxa, after.taxa)]) & ~moved

    fig, axes, top, bottom = pair_figure(context, header_in=0.45, footer_in=0.45)
    for ax, layout, title in ((axes[0], before, "Greedy plan"), (axes[1], after, "After Simulated Annealing")):
        draw_bed(ax, context)
        changed = moved | swapped
        for i, (xy, name) in enumerate(zip(layout.positions_m, layout.taxa)):
            face = ACCENT if (changed[i] and layout is after) else GREY
            disc(ax, xy, radius[name], face, alpha=0.95 if face == ACCENT else 0.8)
        ax.set_title(title, color=INK)
    for i in np.flatnonzero(moved):
        (x0, y0), (x1, y1) = before.positions_m[i], after.positions_m[i]
        axes[1].annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=4,
                         arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, shrinkA=0, shrinkB=2, mutation_scale=7))
        axes[1].plot(x0, y0, "o", ms=2.2, color=INK, zorder=4)
    for i in np.flatnonzero(swapped):
        axes[1].add_patch(Circle(after.positions_m[i], radius[after.taxa[i]] + 0.06, fill=False,
                                 edgecolor=INK, lw=1.0, ls=(0, (2, 1.5)), zorder=4))
    change = (e_before - e_after) / e_before * 100
    fig.suptitle(
        f"SA moved {moved.sum()} plant{'' if moved.sum() == 1 else 's'} and swapped {swapped.sum()} of {len(before.taxa)}: "
        f"score {e_before:.3f} → {e_after:.3f} ({change:.1f} % better)",
        x=0.02, ha="left", fontsize=11, color=INK, y=1 - 0.05 / fig.get_figheight(), va="top",
    )
    fig.text(0.02, 1 - 0.32 / fig.get_figheight(), f"{bed_label(area)} bed, seed {seed}. Lower score = better plan. "
             "Disc = space a plant needs (half its planting distance).", color=MUTED, fontsize=8.5)
    legend = [
        Patch(facecolor=GREY, label="Plant not changed by SA"),
        Patch(facecolor=ACCENT, label="Plant moved or swapped by SA"),
        Line2D([], [], color=INK, marker="o", ms=3, lw=0.8, label="Arrow: from greedy spot to new spot"),
        Line2D([], [], color=INK, lw=1, ls=(0, (2, 1.5)), label="Dashed ring: species swapped"),
    ]
    fig.legend(handles=legend, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    finish_pair(fig, top, bottom)
    return save(fig, out / f"fig1_before_after_{area}.png")


# ------------------------------------------- figure 2: groups


def _groups(layout: Layout, context: RuleContext):
    """Clusters per taxon with their size and whether it fits the level."""
    cs = context.cell_size_m
    cells = layout_cells(layout.positions_m, cs)
    taxa = np.asarray(layout.taxa, dtype=object)
    groups = []
    for name in sorted(set(layout.taxa)):
        trait = context.traits[name]
        if not trait.intervals:
            continue
        idx = np.flatnonzero(taxa == name)
        thr2 = (context.group_radius_factor * trait.spacing_m / cs) ** 2
        labels, sizes = cluster_labels(cells[idx], thr2)
        deviation = interval_deviation_array(sizes, trait.intervals)
        for k in range(len(sizes)):
            members = idx[labels == k]
            groups.append(dict(taxon=name, members=members, size=int(sizes[k]), deviation=float(deviation[k]),
                               allowed=" or ".join(f"{a}-{b}" for a, b in trait.intervals), thr2=thr2))
    return groups, cells


GROUP_LEVELS = (  # deviation from the allowed size range (0 = inside)
    ("right", "✓ Right size for the species", GOOD),
    ("close", "≈ Close: off by about 1-2 plants", "#fab219"),
    ("far", "✗ Far off: much too small or too large", BAD),
)


def _level(deviation: float) -> str:
    if deviation == 0:
        return "right"
    return "close" if deviation <= 0.1 + 1e-9 else "far"


def fig2_groups(setup: Setup, area: str, seed: int, out: Path) -> Path:
    context = setup.context(area)
    colors = {key: color for key, _, color in GROUP_LEVELS}
    fig, axes, top, bottom = pair_figure(context, header_in=0.75, footer_in=0.5)
    tallies, scores = [], []
    for ax, method, title in ((axes[0], "greedy_constrained", "Greedy plan"), (axes[1], "greedy_sa", "After SA")):
        layout = setup.layout(area, seed, method)
        groups, cells = _groups(layout, context)
        draw_bed(ax, context)
        in_group = np.zeros(len(layout.taxa), dtype=bool)
        tally = dict.fromkeys(colors, 0)
        for grp in groups:
            level = _level(grp["deviation"])
            tally[level] += 1
            color = colors[level]
            m = grp["members"]
            in_group[m] = True
            if len(m) > 1:  # links between plants of one group
                d2 = squared_cell_distances(cells[m], cells[m])
                for a in range(len(m)):
                    for b in range(a + 1, len(m)):
                        if d2[a, b] <= grp["thr2"] + 1e-9:
                            p, q = layout.positions_m[m[a]], layout.positions_m[m[b]]
                            ax.plot([p[0], q[0]], [p[1], q[1]], color=color, lw=1.6, alpha=0.85, zorder=2)
            for i in m:
                ax.plot(*layout.positions_m[i], "o", ms=4.2, color=color, mec="white", mew=0.5, zorder=3)
        for i in np.flatnonzero(~in_group):
            ax.plot(*layout.positions_m[i], "o", ms=3, color=GREY, zorder=1)
        tallies.append(tally)
        scores.append(setup.record(area, seed, method).grouping)
        ax.set_title(f"{title}\n{tally['right']} right · {tally['close']} close · {tally['far']} far off",
                     color=INK)
    verdict = ("SA makes badly sized groups less bad" if tallies[1]["far"] < tallies[0]["far"]
               else "SA changes the groups only a little" if scores[1] < scores[0] else "SA does not improve the groups here")
    fig.suptitle(
        f"{verdict}: far-off groups {tallies[0]['far']} → {tallies[1]['far']}, "
        f"grouping score {scores[0]:.3f} → {scores[1]:.3f}",
        x=0.02, ha="left", fontsize=11, color=INK, y=1 - 0.05 / fig.get_figheight(), va="top",
    )
    fig.text(0.02, 1 - 0.62 / fig.get_figheight(),
             f"{bed_label(area)} bed, seed {seed}. A group = plants of the same species closer than 1.5 × their "
             "planting distance (lines).\nAllowed group sizes come from the sociability level: "
             "I = 1-5, II = 3-10, III = 10-20 plants.",
             color=MUTED, fontsize=8)
    legend = [Line2D([], [], color=c, marker="o", lw=1.6, mec="white", label=t) for _, t, c in GROUP_LEVELS]
    legend.append(Line2D([], [], color=GREY, marker="o", lw=0, label="No sociability data (not scored)"))
    fig.legend(handles=legend, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    finish_pair(fig, top, bottom)
    return save(fig, out / f"fig2_groups_{area}.png")


# ------------------------------------------- figure 3: energy breakdown


def fig3_energy_breakdown(setup: Setup, out: Path) -> Path:
    r = setup.records
    r = r[(r.experiment == "capacity_N") & r.feasible & r.method.isin(METHOD_NAMES)]
    w = setup.weights
    weights = {"grouping": w.grouping, "height_structure": w.height_structure,
               "local_flowering": w.local_flowering, "structural_plants": w.structural_plants}
    # Means, so the four parts add up exactly to the mean total score.
    med = r.groupby(["geometry", "method"])[list(TERM_COLORS)].mean()
    n_seeds = r.seed.nunique()
    method_names = {**METHOD_NAMES, "greedy_restarts": f"Best of {setup.restarts} greedy runs"}
    weighted = pd.DataFrame({t: med[t] * weights[t] for t in TERM_COLORS})
    greedy = weighted.xs("greedy_constrained", level="method").mean()
    sa = weighted.xs("greedy_sa", level="method").mean() if "greedy_sa" in set(r.method) else greedy
    largest = TERM_NAMES[greedy.idxmax()].lower()
    gain = greedy - sa
    improved = TERM_NAMES[gain.idxmax()].lower() if gain.max() > 1e-9 else None
    title = f"The largest part of the score is “{largest}”" + (
        f"; SA mainly improves “{improved}”" if improved else "; SA finds no improvement")
    fig, axes = plt.subplots(len(setup.beds), 1, figsize=(7.6, 1.6 + 1.2 * len(setup.beds)), sharex=True,
                             squeeze=False)
    axes = axes[:, 0]
    for ax, area in zip(axes, setup.beds):
        methods = list(METHOD_NAMES)[::-1]
        for yi, method in enumerate(methods):
            left = 0.0
            if (area, method) not in med.index:
                continue
            for term, color in TERM_COLORS.items():
                value = med.loc[(area, method), term] * weights[term]
                if value > 0:
                    ax.barh(yi, value, left=left, color=color, height=0.62, edgecolor="white", linewidth=1)
                left += value
            ax.text(left + 0.004, yi, f"{left:.3f}", va="center", fontsize=8.5, color=INK,
                    fontweight="bold" if method == "greedy_sa" else "normal")
        ax.set_yticks(range(len(methods)), [method_names[m] for m in methods], fontsize=8.5, color=INK)
        ax.set_title(bed_label(area), fontsize=9, color=INK)
        ax.tick_params(length=0)
        ax.xaxis.grid(True, color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    axes[-1].set_xlabel(f"Score (lower = better), mean of {n_seeds} seeds")
    axes[-1].set_xlim(0, None)
    fig.suptitle(title,
                 x=0.02, ha="left", fontsize=11, color=INK)
    shown = [t for t in TERM_COLORS if (med[t] > 0).any()]
    handles = [Patch(facecolor=TERM_COLORS[t], label=TERM_NAMES[t]) for t in shown]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=8, bbox_to_anchor=(0.5, 0.02))
    hidden = [TERM_NAMES[t] for t in TERM_COLORS if t not in shown]
    if hidden:
        fig.text(0.5, -0.01, f"{', '.join(hidden)}: 0 in every plan, so not shown.", color=MUTED,
                 fontsize=7.5, ha="center")
    fig.tight_layout(rect=(0, 0.07, 1, 0.97))
    return save(fig, out / "fig3_energy_breakdown.png")


# ------------------------------------------- figure 4: capacity curve


class _PackingState(LayoutState):
    """Greedy that ignores the rules and packs bottom-left (comparison only)."""

    def candidate_energies(self, cand, taxon):
        return cand[:, 0] * 1000.0 + cand[:, 1]


def capacity_curve_data(setup: Setup, seeds, totals) -> pd.DataFrame:
    import src.greedy as greedy_module

    rows = []
    for area in setup.beds:
        geometry = setup.geometry(area)
        for label, state_class in (("Rule-based greedy (used)", LayoutState), ("Pure packing (rules ignored)", _PackingState)):
            greedy_module.LayoutState = state_class
            try:
                for total in totals:
                    counts = counts_for_total(setup.counts, total)
                    s = setup.settings
                    context = RuleContext.build(geometry, setup.taxa, counts, setup.spacing, setup.structural,
                                                weights=setup.weights, functional_types=setup.functional_types,
                                                pair_rule=s.pair_rule, hard_spacing_factor=s.hard_spacing_factor)
                    ok = sum(
                        greedy_insert(geometry, setup.taxa, counts, setup.spacing, setup.structural,
                                      seed=s, context=context).feasible
                        for s in seeds
                    )
                    rows.append(dict(area=area, method=label, N=total, share=ok / len(seeds)))
                    if ok == 0 and total > max(setup.plant_lists[area].values() or [0]) and \
                            total > sum(setup.plant_lists[area].values()):
                        break
            finally:
                greedy_module.LayoutState = LayoutState
        print(f"  capacity curve: {area} done")
    return pd.DataFrame(rows)


def fig4_capacity_curve(setup: Setup, out: Path, data: pd.DataFrame) -> Path:
    capacity = pd.read_csv(setup.run_dir / "capacity.csv").set_index("geometry")
    beds = [b for b in setup.beds if b in set(data.area)]
    fig, axes = plt.subplots(1, len(beds), figsize=(3.2 * len(beds), 3.4), sharey=True, squeeze=False)
    axes = axes[0]
    styles = {"Rule-based greedy (used)": dict(color=ACCENT, lw=2.2),
              "Pure packing (rules ignored)": dict(color=GREY_DARK, lw=1.6, ls="--")}
    for ax, area in zip(axes, beds):
        for method, style in styles.items():
            d = data[(data.area == area) & (data.method == method)]
            ax.plot(d.N, d.share * 100, **style, label=method)
        n = int(capacity.loc[area, "capacity_N"])
        ax.axvline(n, color=INK, lw=0.8, ls=":")
        ax.annotate(f"N = {n}\n(used)", (n, 50), xytext=(-6, 0), textcoords="offset points",
                    ha="right", fontsize=8, color=INK)
        ax.set_title(f"{bed_label(area)} ({capacity.loc[area, 'plantable_m2']:.0f} m²)", color=INK)
        ax.set_xlabel("Number of plants N")
        ax.yaxis.grid(True, color=GRID, lw=0.5)
        ax.set_ylim(-3, 105)
        reach = data[(data.area == area) & (data.share > 0)].N.max()
        ax.set_xlim(max(0, 0.6 * n), max(reach, n) * 1.08 + 1)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("Seeds where all plants fit (%)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    target = int(capacity.loc[beds, "target_N"].iloc[0])
    packing = data[(data.method == "Pure packing (rules ignored)") & (data.share >= 1.0)].groupby("area").N.max()
    rules = "/".join(str(int(capacity.loc[b, "capacity_N"])) for b in beds)
    packed = "/".join(str(int(packing.get(b, 0))) for b in beds)
    title = f"{rules} plants fit with the rules, up to {packed} by pure packing ({' / '.join(bed_label(b).lower() for b in beds)})"
    if (capacity.loc[beds, "capacity_N"] < target).all():
        title += f"; the target of {target} is not reached"
    fig.suptitle(title,
                 x=0.02, ha="left", fontsize=11, color=INK)
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))
    return save(fig, out / "fig4_capacity_curve.png")


# ------------------------------------------- figure 5: flowering by month


def fig5_flowering(setup: Setup, area: str, seed: int, out: Path) -> Path:
    context = setup.context(area)
    layout = setup.layout(area, seed, "greedy_sa")
    cells = layout_cells(layout.positions_m, context.cell_size_m)
    bc = context.block_cells
    cs = context.cell_size_m
    blocks = {}
    for k, ((row, col), name) in enumerate(zip(cells, layout.taxa)):
        blocks.setdefault((row // bc, col // bc), []).append(k)
    months = sorted(context.season)
    rows_, cols_ = context.geometry.shape
    aspect = cols_ / rows_
    if aspect <= 1.6:  # upright or square beds: one row of months
        ncols, nrows = len(months), 1
        size = (1.55 * len(months) + 0.6, 1.55 / aspect + 1.5)
    else:  # long, flat beds: months stacked
        ncols = 2 if aspect < 4 else 1
        nrows = -(-len(months) // ncols)
        size = (7.6, nrows * (7.6 / ncols / aspect + 0.45) + 1.5)
    fig, axes = plt.subplots(nrows, ncols, figsize=size, squeeze=False)
    axes = axes.ravel()
    for ax in axes[len(months):]:
        ax.set_visible(False)
    coverage = {}
    for ax, month in zip(axes, months):
        draw_bed(ax, context)
        ax.set_xticks([])
        ax.set_yticks([])
        empty = 0
        for (br, bcol), members in blocks.items():
            if not any(month in context.traits[layout.taxa[k]].bloom_months for k in members):
                empty += 1
                ax.add_patch(Rectangle((bcol * bc * cs - cs / 2, br * bc * cs - cs / 2), bc * cs, bc * cs,
                                       facecolor="#fbebeb", edgecolor="none", zorder=1))
        for k, (xy, name) in enumerate(zip(layout.positions_m, layout.taxa)):
            blooming = month in context.traits[name].bloom_months
            ax.plot(*xy, "o", ms=3.4 if blooming else 2.2, color=ACCENT if blooming else GREY,
                    mec="white" if blooming else GREY, mew=0.3, zorder=3)
        covered = 100 * (1 - empty / len(blocks))
        coverage[month] = covered
        ax.set_title(f"{MONTHS[month - 1]}\n{covered:.0f} % of blocks", fontsize=9, color=INK, loc="center")
    full = [m for m in months if coverage[m] >= 99.5]
    poor = [m for m in months if coverage[m] < 50]
    names = lambda ms: ", ".join(MONTHS[m - 1] for m in ms)
    title = (f"Every block flowers in {names(full)}" if full else
             f"No month has flowers in every block (best: {max(coverage.values()):.0f} %)")
    if poor:
        title += f"; {names(poor)} leave{'s' if len(poor) == 1 else ''} most of the bed bare"
    listed_in = lambda m: sorted({n for n in setup.counts if n in context.traits and m in context.traits[n].bloom_months})
    weak = poor or [min(months, key=coverage.get)]
    parts = []
    for m in weak:
        names_m = listed_in(m)
        if not names_m:
            parts.append(f"no listed plant flowers in {MONTHS[m - 1]}")
        elif len(names_m) <= 2:
            parts.append(f"only {' and '.join(names_m)} flower{'s' if len(names_m) == 1 else ''} in {MONTHS[m - 1]}")
    cause = ("The gaps come from the plant list (" + "; ".join(parts) + "), not from the placement.") if parts else ""
    fig.suptitle(title,
                 x=0.02, ha="left", fontsize=11, color=INK)
    legend = [
        Line2D([], [], color=ACCENT, marker="o", lw=0, ms=5, label="Plant in bloom"),
        Line2D([], [], color=GREY, marker="o", lw=0, ms=4, label="Plant not in bloom"),
        Patch(facecolor="#fbebeb", label=f"Block ({bc * cs:.1f} m × {bc * cs:.1f} m) with no flowers"),
    ]
    fig.legend(handles=legend, loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.04))
    h = fig.get_figheight()
    fig.text(0.02, 1 - 0.55 / h, f"{bed_label(area)} bed after SA, seed {seed}. {cause}", color=MUTED, fontsize=8)
    fig.tight_layout(rect=(0, 0.45 / h, 1, 1 - 0.7 / h))
    return save(fig, out / f"fig5_flowering_months_{area}.png")


# ------------------------------------------- figure 6: SA vs restarts


def fig6_sa_vs_restarts(settings: dict[str, Path], out: Path) -> Path:
    rows = []
    for label, run_dir in settings.items():
        r = pd.read_csv(run_dir / "records.csv")
        r = r[r.experiment == "capacity_N"]
        sa = r[r.method == "greedy_sa"].set_index(["geometry", "seed"]).energy
        rs = r[r.method == "greedy_restarts"].set_index(["geometry", "seed"]).energy
        both = pd.concat([sa.rename("sa"), rs.rename("rs")], axis=1).dropna()
        for (area, seed), v in both.iterrows():
            rows.append(dict(setting=label, area=area, gain=(v.rs - v.sa) / v.rs * 100))
    data = pd.DataFrame(rows)
    from .reanalyze import load_run

    restarts = {label: load_run(run_dir).restarts for label, run_dir in settings.items()}
    n_rows = data.groupby(["setting", "area"]).ngroups
    fig, ax = plt.subplots(figsize=(7.6, 1.2 + 0.32 * n_rows + 0.2 * len(settings)))
    rng = np.random.default_rng(1)
    labels = []
    y = 0
    beds = list(dict.fromkeys(data.area))
    for label in settings:
        for area in beds:
            d = data[(data.setting == label) & (data.area == area)].gain.to_numpy()
            if not len(d):
                continue
            ax.scatter(d, y + rng.uniform(-0.18, 0.18, len(d)), s=14,
                       color=np.where(d > 0, ACCENT, GREY_DARK), edgecolor="white", linewidth=0.5, zorder=3)
            med = np.median(d)
            ax.plot([med, med], [y - 0.32, y + 0.32], color=INK, lw=2, zorder=4)
            ax.text(max(d.max(), 0) + 0.8, y, f"SA better in {np.mean(d > 0) * 100:.0f} %", va="center",
                    fontsize=7.5, color=INK)
            labels.append((y, f"{label} · {bed_label(area)}" if len(settings) > 1 else bed_label(area)))
            y += 1
        y += 0.6
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks([p for p, _ in labels], [t for _, t in labels], fontsize=8, color=INK)
    ax.invert_yaxis()
    ax.set_xlabel("How much better SA is than the best of the greedy restarts (%)  ·  right of 0 = SA wins")
    ax.xaxis.grid(True, color=GRID, lw=0.5)
    ax.tick_params(length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    xmax = data.gain.max()
    ax.set_xlim(min(data.gain.min(), 0) - 1, xmax + 9)
    medians = data.groupby(["setting", "area"]).gain.median()
    wins = int((medians > 0).sum())
    title = (f"SA beats greedy restarts at equal time in all {len(medians)} settings (median)" if wins == len(medians)
             else f"SA beats greedy restarts at equal time in {wins} of {len(medians)} settings (median)")
    ax.set_title(title, fontsize=10.5, color=INK)
    counts = ", ".join(f"{n} ({k})" if len(restarts) > 1 else str(n) for k, n in restarts.items())
    fig.text(0.01, -0.02, "One dot per seed; black bar = median. Same computing time for both methods "
             f"(greedy restarts: {counts}).", color=MUTED, fontsize=7.5)
    fig.tight_layout()
    return save(fig, out / "fig6_sa_vs_restarts.png")


# ------------------------------------------------------------------- main


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", default="results/baseline", help="baseline results folder")
    parser.add_argument("--out", default="results/report_figures")
    parser.add_argument("--geometry", default=None, help="bed for figures 1, 2, 5 (default: every bed of the run)")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--skip-capacity", action="store_true", help="skip figure 4 (slow: about 10 min)")
    parser.add_argument("--compare", nargs="*", default=None, metavar="LABEL=FOLDER",
                        help="extra runs for figure 6 (same plant list only); default: the list C restart variants")
    args = parser.parse_args(argv)

    run_dir = ROOT / args.run
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    setup = Setup(run_dir)
    areas = [args.geometry] if args.geometry else setup.beds
    for area in areas:
        fig1_before_after(setup, area, args.seed, out)
        fig2_groups(setup, area, args.seed, out)
        fig5_flowering(setup, area, args.seed, out)
    fig3_energy_breakdown(setup, out)
    from .reanalyze import run_inputs

    settings = {"This run": run_dir}
    extra = [tuple(c.split("=", 1)) for c in args.compare] if args.compare is not None else [
        ("Max pair rule", str(ROOT / "results/e3_pair_max_restarts34")),
        ("Balanced weights", str(ROOT / "results/e3_weights_normalized_restarts")),
    ]
    for label, path in extra:
        other = Path(path)
        # Only compare runs on the same plant list and inputs.
        keys = ("traits_csv", "counts_csv", "optimization_report")
        same = lambda a, b: all(a.get(k) == b.get(k) for k in keys)
        if (other / "records.csv").exists() and same(run_inputs(other), run_inputs(run_dir)):
            settings[label] = other
    if len(settings) > 1:
        settings = {("Basic rules" if k == "This run" else k): v for k, v in settings.items()}
    fig6_sa_vs_restarts(settings, out)
    if not args.skip_capacity:
        cache = out / "capacity_curve.csv"
        if cache.exists():
            data = pd.read_csv(cache)
        else:
            seeds = tomllib.loads((run_dir / "config.toml").read_text(encoding="utf-8"))["randomness"]["capacity_seeds"]
            cap = pd.read_csv(run_dir / "capacity.csv").capacity_N
            step = max(1, int(cap.max()) // 30)
            totals = list(range(max(step, int(cap.min() * 0.65) // step * step), int(cap.max() * 1.7) + step, step))
            data = capacity_curve_data(setup, seeds, totals)
            data.to_csv(cache, index=False)
        fig4_capacity_curve(setup, out, data)
    print(f"Done. Figures in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
