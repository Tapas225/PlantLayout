"""Hard constraints and the four soft-rule penalties (full reference model).

Every function in this module recomputes its value from scratch. It is the
ground truth that the fast incremental implementation in ``state.py`` is
tested against. All distances are computed on integer grid-cell coordinates,
so threshold comparisons (spacing, neighbourhood radius, grouping radius) are
exact and identical in both implementations.
"""

from __future__ import annotations

import math
import re
from dataclasses import asdict, dataclass
from typing import Mapping, Sequence

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from .geometry import GridGeometry
from .plant_data import PlantTaxon

EPS = 1e-9
MONTHS = {
    "Januar": 1,
    "Februar": 2,
    "März": 3,
    "April": 4,
    "Mai": 5,
    "Juni": 6,
    "Juli": 7,
    "August": 8,
    "September": 9,
    "Oktober": 10,
    "November": 11,
    "Dezember": 12,
}
# Group sizes per sociability level. The CSV text gives "Stufe I (1-3(5))",
# "Stufe II (3-5 (10))" and "Stufe III (10-20)"; the bracketed upper values
# are used as the tolerated maximum.
SOCIAL_INTERVALS = {
    1: (1, 5),
    2: (3, 10),
    3: (10, 20),
}
ROMAN = {"I": 1, "II": 2, "III": 3}
# The data uses Roman numerals ("Stufe II ..."); longest alternative first.
SOCIAL_PATTERN = re.compile(r"Stufe\s+(III|II|I)\b")


@dataclass(frozen=True)
class Layout:
    """Positions and taxon labels for one candidate planting plan.

    ``positions_m[:, 0]`` is x (column * cell size) and ``positions_m[:, 1]``
    is y (row * cell size).
    """

    positions_m: np.ndarray
    taxa: tuple[str, ...]

    def __post_init__(self) -> None:
        if self.positions_m.ndim != 2 or self.positions_m.shape[1] != 2:
            raise ValueError("positions_m must have shape (n, 2)")
        if len(self.taxa) != len(self.positions_m):
            raise ValueError("positions_m and taxa must have equal length")


@dataclass(frozen=True)
class RuleWeights:
    grouping: float = 1.0
    height_structure: float = 1.0
    local_flowering: float = 1.0
    structural_plants: float = 1.0
    spacing: float = 0.0  # soft spacing term; only active in the E3 variant
    spread: float = 0.0  # plants spread over the whole bed; 0 = off (baseline)


@dataclass(frozen=True)
class EnergyBreakdown:
    grouping: float
    height_structure: float
    local_flowering: float
    structural_plants: float
    spacing: float = 0.0
    spread: float = 0.0

    @property
    def total(self) -> float:
        return (
            self.grouping
            + self.height_structure
            + self.local_flowering
            + self.structural_plants
            + self.spacing
            + self.spread
        )

    def weighted(self, weights: RuleWeights) -> float:
        return (
            self.grouping * weights.grouping
            + self.height_structure * weights.height_structure
            + self.local_flowering * weights.local_flowering
            + self.structural_plants * weights.structural_plants
            + self.spacing * weights.spacing
            + self.spread * weights.spread
        )

    def as_dict(self) -> dict[str, float]:
        return asdict(self)


@dataclass(frozen=True)
class TaxonTraits:
    """Trait values the rule model needs for one taxon."""

    name: str
    spacing_m: float
    height_cm: float  # NaN when unknown
    bloom_months: frozenset[int]
    intervals: tuple[tuple[int, int], ...]
    structural: bool
    functional_rank: int = 9  # 0 structural, 1 companion, 2 ground cover, 3 other (insertion order only)


@dataclass(frozen=True)
class RuleContext:
    """Everything needed to score a layout, fixed for one run."""

    geometry: GridGeometry
    traits: Mapping[str, TaxonTraits]
    season: frozenset[int]
    block_cells: int
    weights: RuleWeights = RuleWeights()
    height_radius_m: float = 1.0
    height_cv_target: float = 0.5
    group_radius_factor: float = 1.5
    pair_rule: str = "mean"
    # Hard pair distance = factor * recommended distance. 1.0 = baseline
    # (spacing fully hard). Below 1, closer plants are allowed and the
    # shortfall is penalized by the soft spacing term (E3).
    hard_spacing_factor: float = 1.0

    @property
    def soft_spacing(self) -> bool:
        return self.hard_spacing_factor < 1.0

    @property
    def cell_size_m(self) -> float:
        return self.geometry.cell_size_m

    @property
    def plantable_area_m2(self) -> float:
        return self.geometry.plantable_cells * self.cell_size_m**2

    @property
    def spacing_m(self) -> dict[str, float]:
        return {name: trait.spacing_m for name, trait in self.traits.items()}

    @classmethod
    def build(
        cls,
        geometry: GridGeometry,
        taxa_data: Mapping[str, PlantTaxon],
        counts: Mapping[str, int],
        spacing_m: Mapping[str, float],
        structural_taxa: set[str] | frozenset[str],
        *,
        weights: RuleWeights = RuleWeights(),
        plants_per_block: float = 10.0,
        height_radius_m: float = 1.0,
        height_cv_target: float = 0.5,
        group_radius_factor: float = 1.5,
        pair_rule: str = "mean",
        hard_spacing_factor: float = 1.0,
        functional_types: Mapping[str, str] | None = None,
    ) -> "RuleContext":
        """Derive traits, flowering season and block size for a plant list.

        The season is the union of the bloom months of all listed taxa. The
        block side is chosen so that a block holds ``plants_per_block``
        plants on average when ``sum(counts)`` plants fill the plantable area.
        """
        traits = {
            name: TaxonTraits(
                name=name,
                spacing_m=float(spacing_m[name]),
                height_cm=taxon_height_cm(taxa_data[name]),
                bloom_months=taxon_bloom_months(taxa_data[name]),
                intervals=sociability_intervals(taxa_data[name]),
                structural=name in structural_taxa,
                functional_rank=functional_rank(name, functional_types, structural_taxa),
            )
            for name in counts
        }
        listed = [name for name, count in counts.items() if count > 0]
        season = frozenset().union(*(traits[n].bloom_months for n in listed))
        if not season:
            season = frozenset(range(1, 13))
        total = max(1, sum(counts.values()))
        area = geometry.plantable_cells * geometry.cell_size_m**2
        side_m = math.sqrt(area * plants_per_block / total)
        block_cells = max(1, round(side_m / geometry.cell_size_m))
        return cls(
            geometry=geometry,
            traits=traits,
            season=season,
            block_cells=block_cells,
            weights=weights,
            height_radius_m=height_radius_m,
            height_cv_target=height_cv_target,
            group_radius_factor=group_radius_factor,
            pair_rule=pair_rule,
            hard_spacing_factor=hard_spacing_factor,
        )


# ---------------------------------------------------------------- helpers


def layout_cells(positions_m: np.ndarray, cell_size_m: float) -> np.ndarray:
    """Return integer ``(row, column)`` cells for ``(x, y)`` positions."""
    xy = np.rint(np.asarray(positions_m, dtype=float) / cell_size_m).astype(int)
    return xy[:, ::-1].copy()


def cells_to_positions(cells: np.ndarray, cell_size_m: float) -> np.ndarray:
    cells = np.asarray(cells, dtype=float).reshape(-1, 2)
    return cells[:, ::-1] * cell_size_m


def squared_cell_distances(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Integer squared distances (in cells) between two sets of cells."""
    diff = a[:, None, :] - b[None, :, :]
    return np.einsum("ijk,ijk->ij", diff, diff)


def cluster_labels(cells: np.ndarray, threshold2: float) -> tuple[np.ndarray, np.ndarray]:
    """Connected components of cells closer than ``sqrt(threshold2)`` cells."""
    n = len(cells)
    if n == 0:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    if n == 1:
        return np.zeros(1, dtype=int), np.ones(1, dtype=int)
    adjacency = squared_cell_distances(cells, cells) <= threshold2 + EPS
    _, labels = connected_components(csr_matrix(adjacency), directed=False)
    return labels, np.bincount(labels)


def interval_deviation(size: float, intervals: Sequence[tuple[int, int]]) -> float:
    """Relative distance of a group size to the nearest allowed interval."""
    if any(low <= size <= high for low, high in intervals):
        return 0.0
    distance = min(min(abs(size - low), abs(size - high)) for low, high in intervals)
    scale = max(high for _, high in intervals)
    return min(1.0, distance / scale)


def interval_deviation_array(
    sizes: np.ndarray, intervals: Sequence[tuple[int, int]]
) -> np.ndarray:
    sizes = np.asarray(sizes, dtype=float)
    inside = np.zeros(sizes.shape, dtype=bool)
    distance = np.full(sizes.shape, np.inf)
    for low, high in intervals:
        inside |= (sizes >= low) & (sizes <= high)
        distance = np.minimum(
            distance, np.minimum(np.abs(sizes - low), np.abs(sizes - high))
        )
    scale = max(high for _, high in intervals)
    return np.where(inside, 0.0, np.minimum(1.0, distance / scale))


def cv_penalty(n, s1, s2, target: float):
    """``max(0, 1 - CV/target)`` from count, sum and sum of squares."""
    n = np.asarray(n, dtype=float)
    safe = np.maximum(n, 1.0)
    mean = np.asarray(s1, dtype=float) / safe
    variance = np.maximum(np.asarray(s2, dtype=float) / safe - mean**2, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        cv = np.where(mean > 0, np.sqrt(variance) / np.where(mean > 0, mean, 1), 0.0)
    return np.maximum(0.0, 1.0 - cv / target)


# ------------------------------------------------------- hard constraints


def pair_minimum(radius_a, radius_b, pair_rule: str = "mean"):
    """Minimum centre distance for two plants with radii d/2.

    ``"mean"``: (d_i + d_j) / 2 (baseline); ``"max"``: max(d_i, d_j).
    """
    if pair_rule == "mean":
        return np.add(radius_a, radius_b)
    if pair_rule == "max":
        return 2 * np.maximum(radius_a, radius_b)
    raise ValueError("pair_rule must be 'mean' or 'max'")


def hard_constraint_violations(
    layout: Layout,
    geometry: GridGeometry,
    spacing_m: Mapping[str, float],
    pair_rule: str = "mean",
    hard_spacing_factor: float = 1.0,
) -> int:
    """Count off-grid, mask, edge-clearance and pair-spacing violations.

    The pair minimum is ``hard_spacing_factor`` times the recommended pair
    distance (1.0 in the baseline). Edge clearance always uses d_i / 2.
    """
    n = len(layout.taxa)
    if n == 0:
        return 0
    cs = geometry.cell_size_m
    cells = layout_cells(layout.positions_m, cs)
    off_grid = ~np.all(
        np.isclose(cells_to_positions(cells, cs), layout.positions_m, atol=1e-6),
        axis=1,
    )
    rows, columns = cells[:, 0], cells[:, 1]
    in_bounds = (
        (rows >= 0)
        & (rows < geometry.mask.shape[0])
        & (columns >= 0)
        & (columns < geometry.mask.shape[1])
    )
    radii = np.array([spacing_m[name] / 2 for name in layout.taxa])
    valid = np.zeros(n, dtype=bool)
    r, c = rows[in_bounds], columns[in_bounds]
    valid[in_bounds] = geometry.mask[r, c] & (
        geometry.clearance_m[r, c] >= radii[in_bounds] - EPS
    )
    violations = int(np.count_nonzero(~valid | off_grid))
    if n < 2:
        return violations
    d2 = squared_cell_distances(cells, cells)
    need2 = (hard_spacing_factor * pair_minimum(radii[:, None], radii[None, :], pair_rule) / cs) ** 2
    upper = np.triu(np.ones((n, n), dtype=bool), k=1)
    return violations + int(np.count_nonzero(upper & (d2 < need2 - EPS)))


# ------------------------------------------------------------- soft rules


def grouping_penalty(layout: Layout, context: RuleContext) -> float:
    """Mean deviation of same-taxon cluster sizes from the sociability range.

    Plants of one taxon closer than ``1.5 * d_i`` are connected; every
    connected cluster (including single plants) of a taxon with a known
    sociability level contributes one deviation value.
    """
    cs = context.cell_size_m
    cells = layout_cells(layout.positions_m, cs)
    taxa = np.asarray(layout.taxa, dtype=object)
    total, count = 0.0, 0
    for name in sorted(set(layout.taxa)):
        trait = context.traits[name]
        if not trait.intervals:
            continue
        threshold2 = (context.group_radius_factor * trait.spacing_m / cs) ** 2
        _, sizes = cluster_labels(cells[taxa == name], threshold2)
        total += float(interval_deviation_array(sizes, trait.intervals).sum())
        count += len(sizes)
    return total / count if count else 0.0


def height_structure_penalty(layout: Layout, context: RuleContext) -> float:
    """Penalize locally uniform heights within ``height_radius_m``."""
    cs = context.cell_size_m
    heights = np.array([context.traits[n].height_cm for n in layout.taxa], dtype=float)
    finite = np.isfinite(heights)
    if np.count_nonzero(finite) < 2:
        return 0.0
    cells = layout_cells(layout.positions_m, cs)[finite]
    h = heights[finite]
    within = squared_cell_distances(cells, cells) <= (context.height_radius_m / cs) ** 2 + EPS
    n = within.sum(axis=1)
    s1 = within.astype(float) @ h
    s2 = within.astype(float) @ (h * h)
    valid = n >= 2
    if not np.any(valid):
        return 0.0
    penalties = cv_penalty(n, s1, s2, context.height_cv_target)
    return float(np.mean(penalties[valid]))


def local_flowering_penalty(layout: Layout, context: RuleContext) -> float:
    """Mean share of season months without flowers in occupied area blocks.

    The blocks are a fixed square tiling of the area (``block_cells`` cells
    per side), so they do not move with the plants.
    """
    if not layout.taxa:
        return 0.0
    season = context.season
    cells = layout_cells(layout.positions_m, context.cell_size_m)
    blocks: dict[tuple[int, int], set[int]] = {}
    for (row, column), name in zip(cells, layout.taxa):
        key = (int(row) // context.block_cells, int(column) // context.block_cells)
        blocks.setdefault(key, set()).update(context.traits[name].bloom_months & season)
    penalties = [(len(season) - len(months)) / len(season) for months in blocks.values()]
    return float(np.mean(penalties))


def structural_plants_penalty(layout: Layout, context: RuleContext) -> float:
    """``max(0, 1 - R)`` with R the Clark-Evans ratio of structural plants."""
    cs = context.cell_size_m
    indices = [i for i, n in enumerate(layout.taxa) if context.traits[n].structural]
    if len(indices) < 2:
        return 0.0
    cells = layout_cells(layout.positions_m, cs)[indices]
    distances = np.sqrt(squared_cell_distances(cells, cells).astype(float)) * cs
    np.fill_diagonal(distances, np.inf)
    observed = float(np.mean(np.min(distances, axis=1)))
    expected = 0.5 * math.sqrt(context.plantable_area_m2 / len(indices))
    return max(0.0, 1.0 - observed / expected) if expected else 0.0


def energy(layout: Layout, context: RuleContext, *, check: bool = True) -> EnergyBreakdown:
    """Return all four soft penalties; hard violations raise an error."""
    if check and hard_constraint_violations(
        layout, context.geometry, context.spacing_m, context.pair_rule, context.hard_spacing_factor
    ):
        raise ValueError("cannot score a layout that violates hard constraints")
    return EnergyBreakdown(
        grouping_penalty(layout, context),
        height_structure_penalty(layout, context),
        local_flowering_penalty(layout, context),
        structural_plants_penalty(layout, context),
        spacing_penalty(layout, context),
        spread_penalty(layout, context),
    )


def block_areas(context: RuleContext) -> np.ndarray:
    """Plantable cells per block of the fixed block tiling (same blocks as
    the flowering rule)."""
    mask = context.geometry.mask
    bc = context.block_cells
    rows, columns = mask.shape
    shape = (math.ceil(rows / bc), math.ceil(columns / bc))
    padded = np.zeros((shape[0] * bc, shape[1] * bc), dtype=int)
    padded[:rows, :columns] = mask
    return padded.reshape(shape[0], bc, shape[1], bc).sum(axis=(1, 3))


def spread_penalty(layout: Layout, context: RuleContext) -> float:
    """Plants spread over the whole bed, not bunched in one part.

    The bed is cut into the same fixed blocks as the flowering rule. If
    plants were spread evenly, each block would hold a share of the plants
    equal to its share of the plantable area. The penalty is the total
    variation distance between the two shares:

        P = 1/2 * sum_b | n_b / N - a_b / A |

    = the share of plants that would have to move to another block to make
    the density even. 0 = perfectly even, close to 1 = all plants in one
    small block. Always in [0, 1]."""
    n = len(layout.taxa)
    if n == 0:
        return 0.0
    area = block_areas(context).astype(float)
    counts = np.zeros_like(area)
    cells = layout_cells(layout.positions_m, context.cell_size_m)
    np.add.at(counts, (cells[:, 0] // context.block_cells, cells[:, 1] // context.block_cells), 1.0)
    return float(0.5 * np.abs(counts / n - area / area.sum()).sum())


def spacing_penalty(layout: Layout, context: RuleContext) -> float:
    """Soft spacing: mean shortfall below the recommended pair distance.

    For each pair closer than the recommended distance r_ij, the shortfall
    is 1 - D_ij / r_ij (0 = far enough, 1 = same spot). Every plant sums the
    shortfalls of its pairs (x_i) and gets the crowding score x_i / (1 + x_i),
    which lies in [0, 1) and never saturates. The penalty is the mean score.
    Always 0 when spacing is fully hard (hard_spacing_factor = 1).
    """
    n = len(layout.taxa)
    if n < 2 or not context.soft_spacing:
        return 0.0
    cs = context.cell_size_m
    cells = layout_cells(layout.positions_m, cs)
    radii = np.array([context.traits[t].spacing_m / 2 for t in layout.taxa]) / cs
    distance = np.sqrt(squared_cell_distances(cells, cells).astype(float))
    need = pair_minimum(radii[:, None], radii[None, :], context.pair_rule)
    shortfall = np.maximum(0.0, 1.0 - distance / need)
    np.fill_diagonal(shortfall, 0.0)
    per_plant = shortfall.sum(axis=1)
    return float(np.mean(per_plant / (1.0 + per_plant)))


# ---------------------------------------------------------- trait parsing

FUNCTIONAL_ORDER = {
    "Gerüstbildner": 0, "Begleitart": 1, "Bodendecker": 2,
    "structural": 0, "companion": 1, "ground cover": 2,
}


def functional_rank(name: str, functional_types: Mapping[str, str] | None, structural_taxa) -> int:
    """Rank of the functional category, used only to order greedy insertion.

    Structural plants (Gerüstbildner) first, then companions (Begleitart),
    then ground cover (Bodendecker), then anything unclassified. Without the
    report's types, structural plants come first and all others tie.
    """
    if functional_types and name in functional_types:
        kind = functional_types[name]
        return FUNCTIONAL_ORDER.get(kind, FUNCTIONAL_ORDER.get(kind.lower(), 3))
    return 0 if name in structural_taxa else 1


def sociability_intervals(taxon: PlantTaxon) -> tuple[tuple[int, int], ...]:
    """All group-size intervals recorded for a taxon (duplicates kept once)."""
    intervals: list[tuple[int, int]] = []
    for value in taxon.values("Geselligkeitsstufe"):
        match = SOCIAL_PATTERN.search(value)
        if match:
            interval = SOCIAL_INTERVALS[ROMAN[match.group(1)]]
            if interval not in intervals:
                intervals.append(interval)
    return tuple(intervals)


def sociability_rank(taxon: PlantTaxon) -> int:
    """Most restrictive sociability level (1 = single plants), 4 if unknown."""
    levels = [
        ROMAN[m.group(1)]
        for value in taxon.values("Geselligkeitsstufe")
        if (m := SOCIAL_PATTERN.search(value))
    ]
    return min(levels, default=4)


def taxon_height_cm(taxon: PlantTaxon) -> float:
    """Mean of the lower and upper flower height.

    The CSV labels these values "size mm" but they are centimetres (for
    example Lathyrus pratensis 40-120); see DECISIONS.md.
    """
    values = taxon.numeric_values("Blüten-Hoehe_v") + taxon.numeric_values("Blüten_Hoehe_b")
    return float(np.mean(values)) if values else float("nan")


def taxon_bloom_months(taxon: PlantTaxon) -> frozenset[int]:
    starts = [MONTHS[v] for v in taxon.values("Blütezeit von") if v in MONTHS]
    ends = [MONTHS[v] for v in taxon.values("Blütezeit bis") if v in MONTHS]
    if not starts or not ends:
        return frozenset()
    start, end = min(starts), max(ends)
    if start <= end:
        return frozenset(range(start, end + 1))
    return frozenset([*range(start, 13), *range(1, end + 1)])
