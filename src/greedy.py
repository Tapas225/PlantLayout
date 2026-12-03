"""Greedy construction of feasible planting layouts."""

from __future__ import annotations

import random
from dataclasses import dataclass
from typing import Mapping

import numpy as np

from .geometry import GridGeometry
from .plant_data import PlantTaxon
from .rules import EnergyBreakdown, Layout, RuleContext, RuleWeights, sociability_rank
from .state import LayoutState

TIE_TOLERANCE = 1e-12


@dataclass(frozen=True)
class GreedyResult:
    """Output and accounting for one greedy insertion run."""

    layout: Layout
    feasible: bool
    energy: float
    evaluations: int
    failed_taxon: str | None = None
    breakdown: EnergyBreakdown | None = None
    failed_placements: int = 0


def insertion_order(
    context: RuleContext,
    taxa_data: Mapping[str, PlantTaxon],
    counts: Mapping[str, int],
    rng: random.Random,
    order: str,
) -> list[str]:
    """Plant sequence for ``order`` = ``"constrained"`` or ``"random"``.

    Constrained order (proposal): fewest admissible cells, largest spacing,
    most restrictive sociability level, then functional category as a
    secondary criterion (structural plants, companions, ground cover);
    remaining ties are broken at random by the seed.
    """
    if order not in {"constrained", "random"}:
        raise ValueError("order must be 'constrained' or 'random'")
    remaining = [name for name, count in counts.items() for _ in range(count)]
    if order == "random":
        rng.shuffle(remaining)
        return remaining
    geometry = context.geometry
    admissible = {
        name: int(np.count_nonzero(geometry.admissible_cells(context.traits[name].spacing_m / 2 - 1e-9)))
        for name in counts
    }
    keys = {name: rng.random() for name in counts}
    remaining.sort(
        key=lambda name: (
            admissible[name],
            -context.traits[name].spacing_m,
            sociability_rank(taxa_data[name]),
            context.traits[name].functional_rank,
            keys[name],
        )
    )
    return remaining


def greedy_insert(
    geometry: GridGeometry,
    taxa_data: Mapping[str, PlantTaxon],
    counts: Mapping[str, int],
    spacing_m: Mapping[str, float],
    structural_taxa: set[str],
    *,
    seed: int,
    weights: RuleWeights = RuleWeights(),
    order: str = "constrained",
    context: RuleContext | None = None,
    stop_on_failure: bool = True,
    pair_rule: str = "mean",
    functional_types: Mapping[str, str] | None = None,
) -> GreedyResult:
    """Insert plants one by one into the lowest-energy admissible cell.

    A run is infeasible as soon as one plant has no admissible cell. With
    ``stop_on_failure=False`` the run skips such plants and counts them in
    ``failed_placements`` (used to compare insertion orders, H3).
    """
    if any(count < 0 for count in counts.values()):
        raise ValueError("counts must not be negative")
    if context is None:
        context = RuleContext.build(
            geometry, taxa_data, counts, spacing_m, structural_taxa, weights=weights,
            pair_rule=pair_rule, functional_types=functional_types,
        )
    rng = random.Random(seed)
    sequence = insertion_order(context, taxa_data, counts, rng, order)
    state = LayoutState(context, max(1, len(sequence)))
    evaluations = 0
    failed = 0
    failed_taxon: str | None = None
    for name in sequence:
        taxon = state.index[name]
        candidates = state.feasible_candidates(taxon)
        if not len(candidates):
            failed += 1
            failed_taxon = failed_taxon or name
            if stop_on_failure:
                break
            continue
        energies = state.candidate_energies(candidates, taxon)
        evaluations += len(candidates)
        best = np.flatnonzero(energies <= energies.min() + TIE_TOLERANCE)
        choice = best[rng.randrange(len(best))]
        state.add(candidates[choice], taxon)

    layout = state.to_layout()
    breakdown = state.breakdown()
    feasible = failed == 0
    return GreedyResult(
        layout=layout,
        feasible=feasible,
        energy=breakdown.weighted(context.weights) if feasible else float("inf"),
        evaluations=evaluations,
        failed_taxon=failed_taxon,
        breakdown=breakdown,
        failed_placements=failed,
    )
