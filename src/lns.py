"""Large Neighbourhood Search with growth (LNS-G).

Definition and motivation: notes/new_algorithm.md. In short, starting from
a feasible greedy plan:

1. destroy: remove a region of plants (window, worst group, random plants
   or a species patch);
2. repair: put them back one by one with the greedy rule (hardest first,
   each to the free cell with the lowest score);
3. accept or reject the rebuilt plan with the Simulated Annealing rule;
4. growth (optional): every ``growth_every`` iterations, also insert the
   next plant of the supplied list (largest remainder for N + 1). If every
   plant fits, the plan keeps the extra plant.

The best plan is retained: more plants first, then the lower score.
The module is independent of the main pipeline; it is switched on with
``[lns] enabled = true`` in the config (see src/run.py).
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from .capacity import counts_for_total
from .geometry import GridGeometry
from .plant_data import PlantTaxon
from .rules import (
    EPS,
    EnergyBreakdown,
    Layout,
    RuleContext,
    cluster_labels,
    hard_constraint_violations,
    interval_deviation_array,
    sociability_rank,
)
from .state import LayoutState

OPERATORS = ("window", "worst_group", "random", "species_patch")
TIE = 1e-12


@dataclass(frozen=True)
class LNSSettings:
    iterations: int = 400
    initial_temperature: float | str = "auto"
    initial_acceptance: float = 0.05
    final_temperature_ratio: float = 1e-3
    window_m: float = 1.5
    patch_m: float = 2.0
    worst_group_radius_m: float = 1.0
    random_share: float = 0.05
    max_destroy_share: float = 0.15
    growth: bool = False
    growth_every: int = 10
    max_plants: int = 500


@dataclass(frozen=True)
class LNSResult:
    layout: Layout
    initial_energy: float
    best_energy: float
    n_start: int
    n_final: int
    iterations: int
    accepted: int
    repair_failures: int
    growth_attempts: int
    growth_successes: int
    best_breakdown: EnergyBreakdown | None = None
    initial_temperature: float = 0.0
    operator_tried: dict[str, int] = field(default_factory=dict)
    operator_improved: dict[str, int] = field(default_factory=dict)
    trace: tuple[tuple[int, int, float, float], ...] = ()  # (iteration, n, current, best)


def large_neighbourhood_search(
    start: Layout,
    geometry: GridGeometry,
    taxa_data: Mapping[str, PlantTaxon],
    spacing_m: Mapping[str, float],
    structural_taxa: set[str],
    *,
    seed: int,
    context: RuleContext,
    supplied_counts: Mapping[str, int] | None = None,
    settings: LNSSettings = LNSSettings(),
    trace_every: int = 10,
) -> LNSResult:
    """Improve (and with ``settings.growth`` enlarge) a feasible plan."""
    if hard_constraint_violations(start, geometry, context.spacing_m, context.pair_rule,
                                  context.hard_spacing_factor):
        raise ValueError("start layout violates hard constraints")
    if settings.growth and not supplied_counts:
        raise ValueError("growth needs the supplied plant counts")
    rng = random.Random(seed)
    state = LayoutState.from_layout(context, start)
    rank = _repair_rank(state, taxa_data)
    n_start = state.n

    current = state.energy()
    initial = current
    best_key, best_layout, best_breakdown = (state.n, -current), state.to_layout(), state.breakdown()

    temperature = (
        _estimate_temperature(state, rng, rank, settings)
        if settings.initial_temperature == "auto" else float(settings.initial_temperature)
    )
    t0 = temperature
    cooling = settings.final_temperature_ratio ** (1 / max(1, settings.iterations))

    tried = dict.fromkeys(OPERATORS, 0)
    improved = dict.fromkeys(OPERATORS, 0)
    accepted = failures = growth_attempts = growth_successes = 0
    trace = []
    for iteration in range(1, settings.iterations + 1):
        operator = rng.choice(OPERATORS)
        grow = (settings.growth and iteration % settings.growth_every == 0
                and state.n < settings.max_plants)
        snapshot = state.save()
        removed = _destroy(state, operator, rng, settings)
        to_insert = list(removed)
        if grow:
            growth_attempts += 1
            to_insert, extra_removed = _growth_targets(state, supplied_counts, to_insert, rng)
            if extra_removed is None:
                state.restore(snapshot)
                continue
        tried[operator] += 1
        ok = _repair(state, to_insert, rank, rng)
        if not ok:
            failures += 1
            state.restore(snapshot)
            continue
        energy = state.energy()
        n_before = snapshot["n"]
        if grow and state.n > n_before:
            growth_successes += 1
            current = energy
            accepted += 1
        elif energy <= current or rng.random() < math.exp(-(energy - current) / temperature):
            if energy < current - TIE:
                improved[operator] += 1
            current = energy
            accepted += 1
        else:
            state.restore(snapshot)
        key = (state.n, -current)
        if key > best_key:
            best_key, best_layout, best_breakdown = key, state.to_layout(), state.breakdown()
        temperature *= cooling
        if trace_every and iteration % trace_every == 0:
            trace.append((iteration, state.n, current, -best_key[1]))

    return LNSResult(
        layout=best_layout, initial_energy=initial, best_energy=-best_key[1], n_start=n_start,
        n_final=best_key[0], iterations=settings.iterations, accepted=accepted,
        repair_failures=failures, growth_attempts=growth_attempts, growth_successes=growth_successes,
        best_breakdown=best_breakdown, initial_temperature=t0, operator_tried=tried,
        operator_improved=improved, trace=tuple(trace),
    )


# ------------------------------------------------------------------ destroy


def _destroy(state: LayoutState, operator: str, rng: random.Random, s: LNSSettings) -> list[int]:
    """Remove plants and return their taxa (one entry per removed plant)."""
    n = state.n
    cs = state.ctx.cell_size_m
    limit = max(2, int(round(s.max_destroy_share * n)))
    cells = state.cells[:n]
    if operator == "window" or operator == "species_patch":
        side = (s.window_m if operator == "window" else s.patch_m) / cs
        centre = cells[rng.randrange(n)]
        inside = np.all(np.abs(cells - centre) <= side / 2 + EPS, axis=1)
        if operator == "species_patch":
            taxa_inside = sorted({int(t) for t in state.taxon[:n][inside]})
            inside &= state.taxon[:n] == rng.choice(taxa_inside)
        chosen = np.flatnonzero(inside)
    elif operator == "worst_group":
        chosen = _worst_group(state, s.worst_group_radius_m / cs, rng)
    else:
        k = max(2, int(round(s.random_share * n)))
        chosen = np.array(rng.sample(range(n), min(k, n)))
    if len(chosen) > limit:
        chosen = np.array(rng.sample(list(chosen), limit))
    return _remove_indices(state, chosen)


def _worst_group(state: LayoutState, radius_cells: float, rng: random.Random) -> np.ndarray:
    """The same-taxon cluster furthest from its sociability range, plus
    every plant within ``radius_cells`` of it."""
    n = state.n
    candidates = []
    for taxon in {int(t) for t in state.taxon[:n]}:
        intervals = state.t_intervals[taxon]
        if not intervals:
            continue
        members = state.members(taxon)
        labels, sizes = cluster_labels(state.cells[members], state.t_group2[taxon])
        dev = interval_deviation_array(sizes, intervals)
        for k in np.flatnonzero(dev > 0):
            candidates.append((float(dev[k]), members[labels == k]))
    if not candidates:
        return np.array(rng.sample(range(n), min(2, n)))
    worst = max(c[0] for c in candidates)
    group = rng.choice([c[1] for c in candidates if c[0] >= worst - TIE])
    d2 = ((state.cells[:n, None, :] - state.cells[group][None, :, :]) ** 2).sum(axis=2).min(axis=1)
    return np.flatnonzero(d2 <= radius_cells ** 2 + EPS)


def _remove_indices(state: LayoutState, indices) -> list[int]:
    taxa = [int(state.taxon[i]) for i in indices]
    for i in sorted((int(i) for i in indices), reverse=True):  # high first: swap-with-last stays valid
        state.remove(i)
    return taxa


# ------------------------------------------------------------------- growth


def _growth_targets(state, supplied, to_insert, rng):
    """Plants to insert so the plan holds the largest-remainder counts for
    N + 1. Rarely the rounding also takes one plant away from another
    taxon; that plant is removed here. Returns (to_insert, removed) or
    (None, None) if the target cannot be reached."""
    current = np.bincount(np.concatenate([state.taxon[: state.n], np.array(to_insert, dtype=int)]),
                          minlength=len(state.names))
    total = int(current.sum()) + 1
    target = counts_for_total(supplied, total)
    insert = list(to_insert)
    removed = []
    for name, count in target.items():
        t = state.index[name]
        diff = count - int(current[t])
        if diff > 0:
            insert += [t] * diff
        elif diff < 0:
            for _ in range(-diff):
                if t in insert:
                    insert.remove(t)
                    continue
                members = state.members(t)
                if not len(members):
                    return None, None
                _remove_indices(state, [rng.choice(list(members))])
                removed.append(t)
    return insert, removed


# ------------------------------------------------------------------- repair


def _repair_rank(state: LayoutState, taxa_data) -> list[tuple]:
    """Greedy order key per taxon (same criteria as greedy insertion)."""
    traits = [state.ctx.traits[n] for n in state.names]
    return [
        (len(state.admissible[t]), -traits[t].spacing_m, sociability_rank(taxa_data[state.names[t]]),
         traits[t].functional_rank)
        for t in range(len(state.names))
    ]


def _repair(state: LayoutState, taxa: list[int], rank, rng: random.Random) -> bool:
    keys = {t: rng.random() for t in set(taxa)}
    for taxon in sorted(taxa, key=lambda t: (*rank[t], keys[t])):
        candidates = state.feasible_candidates(taxon)
        if not len(candidates):
            return False
        energies = state.candidate_energies(candidates, taxon)
        best = np.flatnonzero(energies <= energies.min() + TIE)
        state.add(candidates[best[rng.randrange(len(best))]], taxon)
    return True


def _estimate_temperature(state, rng, rank, s: LNSSettings, samples: int = 20) -> float:
    """T0 so an average uphill rebuild is accepted with ``initial_acceptance``."""
    base = state.energy()
    uphill = []
    for _ in range(samples):
        snap = state.save()
        removed = _destroy(state, rng.choice(OPERATORS), rng, s)
        if _repair(state, removed, rank, rng):
            delta = state.energy() - base
            if delta > TIE:
                uphill.append(delta)
        state.restore(snap)
    if not uphill:
        return 1e-3
    return float(np.mean(uphill)) / -math.log(s.initial_acceptance)
