"""Simulated Annealing improvement of a feasible greedy layout."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from .geometry import GridGeometry
from .plant_data import PlantTaxon
from .rules import EnergyBreakdown, Layout, RuleContext, RuleWeights, hard_constraint_violations
from .state import LayoutState

MOVES = ("shift", "swap", "group")


@dataclass(frozen=True)
class AnnealingResult:
    """Best plan and run statistics from one annealing run."""

    layout: Layout
    initial_energy: float
    best_energy: float
    evaluations: int
    accepted_moves: int
    best_breakdown: EnergyBreakdown | None = None
    proposed: dict[str, int] = field(default_factory=dict)
    accepted: dict[str, int] = field(default_factory=dict)
    trace: tuple[tuple[int, float, float, float], ...] = ()  # (iter, T, current, best)
    initial_temperature: float = 0.0
    cooling_rate: float = 0.0


def simulated_annealing(
    start: Layout,
    geometry: GridGeometry,
    taxa_data: Mapping[str, PlantTaxon],
    spacing_m: Mapping[str, float],
    structural_taxa: set[str],
    *,
    seed: int,
    iterations: int = 20_000,
    initial_temperature: float | str = 10.0,
    cooling_rate: float | str = 0.9995,
    initial_acceptance: float = 0.5,
    final_temperature_ratio: float = 1e-3,
    weights: RuleWeights = RuleWeights(),
    context: RuleContext | None = None,
    shift_radius_cells: int = 5,
    group_shift_cells: int = 2,
    trace_every: int = 100,
) -> AnnealingResult:
    """Improve a feasible layout with shift, swap and group moves.

    shift: one plant to a feasible cell within ``shift_radius_cells``.
    swap:  exchange the taxa of two plants of different taxa (spacing and
           clearance are rechecked at both positions).
    group: move one same-taxon cluster by up to ``group_shift_cells``.
    Infeasible proposals are rejected; the best plan found is retained.

    ``initial_temperature="auto"`` samples random moves at the start and
    sets T0 so that an average uphill move is accepted with probability
    ``initial_acceptance``. ``cooling_rate="auto"`` lowers T geometrically
    to ``final_temperature_ratio * T0`` over the run.
    """
    if iterations < 0:
        raise ValueError("iterations must not be negative")
    if context is None:
        counts: dict[str, int] = {}
        for name in start.taxa:
            counts[name] = counts.get(name, 0) + 1
        context = RuleContext.build(
            geometry, taxa_data, counts, spacing_m, structural_taxa, weights=weights
        )
    if hard_constraint_violations(start, geometry, context.spacing_m, context.pair_rule, context.hard_spacing_factor):
        raise ValueError("start layout violates hard constraints")

    rng = random.Random(seed)
    state = LayoutState.from_layout(context, start)
    if initial_temperature == "auto":
        initial_temperature = estimate_initial_temperature(
            state, random.Random(seed + 1_000_003), shift_radius_cells,
            group_shift_cells, acceptance=initial_acceptance,
        )
    if cooling_rate == "auto":
        cooling_rate = final_temperature_ratio ** (1 / max(1, iterations))
    if float(initial_temperature) <= 0 or not 0 < float(cooling_rate) <= 1:
        raise ValueError("invalid annealing parameters")
    initial_temperature, cooling_rate = float(initial_temperature), float(cooling_rate)
    current = state.energy()
    initial = current
    best, best_snapshot = current, state.snapshot()
    best_breakdown = state.breakdown()
    proposed = dict.fromkeys(MOVES, 0)
    accepted = dict.fromkeys(MOVES, 0)
    evaluations = 1
    temperature = initial_temperature
    trace: list[tuple[int, float, float, float]] = []

    for iteration in range(iterations):
        move = rng.choice(MOVES) if state.n else None
        undo = _apply_random_move(state, move, rng, shift_radius_cells, group_shift_cells)
        if undo is not None:
            proposed[move] += 1
            energy = state.energy()
            evaluations += 1
            delta = energy - current
            if delta <= 0 or rng.random() < math.exp(-delta / temperature):
                current = energy
                accepted[move] += 1
                if current < best - 1e-12:
                    best, best_snapshot = current, state.snapshot()
                    best_breakdown = state.breakdown()
            else:
                undo()
        temperature *= cooling_rate
        if trace_every and iteration % trace_every == 0:
            trace.append((iteration, temperature, current, best))

    return AnnealingResult(
        layout=state.layout_from_snapshot(best_snapshot),
        initial_energy=initial,
        best_energy=best,
        evaluations=evaluations,
        accepted_moves=sum(accepted.values()),
        best_breakdown=best_breakdown,
        proposed=proposed,
        accepted=accepted,
        trace=tuple(trace),
        initial_temperature=initial_temperature,
        cooling_rate=cooling_rate,
    )


def estimate_initial_temperature(
    state: LayoutState,
    rng: random.Random,
    shift_radius: int,
    group_shift: int,
    *,
    samples: int = 200,
    acceptance: float = 0.5,
) -> float:
    """T0 with ``exp(-mean uphill dE / T0) = acceptance`` (state unchanged)."""
    base = state.energy()
    uphill: list[float] = []
    for _ in range(samples):
        undo = _apply_random_move(state, rng.choice(MOVES), rng, shift_radius, group_shift)
        if undo is None:
            continue
        delta = state.energy() - base
        undo()
        if delta > 1e-12:
            uphill.append(delta)
    if not uphill:
        return 1e-3
    return float(np.mean(uphill)) / -math.log(acceptance)


def _apply_random_move(state: LayoutState, move, rng, shift_radius, group_shift):
    """Apply a feasible random move and return a function that undoes it."""
    if move is None:
        return None
    n = state.n
    if move == "shift":
        i = rng.randrange(n)
        offset = _random_offset(rng, shift_radius)
        new = state.cells[i] + offset
        if not state.feasible(new, int(state.taxon[i]), exclude=(i,)):
            return None
        old = state.cells[i].copy()
        state.move([i], [new])
        return lambda: state.move([i], [old])

    if move == "swap":
        for _ in range(10):
            i, j = rng.randrange(n), rng.randrange(n)
            if state.taxon[i] != state.taxon[j]:
                break
        else:
            return None
        ti, tj = int(state.taxon[i]), int(state.taxon[j])
        if not (
            state.feasible(state.cells[i], tj, exclude=(i, j))
            and state.feasible(state.cells[j], ti, exclude=(i, j))
        ):
            return None
        state.relabel([i, j], [tj, ti])
        return lambda: state.relabel([i, j], [ti, tj])

    i = rng.randrange(n)
    group = state.cluster_of(i)
    offset = _random_offset(rng, group_shift)
    old = state.cells[group].copy()
    new = old + offset
    exclude = tuple(int(k) for k in group)
    for k, cell in zip(group, new):
        if not state.feasible(cell, int(state.taxon[k]), exclude=exclude):
            return None
    state.move(group, new)
    return lambda: state.move(group, old)


def _random_offset(rng: random.Random, radius: int) -> np.ndarray:
    while True:
        dr, dc = rng.randint(-radius, radius), rng.randint(-radius, radius)
        if dr or dc:
            return np.array([dr, dc])
