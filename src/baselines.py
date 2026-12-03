"""Two comparison starts for the baseline pipeline (E5).

Both build a feasible plan plant by plant, like the greedy, under the same
hard rules (spacing, edge clearance). They differ in the order of the
plants and in how the cell is chosen:

practice  Veitshöchheim mixed planting (LWG Bayern): structural plants
          (Gerüstbildner) first, then every other plant in random order,
          each on a uniformly random allowed cell. No rule scoring at all.
          This is how mixed plantings are laid out by hand today.

varpod    Inspired by VARPOD seed placement (AlphaGarden, Presten et al.,
          arXiv:2111.06014): plants in descending order of size (planting
          distance), each on an allowed cell drawn at random with a weight.
          VARPOD weights cells by a companionship score; our data has no
          such score, so the weight comes from our own rule score:
          w = exp(-(E - E_min) / s), s = standard deviation of the candidate
          scores (uniform if all are equal). Better cells are more likely,
          but not certain.

Neither start always succeeds at the capacity N (a random cell can block
space). Like VARPOD, a start is retried with a new sub-seed until it is
feasible or ``max_attempts`` is reached; the number of attempts is
reported.
"""

from __future__ import annotations

import random
from typing import Mapping

import numpy as np

from .greedy import GreedyResult
from .plant_data import PlantTaxon
from .rules import RuleContext
from .state import LayoutState

STARTS = ("practice", "varpod")


def _sequence(context: RuleContext, counts: Mapping[str, int], rng: random.Random, start: str) -> list[str]:
    plants = [name for name, count in counts.items() for _ in range(count)]
    if start == "practice":
        structural = [n for n in plants if context.traits[n].structural or context.traits[n].functional_rank == 0]
        others = [n for n in plants if not (context.traits[n].structural or context.traits[n].functional_rank == 0)]
        rng.shuffle(structural)
        rng.shuffle(others)
        return structural + others
    if start == "varpod":
        keys = {name: rng.random() for name in counts}  # random ties between taxa of equal size
        return sorted(plants, key=lambda n: (-context.traits[n].spacing_m, keys[n]))
    raise ValueError(f"start must be one of {STARTS}")


def _one_attempt(context: RuleContext, counts: Mapping[str, int], rng: random.Random, start: str,
                 stop_on_failure: bool = True):
    sequence = _sequence(context, counts, rng, start)
    np_rng = np.random.default_rng(rng.getrandbits(63))
    state = LayoutState(context, max(1, len(sequence)))
    evaluations = 0
    failed, failed_taxon = 0, None
    for k, name in enumerate(sequence):
        taxon = state.index[name]
        candidates = state.feasible_candidates(taxon)
        if not len(candidates):
            if stop_on_failure:
                return state, False, name, len(sequence) - k, evaluations
            failed += 1
            failed_taxon = failed_taxon or name
            continue
        if start == "practice":
            choice = int(np_rng.integers(len(candidates)))
        else:
            energies = state.candidate_energies(candidates, taxon)
            evaluations += len(candidates)
            spread = float(np.std(energies))
            if spread <= 1e-15:
                choice = int(np_rng.integers(len(candidates)))
            else:
                w = np.exp(-(energies - energies.min()) / spread)
                choice = int(np_rng.choice(len(candidates), p=w / w.sum()))
        state.add(candidates[choice], taxon)
    return state, failed == 0, failed_taxon, failed, evaluations


def plants_placed(context: RuleContext, counts: Mapping[str, int], *, seed: int, start: str) -> int:
    """One attempt that skips plants with no allowed cell: how many of the
    list's plants a start manages to place (for the capacity comparison)."""
    state, _, _, failed, _ = _one_attempt(context, counts, random.Random(seed * 100_003), start,
                                          stop_on_failure=False)
    return sum(counts.values()) - failed


def baseline_insert(
    context: RuleContext,
    taxa_data: Mapping[str, PlantTaxon],
    counts: Mapping[str, int],
    *,
    seed: int,
    start: str,
    max_attempts: int = 50,
) -> tuple[GreedyResult, int]:
    """Build a plan with the ``practice`` or ``varpod`` start.

    Returns the result and the number of attempts used. If no attempt is
    feasible, the result of the last attempt is returned with
    ``feasible=False`` and the number of plants it could not place."""
    if start not in STARTS:
        raise ValueError(f"start must be one of {STARTS}")
    total_evaluations = 0
    for attempt in range(1, max_attempts + 1):
        rng = random.Random(seed * 100_003 + attempt)
        state, ok, failed_taxon, failed, evaluations = _one_attempt(context, counts, rng, start)
        total_evaluations += evaluations
        if ok:
            break
    breakdown = state.breakdown()
    result = GreedyResult(
        layout=state.to_layout(), feasible=ok,
        energy=breakdown.weighted(context.weights) if ok else float("inf"),
        evaluations=total_evaluations, failed_taxon=failed_taxon, breakdown=breakdown,
        failed_placements=failed,
    )
    return result, attempt
