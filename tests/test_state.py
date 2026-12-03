"""The incremental state must reproduce the full reference energy exactly."""

import random
from pathlib import Path

import numpy as np
import pytest

from src.annealing import _apply_random_move
from src.capacity import counts_for_total, spacing_map
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.pilot import prepare_exclusion_pilot
from src.plant_data import load_dataset, structural_taxa
from src.rules import Layout, RuleContext, cells_to_positions, energy, hard_constraint_violations
from src.state import LayoutState

ROOT = Path(__file__).parents[1]
EXCLUDED = {"Epilobium angustifolium 'Album'"}


@pytest.fixture(scope="module")
def setup():
    dataset = load_dataset(
        ROOT / "data/raw/Plant_traits_list_C.csv",
        ROOT / "data/raw/optimization_report_C.txt",
    )
    taxa, counts = prepare_exclusion_pilot(dataset.taxa, dataset.quantities, excluded_taxa=EXCLUDED)
    spacing = spacing_map(taxa, fallbacks_cm={"Cichorium intybus var. sativum": 50})
    structural = structural_taxa(ROOT / "data/raw/optimization_report_C.txt")
    counts = counts_for_total(counts, 60)
    return taxa, counts, spacing, structural


def _assert_matches(state: LayoutState, context: RuleContext) -> None:
    reference = energy(state.to_layout(), context)
    incremental = state.breakdown()
    for name, value in reference.as_dict().items():
        assert incremental.as_dict()[name] == pytest.approx(value, abs=1e-9), name


@pytest.mark.parametrize("geometry_name", ["rectangle", "path", "hole"])
def test_greedy_candidate_energies_match_full_reference(setup, geometry_name) -> None:
    taxa, counts, spacing, structural = setup
    geometry = build_geometry(geometry_name)
    context = RuleContext.build(geometry, taxa, counts, spacing, structural)
    state = LayoutState(context, 80)
    rng = random.Random(0)
    names = [n for n, c in counts.items() for _ in range(c)]
    rng.shuffle(names)
    for step, name in enumerate(names):
        taxon = state.index[name]
        candidates = state.feasible_candidates(taxon)
        energies = state.candidate_energies(candidates, taxon)
        if step % 7 == 0:
            for k in rng.sample(range(len(candidates)), min(5, len(candidates))):
                trial = state.to_layout()
                trial = Layout(
                    np.vstack([trial.positions_m, cells_to_positions(candidates[k], context.cell_size_m)]),
                    (*trial.taxa, name),
                )
                expected = energy(trial, context).weighted(context.weights)
                assert energies[k] == pytest.approx(expected, abs=1e-9)
        state.add(candidates[rng.randrange(len(candidates))], taxon)
        _assert_matches(state, context) if step % 10 == 0 else None
    _assert_matches(state, context)


def test_annealing_moves_and_undo_stay_exact(setup) -> None:
    taxa, counts, spacing, structural = setup
    geometry = build_geometry("hole")
    context = RuleContext.build(geometry, taxa, counts, spacing, structural)
    start = greedy_insert(geometry, taxa, counts, spacing, structural, seed=1, context=context)
    assert start.feasible
    state = LayoutState.from_layout(context, start.layout)
    rng = random.Random(5)
    applied = 0
    for step in range(300):
        move = rng.choice(("shift", "swap", "group"))
        before = state.energy()
        undo = _apply_random_move(state, move, rng, 5, 2)
        if undo is None:
            continue
        applied += 1
        layout = state.to_layout()
        assert hard_constraint_violations(layout, geometry, spacing) == 0
        if step % 3 == 0:
            _assert_matches(state, context)
        if rng.random() < 0.5:
            undo()
            assert state.energy() == pytest.approx(before, abs=1e-12)
    assert applied > 50
    _assert_matches(state, context)


def test_greedy_result_matches_reference(setup) -> None:
    taxa, counts, spacing, structural = setup
    geometry = build_geometry("path")
    context = RuleContext.build(geometry, taxa, counts, spacing, structural)
    result = greedy_insert(geometry, taxa, counts, spacing, structural, seed=3, context=context)
    assert result.feasible
    assert len(result.layout.taxa) == sum(counts.values())
    assert hard_constraint_violations(result.layout, geometry, spacing) == 0
    assert result.energy == pytest.approx(energy(result.layout, context).weighted(context.weights), abs=1e-9)
