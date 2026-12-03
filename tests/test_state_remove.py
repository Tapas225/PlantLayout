"""LayoutState.remove / save / restore must stay exact (LNS relies on them)."""

import random
from pathlib import Path

import numpy as np
import pytest

from src.capacity import counts_for_total, spacing_map
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.pilot import prepare_exclusion_pilot
from src.plant_data import load_dataset, structural_taxa
from src.rules import RuleContext, RuleWeights, energy, hard_constraint_violations
from src.state import LayoutState

ROOT = Path(__file__).parents[1]


@pytest.fixture(scope="module")
def setup():
    d = load_dataset(ROOT / "data/raw/Plant_traits_list_C.csv", ROOT / "data/raw/optimization_report_C.txt")
    taxa, counts = prepare_exclusion_pilot(d.taxa, d.quantities, excluded_taxa={"Epilobium angustifolium 'Album'"})
    spacing = spacing_map(taxa, fallbacks_cm={"Cichorium intybus var. sativum": 50})
    structural = structural_taxa(ROOT / "data/raw/optimization_report_C.txt")
    return taxa, counts_for_total(counts, 120), spacing, structural


def _check(state, context):
    ref = energy(state.to_layout(), context)
    for name, value in ref.as_dict().items():
        assert state.breakdown().as_dict()[name] == pytest.approx(value, abs=1e-9), name


@pytest.mark.parametrize("soft", [False, True])
def test_remove_add_sequences_stay_exact(setup, soft):
    taxa, counts, spacing, structural = setup
    geometry = build_geometry("hole")
    kwargs = dict(weights=RuleWeights(spacing=1.0), hard_spacing_factor=0.5) if soft else {}
    context = RuleContext.build(geometry, taxa, counts, spacing, structural, **kwargs)
    start = greedy_insert(geometry, taxa, counts, spacing, structural, seed=3, context=context)
    state = LayoutState.from_layout(context, start.layout)
    rng = random.Random(0)
    for step in range(60):
        if rng.random() < 0.5 and state.n > 5:
            state.remove(rng.randrange(state.n))
        else:
            t = rng.randrange(len(state.names))
            cand = state.feasible_candidates(t)
            if len(cand):
                state.add(cand[rng.randrange(len(cand))], t)
        if step % 6 == 0:
            _check(state, context)
            assert hard_constraint_violations(state.to_layout(), geometry, spacing, "mean",
                                              context.hard_spacing_factor) == 0
    _check(state, context)


def test_save_restore_is_exact(setup):
    taxa, counts, spacing, structural = setup
    geometry = build_geometry("rectangle")
    context = RuleContext.build(geometry, taxa, counts, spacing, structural)
    start = greedy_insert(geometry, taxa, counts, spacing, structural, seed=1, context=context)
    state = LayoutState.from_layout(context, start.layout)
    before_energy, before_layout = state.energy(), state.to_layout()
    snap = state.save()
    for _ in range(10):
        state.remove(0)
    t = state.index["Cardamine trifolia"]
    state.add(state.feasible_candidates(t)[0], t)
    assert state.energy() != before_energy
    state.restore(snap)
    assert state.energy() == before_energy
    assert np.array_equal(state.to_layout().positions_m, before_layout.positions_m)
    assert state.to_layout().taxa == before_layout.taxa
    _check(state, context)
