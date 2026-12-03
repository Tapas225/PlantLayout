"""The two comparison starts (practice, VARPOD-style) of E5."""

import numpy as np
import pytest

from src.baselines import _sequence, baseline_insert, plants_placed
from src.capacity import spacing_map
from src.geometry import resolve_geometry
from src.plant_data import load_plant_list
from src.rules import RuleContext, energy, hard_constraint_violations

from tests.test_universal import FALLBACK, write_test_beds, write_test_list


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    folder = tmp_path_factory.mktemp("baselines")
    inputs = write_test_list(folder)
    areas = write_test_beds(folder)
    plants = load_plant_list(inputs, folder)
    spacing = spacing_map(plants.taxa, fallbacks_cm=FALLBACK)
    geometry = resolve_geometry("l_shape", 0.2, areas, folder)
    context = RuleContext.build(geometry, plants.taxa, plants.quantities, spacing, plants.structural,
                                functional_types=plants.functional_types)
    return plants, spacing, geometry, context


@pytest.mark.parametrize("start", ["practice", "varpod"])
def test_start_is_feasible_reproducible_and_scored_exactly(world, start):
    plants, spacing, geometry, context = world
    a, tries = baseline_insert(context, plants.taxa, plants.quantities, seed=3, start=start)
    b, _ = baseline_insert(context, plants.taxa, plants.quantities, seed=3, start=start)
    assert a.feasible and tries >= 1
    assert a.layout.taxa == b.layout.taxa and np.allclose(a.layout.positions_m, b.layout.positions_m)
    assert hard_constraint_violations(a.layout, geometry, spacing) == 0
    assert sorted(a.layout.taxa) == sorted(n for n, k in plants.quantities.items() for _ in range(k))
    assert a.energy == pytest.approx(energy(a.layout, context).weighted(context.weights), abs=1e-9)


def test_orders(world):
    import random

    plants, _, _, context = world
    practice = _sequence(context, plants.quantities, random.Random(0), "practice")
    n_structural = sum(k for n, k in plants.quantities.items() if n in plants.structural)
    assert set(practice[:n_structural]) == plants.structural  # structural plants first
    varpod = _sequence(context, plants.quantities, random.Random(0), "varpod")
    sizes = [context.traits[n].spacing_m for n in varpod]
    assert sizes == sorted(sizes, reverse=True)  # biggest first


def test_plants_placed_counts_skipped_plants(world):
    plants, _, _, context = world
    too_many = {n: 6 * k for n, k in plants.quantities.items()}  # far beyond what fits
    placed = plants_placed(context, too_many, seed=0, start="practice")
    assert 0 < placed < sum(too_many.values())


def test_unknown_start_is_refused(world):
    plants, _, _, context = world
    with pytest.raises(ValueError):
        baseline_insert(context, plants.taxa, plants.quantities, seed=0, start="genetic")
