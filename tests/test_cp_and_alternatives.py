"""E6 constraint programming models and the alternative-plans tool."""

import numpy as np
import pytest

from src.capacity import counts_for_total, spacing_map
from src.geometry import geometry_from_mask, resolve_geometry
from src.greedy import greedy_insert
from src.plant_data import load_plant_list
from src.rules import RuleContext, energy, hard_constraint_violations

from tests.test_universal import FALLBACK, write_test_beds, write_test_list


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    folder = tmp_path_factory.mktemp("cp")
    inputs = write_test_list(folder)
    areas = write_test_beds(folder)
    plants = load_plant_list(inputs, folder)
    spacing = spacing_map(plants.taxa, fallbacks_cm=FALLBACK)
    return folder, plants, spacing, areas


def test_cp_models_respect_the_hard_rules(world):
    pytest.importorskip("ortools")
    from src.cp_models import solve_grid, solve_interval

    _, plants, spacing, _ = world
    geometry = geometry_from_mask(np.ones((10, 10), dtype=bool), 0.2)
    counts = counts_for_total(plants.quantities, 12)
    for solve in (solve_grid, solve_interval):
        result = solve(geometry, counts, spacing, time_limit=20)
        assert result.found
        assert hard_constraint_violations(result.layout, geometry, spacing) == 0
        got = {}
        for name in result.layout.taxa:
            got[name] = got.get(name, 0) + 1
        assert got == {k: v for k, v in counts.items() if v}


def test_interval_model_is_never_less_strict_than_grid(world):
    pytest.importorskip("ortools")
    from src.cp_models import solve_grid, solve_interval

    _, plants, spacing, _ = world
    geometry = geometry_from_mask(np.ones((6, 6), dtype=bool), 0.2)
    for n in (6, 9, 12, 16):
        counts = counts_for_total(plants.quantities, n)
        a = solve_grid(geometry, counts, spacing, time_limit=20)
        b = solve_interval(geometry, counts, spacing, time_limit=20)
        assert a.status != "UNKNOWN" and b.status != "UNKNOWN"
        if not a.found:
            assert not b.found  # the boxes are stricter than the real rule


def test_pick_from_seeds_keeps_quality_and_picks_different_plans(world):
    from src.alternatives import pick_from_seeds, sample_alternatives

    folder, plants, spacing, areas = world
    geometry = resolve_geometry("l_shape", 0.2, areas, folder)
    context = RuleContext.build(geometry, plants.taxa, plants.quantities, spacing, plants.structural,
                                functional_types=plants.functional_types)
    plans = [greedy_insert(geometry, plants.taxa, plants.quantities, spacing, plants.structural, seed=s,
                           context=context).layout for s in range(6)]
    scores = [energy(p, context).weighted(context.weights) for p in plans]
    picked, d = pick_from_seeds(plans, scores, k=3, tolerance=0.5)
    assert picked[0] == int(np.argmin(scores))
    assert len(set(picked)) == len(picked)
    assert all(scores[i] <= min(scores) * 1.5 + 1e-12 for i in picked)
    assert np.allclose(d, d.T) and np.all(np.diag(d) == 0)
    alt = sample_alternatives(plans[picked[0]], context, seed=0, steps=600, thin=50, k=3, tolerance=0.05)
    assert alt.energies[0] == pytest.approx(scores[picked[0]])
    for plan, e in zip(alt.plans, alt.energies):
        assert hard_constraint_violations(plan, geometry, spacing) == 0
        assert e <= alt.energies[0] * 1.05 + 1e-12
