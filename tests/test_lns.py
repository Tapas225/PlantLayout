"""Large Neighbourhood Search with growth (src/lns.py)."""

from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from src.capacity import counts_for_total, spacing_map
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.lns import LNSSettings, large_neighbourhood_search
from src.pilot import prepare_exclusion_pilot
from src.plant_data import load_dataset, load_report_functional_types, structural_taxa
from src.rules import RuleContext, energy, hard_constraint_violations

ROOT = Path(__file__).parents[1]


@pytest.fixture(scope="module")
def setup():
    d = load_dataset(ROOT / "data/raw/Plant_traits_list_C.csv", ROOT / "data/raw/optimization_report_C.txt")
    taxa, supplied = prepare_exclusion_pilot(d.taxa, d.quantities, excluded_taxa={"Epilobium angustifolium 'Album'"})
    spacing = spacing_map(taxa, fallbacks_cm={"Cichorium intybus var. sativum": 50})
    structural = structural_taxa(ROOT / "data/raw/optimization_report_C.txt")
    types = load_report_functional_types(ROOT / "data/raw/optimization_report_C.txt")
    geometry = build_geometry("path")
    counts = counts_for_total(supplied, 110)
    context = RuleContext.build(geometry, taxa, counts, spacing, structural, functional_types=types)
    start = greedy_insert(geometry, taxa, counts, spacing, structural, seed=4, context=context)
    assert start.feasible
    return taxa, supplied, spacing, structural, geometry, context, start


def _run(setup, seed=0, **kw):
    taxa, supplied, spacing, structural, geometry, context, start = setup
    settings = LNSSettings(**{"iterations": 60, **kw})
    return large_neighbourhood_search(
        start.layout, geometry, taxa, spacing, structural, seed=seed, context=context,
        supplied_counts=supplied, settings=settings,
    )


def test_lns_keeps_plants_and_never_gets_worse(setup):
    *_, geometry, context, start = setup
    result = _run(setup)
    assert result.best_energy <= result.initial_energy + 1e-12
    assert result.n_final == result.n_start == len(start.layout.taxa)
    assert Counter(result.layout.taxa) == Counter(start.layout.taxa)
    assert hard_constraint_violations(result.layout, geometry, context.spacing_m) == 0
    assert result.best_energy == pytest.approx(energy(result.layout, context).weighted(context.weights), abs=1e-9)
    assert sum(result.operator_tried.values()) > 0


def test_lns_is_reproducible(setup):
    a, b = _run(setup, seed=7), _run(setup, seed=7)
    assert a.best_energy == b.best_energy
    assert np.array_equal(a.layout.positions_m, b.layout.positions_m)
    assert a.layout.taxa == b.layout.taxa


def test_lns_growth_adds_plants_with_supplied_proportions(setup):
    taxa, supplied, spacing, structural, geometry, context, start = setup
    result = _run(setup, iterations=80, growth=True, growth_every=4)
    assert result.growth_attempts > 0
    assert result.n_final >= result.n_start
    assert result.n_final == result.n_start + result.growth_successes
    assert hard_constraint_violations(result.layout, geometry, context.spacing_m) == 0
    assert dict(Counter(result.layout.taxa)) == {
        k: v for k, v in counts_for_total(supplied, result.n_final).items() if v
    }
    assert result.best_energy == pytest.approx(energy(result.layout, context).weighted(context.weights), abs=1e-9)


def test_growth_requires_supplied_counts(setup):
    taxa, supplied, spacing, structural, geometry, context, start = setup
    with pytest.raises(ValueError):
        large_neighbourhood_search(start.layout, geometry, taxa, spacing, structural, seed=0,
                                   context=context, settings=LNSSettings(iterations=5, growth=True))


def test_switch_off_changes_nothing_and_on_adds_lns_rows(setup):
    from src.experiments import RunOutput, run_experiments

    taxa, supplied, spacing, structural, geometry, context, start = setup
    counts = counts_for_total(supplied, 40)
    common = dict(seeds=[0], annealing_iterations=200, methods=("constrained", "sa"))
    off = run_experiments({"path": geometry}, taxa, counts, spacing, structural, **common)
    again = run_experiments({"path": geometry}, taxa, counts, spacing, structural, **common)
    assert {r.method for r in off} == {"greedy_constrained", "greedy_sa"}
    assert [r.energy for r in off] == [r.energy for r in again]
    on = run_experiments({"path": geometry}, taxa, counts, spacing, structural, **common,
                         lns=LNSSettings(iterations=20, growth=True, growth_every=2), supplied_counts=supplied)
    assert {r.method for r in on} == {"greedy_constrained", "greedy_sa", "greedy_lns", "greedy_lns_growth"}
    assert [r.energy for r in on if r.method in ("greedy_constrained", "greedy_sa")] == [r.energy for r in off]
    assert all(r.hard_violations == 0 for r in on)
    growth = next(r for r in on if r.method == "greedy_lns_growth")
    assert growth.plants_placed >= 40


@pytest.mark.parametrize("kind", ["pair_max", "soft_spacing"])
def test_lns_respects_other_spacing_models(setup, kind):
    from src.rules import RuleWeights

    taxa, supplied, spacing, structural, geometry, _, _ = setup
    counts = counts_for_total(supplied, 90 if kind == "pair_max" else 160)
    kw = dict(pair_rule="max") if kind == "pair_max" else dict(hard_spacing_factor=0.5, weights=RuleWeights(spacing=1.0))
    context = RuleContext.build(geometry, taxa, counts, spacing, structural, **kw)
    start = greedy_insert(geometry, taxa, counts, spacing, structural, seed=2, context=context)
    assert start.feasible
    result = large_neighbourhood_search(start.layout, geometry, taxa, spacing, structural, seed=1, context=context,
                                        supplied_counts=supplied,
                                        settings=LNSSettings(iterations=40, growth=True, growth_every=4))
    assert hard_constraint_violations(result.layout, geometry, spacing, context.pair_rule,
                                      context.hard_spacing_factor) == 0
    assert result.best_energy == pytest.approx(energy(result.layout, context).weighted(context.weights), abs=1e-9)
