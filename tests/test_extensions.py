"""Tests for the E3 options, restart baseline, statistics and stability."""

from pathlib import Path

import numpy as np
import pytest

from src.analysis import holm, mcnemar_exact
from src.capacity import spacing_map
from src.experiments import RunOutput, layout_distance, layout_stability, run_experiments
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.plant_data import load_dataset, load_traits_csv
from src.rules import Layout, RuleContext, energy, hard_constraint_violations
from src.state import LayoutState

ROOT = Path(__file__).parents[1]


@pytest.fixture(scope="module")
def dataset():
    return load_dataset(
        ROOT / "data/raw/Plant_traits_list_C.csv",
        ROOT / "data/raw/optimization_report_C.txt",
    )


def test_max_pair_rule_is_stricter_than_mean(dataset) -> None:
    geometry = build_geometry("rectangle")
    spacing = {"Lathyrus pratensis": 0.8, "Cardamine trifolia": 0.2}
    # 0.6 m apart: mean rule needs 0.5 m (ok), max rule needs 0.8 m (violation)
    layout = Layout(np.array([[2.0, 2.0], [2.6, 2.0]]), ("Lathyrus pratensis", "Cardamine trifolia"))
    assert hard_constraint_violations(layout, geometry, spacing, "mean") == 0
    assert hard_constraint_violations(layout, geometry, spacing, "max") == 1


def test_state_respects_max_pair_rule(dataset) -> None:
    geometry = build_geometry("rectangle")
    counts = {"Lathyrus pratensis": 4, "Cardamine trifolia": 12}
    spacing = {"Lathyrus pratensis": 0.8, "Cardamine trifolia": 0.2}
    context = RuleContext.build(geometry, dataset.taxa, counts, spacing, set(), pair_rule="max")
    result = greedy_insert(geometry, dataset.taxa, counts, spacing, set(), seed=0, context=context)
    assert result.feasible
    assert hard_constraint_violations(result.layout, geometry, spacing, "max") == 0
    state = LayoutState.from_layout(context, result.layout)
    assert state.energy() == pytest.approx(energy(result.layout, context).weighted(context.weights), abs=1e-9)


def test_upper_spacing_trait_is_used() -> None:
    taxa = load_traits_csv(ROOT / "data/raw/Plant_traits_list_C.csv")
    selected = {"Lathyrus pratensis": taxa["Lathyrus pratensis"]}
    assert spacing_map(selected) == {"Lathyrus pratensis": 0.8}
    assert spacing_map(selected, trait="Pflanzabstand bis") == {"Lathyrus pratensis": 1.2}


def test_restart_baseline_is_never_worse_than_its_first_run(dataset) -> None:
    geometry = build_geometry("rectangle")
    counts = {"Cardamine trifolia": 6, "Lathyrus pratensis": 3, "Centaurea jacea": 4}
    spacing = {"Cardamine trifolia": 0.2, "Lathyrus pratensis": 0.8, "Centaurea jacea": 0.3}
    output = RunOutput()
    records = run_experiments(
        {"rectangle": geometry}, dataset.taxa, counts, spacing, {"Centaurea jacea"},
        seeds=[0, 1], annealing_iterations=50, restarts=4, output=output,
    )
    restarts = [r for r in records if r.method == "greedy_restarts"]
    constrained = {r.seed: r for r in records if r.method == "greedy_constrained"}
    assert len(restarts) == 2
    for record in restarts:
        assert record.energy <= constrained[record.seed].energy + 1e-12
        assert record.hard_violations == 0
    assert all(r.hard_violations == 0 for r in records)
    rows = layout_stability(output)
    assert {row["method"] for row in rows} >= {"greedy_constrained", "greedy_sa", "greedy_restarts"}


def test_layout_distance_is_zero_for_identical_plans() -> None:
    a = Layout(np.array([[0.0, 0.0], [1.0, 1.0]]), ("A", "B"))
    b = Layout(np.array([[0.0, 0.4], [1.0, 1.0]]), ("A", "B"))
    assert layout_distance(a, a) == 0.0
    assert layout_distance(a, b) == pytest.approx(0.2)


def test_mcnemar_and_holm() -> None:
    fail_constrained = np.array([False] * 10)
    fail_random = np.array([True] * 8 + [False] * 2)
    assert mcnemar_exact(fail_constrained, fail_random) == pytest.approx(0.5**8)
    assert mcnemar_exact(fail_constrained, fail_constrained) == 1.0
    assert holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])


@pytest.mark.parametrize("geometry_name", ["rectangle", "hole"])
def test_soft_spacing_matches_reference_in_greedy_and_moves(dataset, geometry_name) -> None:
    import random as _random

    from src.annealing import _apply_random_move
    from src.capacity import counts_for_total
    from src.pilot import prepare_exclusion_pilot
    from src.plant_data import structural_taxa

    taxa, counts = prepare_exclusion_pilot(
        dataset.taxa, dataset.quantities, excluded_taxa={"Epilobium angustifolium 'Album'"}
    )
    spacing = spacing_map(taxa, fallbacks_cm={"Cichorium intybus var. sativum": 50})
    structural = structural_taxa(ROOT / "data/raw/optimization_report_C.txt")
    counts = counts_for_total(counts, 220)
    geometry = build_geometry(geometry_name)
    from src.rules import RuleWeights
    context = RuleContext.build(
        geometry, taxa, counts, spacing, structural,
        weights=RuleWeights(spacing=1.0), hard_spacing_factor=0.5,
    )
    result = greedy_insert(geometry, taxa, counts, spacing, structural, seed=2, context=context)
    assert result.feasible
    reference = energy(result.layout, context)
    assert reference.spacing > 0  # plants are closer than recommended
    assert result.energy == pytest.approx(reference.weighted(context.weights), abs=1e-9)
    assert hard_constraint_violations(result.layout, geometry, spacing, "mean", 0.5) == 0
    state = LayoutState.from_layout(context, result.layout)
    rng = _random.Random(1)
    for step in range(150):
        undo = _apply_random_move(state, rng.choice(("shift", "swap", "group")), rng, 5, 2)
        if undo is not None and rng.random() < 0.5:
            undo()
        if step % 25 == 0:
            assert state.energy() == pytest.approx(
                energy(state.to_layout(), context).weighted(context.weights), abs=1e-9
            )


def test_monthly_coverage_counts_occupied_blocks(dataset) -> None:
    from src.experiments import monthly_coverage

    counts = {"Cardamine trifolia": 1, "Hieracium umbellatum": 1}
    spacing = {"Cardamine trifolia": 0.2, "Hieracium umbellatum": 0.2}
    context = RuleContext.build(build_geometry("rectangle"), dataset.taxa, counts, spacing, set(),
                                plants_per_block=1)
    layout = Layout(np.array([[0.4, 0.4], [4.0, 9.0]]), ("Cardamine trifolia", "Hieracium umbellatum"))
    coverage = monthly_coverage(layout, context)
    assert coverage[4] == pytest.approx(0.5)   # April: only the Cardamine block
    assert coverage[10] == pytest.approx(0.5)  # October: only the Hieracium block
    assert 7 not in coverage  # July: neither taxon flowers, so not in the season


def test_functional_category_breaks_ties_in_insertion_order(dataset) -> None:
    import random as _random

    from src.greedy import insertion_order
    from src.plant_data import load_report_functional_types

    types = load_report_functional_types(ROOT / "data/raw/optimization_report_C.txt")
    # Same spacing (20 cm) and same sociability level (II): only the
    # functional category can order them. H. umbellatum is structural.
    names = ["Hieracium umbellatum", "Hieracium pilosella"]
    counts = {n: 2 for n in names}
    spacing = {n: 0.2 for n in names}
    context = RuleContext.build(build_geometry("rectangle"), dataset.taxa, counts, spacing,
                                {"Hieracium umbellatum"}, functional_types=types)
    for seed in range(5):
        order = insertion_order(context, dataset.taxa, counts, _random.Random(seed), "constrained")
        assert order[:2] == ["Hieracium umbellatum"] * 2


def test_effect_size_and_area_comparison() -> None:
    import pandas as pd

    from src.analysis import area_comparison, rank_biserial

    assert rank_biserial(np.array([2.0, 3, 4]), np.array([1.0, 1, 1])) == 1.0
    assert rank_biserial(np.array([1.0, 1]), np.array([1.0, 1])) == 0.0
    rows = [dict(experiment="capacity_N", geometry=g, method="greedy_sa", improvement=v)
            for g, base in (("rectangle", 0.02), ("path", 0.08), ("hole", 0.07)) for v in base + np.arange(10) * 0.001]
    table = area_comparison(pd.DataFrame(rows))
    assert set(table.comparison) == {"path > rectangle", "hole > rectangle"}
    assert table.supported.all()
