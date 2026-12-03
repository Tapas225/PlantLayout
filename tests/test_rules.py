from pathlib import Path

import numpy as np
import pytest

from src.geometry import build_geometry
from src.plant_data import load_dataset, structural_taxa
from src.rules import (
    Layout,
    RuleContext,
    grouping_penalty,
    hard_constraint_violations,
    local_flowering_penalty,
    sociability_intervals,
    structural_plants_penalty,
)

ROOT = Path(__file__).parents[1]


@pytest.fixture
def dataset():
    return load_dataset(
        ROOT / "data/raw/Plant_traits_list_C.csv",
        ROOT / "data/raw/optimization_report_C.txt",
    )


def _context(dataset, counts, spacing, structural=frozenset(), **kwargs):
    return RuleContext.build(
        build_geometry("rectangle"), dataset.taxa, counts, spacing, structural, **kwargs
    )


def test_hard_constraints_reject_offgrid_and_too_close_positions(dataset) -> None:
    geometry = build_geometry("rectangle")
    spacing = {"Cardamine trifolia": 0.2, "Lathyrus pratensis": 0.8}
    off_grid = Layout(np.array([[0.2, 0.2], [2.0, 2.1]]), ("Cardamine trifolia",) * 2)
    assert hard_constraint_violations(off_grid, geometry, spacing) == 1
    too_close = Layout(
        np.array([[2.0, 2.0], [2.4, 2.0]]), ("Lathyrus pratensis", "Cardamine trifolia")
    )
    assert hard_constraint_violations(too_close, geometry, spacing) == 1
    at_edge = Layout(np.array([[0.0, 2.0]]), ("Lathyrus pratensis",))
    assert hard_constraint_violations(at_edge, geometry, spacing) == 1


def test_sociability_levels_are_parsed_from_roman_numerals(dataset) -> None:
    assert sociability_intervals(dataset.taxa["Lathyrus pratensis"]) == ((1, 5),)
    assert sociability_intervals(dataset.taxa["Cardamine trifolia"]) == ((3, 10),)
    assert set(sociability_intervals(dataset.taxa["Ajuga reptans 'Stölzle'"])) == {
        (10, 20), (3, 10)
    }


def test_grouping_preserves_multiple_sociability_intervals(dataset) -> None:
    name = "Ajuga reptans 'Stölzle'"
    context = _context(dataset, {name: 3}, {name: 0.25})
    group = Layout(np.array([[1.0, 1.0], [1.2, 1.0], [1.4, 1.0]]), (name,) * 3)
    assert grouping_penalty(group, context) == pytest.approx(0.0)
    scattered = Layout(np.array([[1.0, 1.0], [3.0, 1.0], [1.0, 5.0]]), (name,) * 3)
    # three single plants: distance 2 to the interval (3, 10), scale 20
    assert grouping_penalty(scattered, context) == pytest.approx(0.1)


def test_local_flowering_uses_season_months_of_the_list(dataset) -> None:
    taxa = ("Cardamine trifolia", "Veronica chamaedrys", "Centaurea jacea")
    counts = dict.fromkeys(taxa, 1) | {"Hieracium umbellatum": 1}
    spacing = dict.fromkeys(counts, 0.2)
    context = _context(dataset, counts, spacing, plants_per_block=1000)
    assert context.season == frozenset(range(4, 11))  # April - October
    layout = Layout(np.array([[1.0, 1.0], [1.2, 1.0], [1.4, 1.0]]), taxa)
    # April - September covered, October missing: 1 of 7 season months
    assert local_flowering_penalty(layout, context) == pytest.approx(1 / 7)


def test_flowering_blocks_are_fixed_to_the_area(dataset) -> None:
    name = "Cardamine trifolia"
    context = _context(dataset, {name: 2, "Centaurea jacea": 1}, {name: 0.2, "Centaurea jacea": 0.3})
    a = Layout(np.array([[0.4, 0.4], [0.6, 0.4]]), (name, name))
    b = Layout(np.array([[0.4, 0.4], [4.0, 9.0]]), (name, name))
    # same plants: one shared block vs. two separate blocks give the same
    # mean penalty, but the blocks do not depend on the layout extent
    assert local_flowering_penalty(a, context) == pytest.approx(local_flowering_penalty(b, context))
    assert context.block_cells >= 1


def test_structural_taxa_are_read_from_report(dataset) -> None:
    structural = structural_taxa(ROOT / "data/raw/optimization_report_C.txt")
    assert structural == {
        "Centaurea jacea",
        "Centaurea jacea 'Caramia' - R -",
        "Cichorium intybus var. intybus",
        "Hieracium umbellatum",
    }
    name = "Centaurea jacea"
    context = _context(dataset, {name: 4}, {name: 0.3}, frozenset({name}))
    clumped = Layout(np.array([[1.0, 1.0], [1.4, 1.0], [1.0, 1.4], [1.4, 1.4]]), (name,) * 4)
    spread = Layout(np.array([[1.0, 1.0], [4.0, 1.0], [1.0, 9.0], [4.0, 9.0]]), (name,) * 4)
    assert structural_plants_penalty(clumped, context) > 0.5
    assert structural_plants_penalty(spread, context) == pytest.approx(0.0)
