from pathlib import Path

import numpy as np
import pytest

from src.annealing import simulated_annealing
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.plant_data import load_dataset
from src.rules import RuleContext, energy, hard_constraint_violations

ROOT = Path(__file__).parents[1]


@pytest.fixture
def context():
    dataset = load_dataset(
        ROOT / "data/raw/Plant_traits_list_C.csv",
        ROOT / "data/raw/optimization_report_C.txt",
    )
    geometry = build_geometry("rectangle")
    counts = {"Cardamine trifolia": 6, "Lathyrus pratensis": 3, "Centaurea jacea": 4}
    spacing = {"Cardamine trifolia": 0.2, "Lathyrus pratensis": 0.8, "Centaurea jacea": 0.3}
    rules = RuleContext.build(geometry, dataset.taxa, counts, spacing, {"Centaurea jacea"})
    greedy = greedy_insert(
        geometry, dataset.taxa, counts, spacing, {"Centaurea jacea"}, seed=2, context=rules
    )
    return dataset, geometry, spacing, rules, greedy.layout


@pytest.mark.parametrize("temperature", [10.0, "auto"])
def test_annealing_retains_feasible_best_layout(context, temperature) -> None:
    dataset, geometry, spacing, rules, layout = context
    result = simulated_annealing(
        layout, geometry, dataset.taxa, spacing, {"Centaurea jacea"},
        seed=4, iterations=500, context=rules,
        initial_temperature=temperature, cooling_rate="auto",
    )
    assert result.best_energy <= result.initial_energy
    assert hard_constraint_violations(result.layout, geometry, spacing) == 0
    assert result.best_energy == pytest.approx(
        energy(result.layout, rules).weighted(rules.weights), abs=1e-9
    )
    assert sorted(result.layout.taxa) == sorted(layout.taxa)
    assert sum(result.proposed.values()) > 0


def test_annealing_is_reproducible_per_seed(context) -> None:
    dataset, geometry, spacing, rules, layout = context
    runs = [
        simulated_annealing(
            layout, geometry, dataset.taxa, spacing, {"Centaurea jacea"},
            seed=7, iterations=300, context=rules,
        )
        for _ in range(2)
    ]
    assert runs[0].best_energy == runs[1].best_energy
    assert np.array_equal(runs[0].layout.positions_m, runs[1].layout.positions_m)
