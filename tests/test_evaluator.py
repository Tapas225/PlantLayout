from pathlib import Path

import numpy as np
import pytest

from src.evaluator import EnergyEvaluator
from src.geometry import build_geometry
from src.greedy import greedy_insert
from src.plant_data import load_dataset
from src.rules import Layout, RuleContext
from src.state import LayoutState

ROOT = Path(__file__).parents[1]


def test_reference_evaluator_agrees_with_incremental_state() -> None:
    dataset = load_dataset(
        ROOT / "data/raw/Plant_traits_list_C.csv",
        ROOT / "data/raw/optimization_report_C.txt",
    )
    geometry = build_geometry("rectangle")
    counts = {"Cardamine trifolia": 4, "Lathyrus pratensis": 2}
    spacing = {"Cardamine trifolia": 0.2, "Lathyrus pratensis": 0.8}
    context = RuleContext.build(geometry, dataset.taxa, counts, spacing, set())
    start = greedy_insert(
        geometry, dataset.taxa, counts, spacing, set(), seed=1, context=context
    ).layout
    after = Layout(start.positions_m.copy(), start.taxa)
    after.positions_m[0] += np.array([0.2, 0.0])
    evaluator = EnergyEvaluator(context)
    state = LayoutState.from_layout(context, after)
    assert evaluator.score(after) == pytest.approx(state.energy(), abs=1e-12)
    assert evaluator.delta(start, after) == pytest.approx(
        evaluator.score(after) - evaluator.score(start)
    )
