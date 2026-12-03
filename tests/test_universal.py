"""The method must work for any plant list and any bed, not only list C.

The data here is made up and deliberately different from list C:
- other taxa, a simple counts CSV instead of the optimizer report;
- English functional types;
- gaps: one taxon without height, one without bloom months, one without
  sociability, one without planting distance (needs a fallback);
- beds from mask files: an L-shape, a round bed with a pond, and a narrow strip.
"""

import csv
from pathlib import Path

import numpy as np
import pytest

from src.annealing import simulated_annealing
from src.capacity import counts_for_total, spacing_map
from src.experiments import capacity_for_geometry
from src.geometry import read_mask_csv, resolve_geometry, write_mask_csv
from src.greedy import greedy_insert
from src.lns import LNSSettings, large_neighbourhood_search
from src.plant_data import load_plant_list
from src.rules import RuleContext, energy, hard_constraint_violations

# taxon: (spacing cm, height lower/upper cm, bloom from/to, sociability, type, count)
TEST_PLANTS = {
    "Testia magna": (70, (90, 140), ("Juni", "September"), "Stufe I (1-3(5) einzeln)", "structural", 6),
    "Testia media": (40, (40, 60), ("Mai", "Juli"), "Stufe II (3-5 (10) Trupps)", "companion", 14),
    "Testia parva": (25, (10, 20), ("März", "Mai"), "Stufe III (10-20 Gruppen)", "ground cover", 30),
    "Testia sine altitudine": (30, None, ("Juli", "Oktober"), "Stufe II (3-5 (10) Trupps)", "companion", 8),
    "Testia sine flore": (35, (30, 50), None, "Stufe II (3-5 (10) Trupps)", "ground cover", 10),
    "Testia solitaria": (50, (60, 80), ("August", "Oktober"), None, "structural", 4),
    "Testia sine spatio": (None, (20, 30), ("April", "Juni"), "Stufe III (10-20 Gruppen)", "ground cover", 12),
}
FALLBACK = {"Testia sine spatio": 25}


def write_test_list(folder: Path) -> dict:
    rows = [("id", "scientific_name", "name", "allowed_type", "value_str", "description")]
    for i, (name, (spacing, height, bloom, social, _type, _count)) in enumerate(TEST_PLANTS.items()):
        add = lambda trait, kind, value: rows.append((str(i), name, trait, kind, str(value), "NULL"))
        add("Deutscher Name", "str", name.split()[-1])
        if spacing is not None:
            add("Pflanzabstand von", "size cm", spacing)
            add("Pflanzabstand bis", "size cm", spacing + 10)
        if height is not None:
            add("Blüten-Hoehe_v", "size mm", height[0])
            add("Blüten_Hoehe_b", "size mm", height[1])
        if bloom is not None:
            add("Blütezeit von", "enum", bloom[0])
            add("Blütezeit bis", "enum", bloom[1])
        if social is not None:
            add("Geselligkeitsstufe", "enum", social)
    with (folder / "traits.csv").open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle).writerows(rows)
    with (folder / "counts.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("taxon", "count", "functional_type"))
        for name, values in TEST_PLANTS.items():
            writer.writerow((name, values[5], values[4]))
    return {"traits_csv": "traits.csv", "counts_csv": "counts.csv"}


def write_test_beds(folder: Path) -> dict:
    beds = {}
    l_shape = np.zeros((30, 30), dtype=bool)  # 6 m x 6 m, L-shaped
    l_shape[:, :12] = True
    l_shape[:12, :] = True
    yy, xx = np.mgrid[0:30, 0:30]
    round_bed = (yy - 14.5) ** 2 + (xx - 14.5) ** 2 <= 14.5 ** 2  # round bed with a pond
    round_bed &= (yy - 14.5) ** 2 + (xx - 14.5) ** 2 > 4 ** 2
    strip = np.ones((4, 60), dtype=bool)  # 0.8 m x 12 m strip
    for name, mask in (("l_shape", l_shape), ("round_pond", round_bed), ("strip", strip)):
        write_mask_csv(mask, folder / f"{name}.csv")
        beds[name] = {"mask_csv": f"{name}.csv"}
    return beds


@pytest.fixture(scope="module")
def universe(tmp_path_factory):
    folder = tmp_path_factory.mktemp("other_data")
    inputs = write_test_list(folder)
    areas = write_test_beds(folder)
    plants = load_plant_list(inputs, folder)
    spacing = spacing_map(plants.taxa, fallbacks_cm=FALLBACK)
    return folder, plants, spacing, areas


def test_counts_csv_and_english_types_load(universe):
    _, plants, spacing, _ = universe
    assert sum(plants.quantities.values()) == 84
    assert plants.structural == {"Testia magna", "Testia solitaria"}
    assert spacing["Testia sine spatio"] == 0.25  # the fallback


def test_missing_spacing_without_fallback_is_refused_clearly(universe):
    _, plants, _, _ = universe
    with pytest.raises(ValueError, match="Testia sine spatio"):
        spacing_map(plants.taxa)


def test_mask_file_orientation_first_line_is_top(tmp_path):
    (tmp_path / "m.csv").write_text("# test\n1,1,1\n0,0,1\n", encoding="utf-8")
    mask = read_mask_csv(tmp_path / "m.csv")
    assert mask.shape == (2, 3)
    assert mask[1].tolist() == [True, True, True]   # top line -> highest row (far edge)
    assert mask[0].tolist() == [False, False, True]
    (tmp_path / "n.csv").write_text("0110\n1111\n", encoding="utf-8")
    assert read_mask_csv(tmp_path / "n.csv").sum() == 6
    (tmp_path / "bad.csv").write_text("1,2\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_mask_csv(tmp_path / "bad.csv")


def test_coarse_mask_is_refined_for_a_finer_grid(universe):
    folder, _, _, areas = universe
    coarse = resolve_geometry("l_shape", 0.2, areas, folder)
    fine = resolve_geometry("l_shape", 0.1, {"l_shape": {**areas["l_shape"], "cell_size_m": 0.2}}, folder)
    assert fine.mask.shape == (60, 60)
    assert fine.plantable_cells == 4 * coarse.plantable_cells


@pytest.mark.parametrize("bed", ["l_shape", "round_pond", "strip"])
def test_full_method_on_other_list_and_bed(universe, bed):
    folder, plants, spacing, areas = universe
    geometry = resolve_geometry(bed, 0.2, areas, folder)
    capacity = capacity_for_geometry(geometry, plants.taxa, plants.quantities, spacing, plants.structural,
                                     seeds=[0, 1], target=500, functional_types=plants.functional_types)
    assert capacity.capacity > 0
    counts = counts_for_total(plants.quantities, capacity.capacity)
    context = RuleContext.build(geometry, plants.taxa, counts, spacing, plants.structural,
                                functional_types=plants.functional_types)
    assert context.season == frozenset(range(3, 11))  # March-October from the test list
    greedy = greedy_insert(geometry, plants.taxa, counts, spacing, plants.structural, seed=0, context=context)
    assert greedy.feasible
    sa = simulated_annealing(greedy.layout, geometry, plants.taxa, spacing, plants.structural, seed=0,
                             context=context, iterations=1500, initial_temperature="auto", cooling_rate="auto",
                             initial_acceptance=0.05)
    lns = large_neighbourhood_search(greedy.layout, geometry, plants.taxa, spacing, plants.structural, seed=0,
                                     context=context, supplied_counts=plants.quantities,
                                     settings=LNSSettings(iterations=30, growth=True, growth_every=3))
    for layout, value in ((greedy.layout, greedy.energy), (sa.layout, sa.best_energy), (lns.layout, lns.best_energy)):
        assert hard_constraint_violations(layout, geometry, spacing) == 0
        assert value == pytest.approx(energy(layout, context).weighted(context.weights), abs=1e-9)
    assert sa.best_energy <= greedy.energy + 1e-12
    assert lns.n_final >= capacity.capacity


def test_too_narrow_bed_names_the_plant(universe):
    from src.geometry import taxa_that_cannot_fit

    folder, plants, spacing, areas = universe
    strip = resolve_geometry("strip", 0.2, areas, folder)
    assert taxa_that_cannot_fit(strip, spacing) == ["Testia magna"]
    assert taxa_that_cannot_fit(resolve_geometry("l_shape", 0.2, areas, folder), spacing) == []


def test_bootstrap_ci_contains_median_and_is_reproducible():
    from src.analysis import bootstrap_median_ci

    x = np.random.default_rng(0).normal(0.05, 0.02, 20)
    low, high = bootstrap_median_ci(x)
    assert low <= np.median(x) <= high
    assert (low, high) == bootstrap_median_ci(x)
    assert bootstrap_median_ci([0.1]) == (0.1, 0.1)


def test_spread_rule_is_exact_incremental_and_bounded(universe):
    """The spread rule: full formula == incremental state == candidate scores."""
    import dataclasses

    from src.rules import RuleWeights, spread_penalty
    from src.state import LayoutState

    folder, plants, spacing, areas = universe
    geometry = resolve_geometry("l_shape", 0.2, areas, folder)
    weights = RuleWeights(spread=2.0)
    context = RuleContext.build(geometry, plants.taxa, plants.quantities, spacing, plants.structural,
                                functional_types=plants.functional_types, weights=weights)
    greedy = greedy_insert(geometry, plants.taxa, plants.quantities, spacing, plants.structural, seed=1,
                           context=context)
    value = spread_penalty(greedy.layout, context)
    assert 0.0 <= value <= 1.0
    state = LayoutState.from_layout(context, greedy.layout)
    assert state.breakdown().spread == pytest.approx(value, abs=1e-12)
    # candidate scores for one more plant == full recomputation
    taxon = state.index["Testia parva"]
    cand = state.feasible_candidates(taxon)[:25]
    fast = state.candidate_energies(cand, taxon)
    for k in (0, 7, 24):
        trial = LayoutState.from_layout(context, greedy.layout)
        trial.add(cand[k], taxon)
        assert fast[k] == pytest.approx(trial.energy(), abs=1e-9)
    # all plants in one corner block -> large penalty
    corner = dataclasses.replace(greedy.layout, positions_m=np.full_like(greedy.layout.positions_m, 0.1))
    assert spread_penalty(corner, context) > 0.8
    # SA with the spread rule keeps the score exact
    sa = simulated_annealing(greedy.layout, geometry, plants.taxa, spacing, plants.structural, seed=0,
                             context=context, iterations=800, initial_temperature="auto", cooling_rate="auto",
                             initial_acceptance=0.05)
    assert sa.best_energy == pytest.approx(energy(sa.layout, context).weighted(weights), abs=1e-9)
