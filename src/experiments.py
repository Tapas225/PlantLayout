"""Reproducible experiment runners and metrics (RQ2, RQ3, E1, E2)."""

from __future__ import annotations

import math
import time
from dataclasses import asdict, dataclass, field, replace
from typing import Mapping, Sequence

import numpy as np

from .annealing import AnnealingResult, simulated_annealing
from .capacity import CapacitySearchResult, counts_for_total, search_capacity
from .geometry import GeometryName, GridGeometry, build_geometry
from .greedy import GreedyResult, greedy_insert
from .lns import LNSResult, LNSSettings, large_neighbourhood_search
from .plant_data import PlantTaxon
from .rules import EnergyBreakdown, Layout, RuleContext, RuleWeights, hard_constraint_violations


@dataclass(frozen=True)
class AnnealingSettings:
    iterations: int = 20_000
    initial_temperature: float | str = "auto"
    cooling_rate: float | str = "auto"
    initial_acceptance: float = 0.05
    final_temperature_ratio: float = 1e-3
    shift_radius_cells: int = 5
    group_shift_cells: int = 2


@dataclass(frozen=True)
class ExperimentRecord:
    """One geometry/seed/method result in serializable form."""

    geometry: str
    seed: int
    method: str
    feasible: bool
    plants_target: int
    plants_placed: int
    failed_placements: int
    start_energy: float
    energy: float
    improvement: float
    grouping: float
    height_structure: float
    local_flowering: float
    structural_plants: float
    spacing_term: float
    proportion_deviation: float
    max_share_deviation: float
    runtime_s: float
    evaluations: int
    initial_temperature: float = float("nan")
    acceptance_rate: float = float("nan")
    hard_violations: int = 0
    experiment: str = "E2"
    plant_list: str = ""
    monthly_coverage: str = ""  # "month:share of occupied blocks with flowers;..."
    spread_term: float = float("nan")  # plants spread over the bed (0 = even)

    def as_dict(self) -> dict[str, object]:
        return asdict(self)


@dataclass
class RunOutput:
    records: list[ExperimentRecord] = field(default_factory=list)
    layouts: dict[tuple[str, int, str], Layout] = field(default_factory=dict)
    traces: dict[tuple[str, int], tuple] = field(default_factory=dict)


def capacity_for_geometry(
    geometry: GridGeometry,
    taxa_data: Mapping[str, PlantTaxon],
    supplied_counts: Mapping[str, int],
    spacing_m: Mapping[str, float],
    structural_taxa: set[str],
    *,
    seeds: Sequence[int],
    target: int = 500,
    weights: RuleWeights = RuleWeights(),
    pair_rule: str = "mean",
    hard_spacing_factor: float = 1.0,
    functional_types: Mapping[str, str] | None = None,
) -> CapacitySearchResult:
    """Largest N <= target that constrained greedy places in all seeds.

    The disc-area screen gives an upper bound first, because N plants can
    never fit when their discs need more than the plantable area.
    """
    area = geometry.plantable_cells * geometry.cell_size_m**2
    upper = 0
    for total in range(1, target + 1):
        counts = counts_for_total(supplied_counts, total)
        need = sum(
            c * math.pi * (hard_spacing_factor * spacing_m[n] / 2) ** 2 for n, c in counts.items()
        )
        if need > area:
            break
        upper = total

    def feasible(total: int) -> bool:
        if total == 0:
            return True
        counts = counts_for_total(supplied_counts, total)
        context = RuleContext.build(
            geometry, taxa_data, counts, spacing_m, structural_taxa, weights=weights,
            pair_rule=pair_rule, hard_spacing_factor=hard_spacing_factor,
            functional_types=functional_types,
        )
        return all(
            greedy_insert(
                geometry, taxa_data, counts, spacing_m, structural_taxa,
                seed=seed, context=context,
            ).feasible
            for seed in seeds
        )

    return search_capacity(maximum=upper, feasible=feasible)


def run_experiments(
    geometries: Mapping[str, GridGeometry],
    taxa_data: Mapping[str, PlantTaxon],
    counts: Mapping[str, int] | Mapping[str, Mapping[str, int]],
    spacing_m: Mapping[str, float],
    structural_taxa: set[str],
    *,
    seeds: Sequence[int],
    weights: RuleWeights = RuleWeights(),
    annealing_iterations: int | None = None,
    annealing: AnnealingSettings = AnnealingSettings(),
    output: RunOutput | None = None,
    progress=None,
    pair_rule: str = "mean",
    restarts: int = 0,
    methods: tuple[str, ...] = ("constrained", "random", "sa"),
    experiment: str = "E2",
    hard_spacing_factor: float = 1.0,
    plant_list: str = "",
    functional_types: Mapping[str, str] | None = None,
    lns: LNSSettings | None = None,
    supplied_counts: Mapping[str, int] | None = None,
) -> list[ExperimentRecord]:
    """Run matched E1 (insertion order) and E2 (greedy vs. greedy + SA).

    ``counts`` is either one plant list for all geometries or a mapping
    geometry name -> plant list (the capacity N differs per geometry).
    ``restarts > 0`` adds the random-restart baseline: the best of that many
    constrained greedy runs with further seeds (budget check vs. SA).
    """
    if annealing_iterations is not None:
        annealing = AnnealingSettings(**{**asdict(annealing), "iterations": annealing_iterations})
    output = output if output is not None else RunOutput()
    for geometry_name, geometry in geometries.items():
        plant_counts = counts.get(geometry_name, counts) if _is_nested(counts) else counts
        target = dict(plant_counts)
        context = RuleContext.build(
            geometry, taxa_data, target, spacing_m, structural_taxa, weights=weights,
            pair_rule=pair_rule, hard_spacing_factor=hard_spacing_factor,
            functional_types=functional_types,
        )
        check = lambda layout: hard_constraint_violations(
            layout, geometry, spacing_m, pair_rule, hard_spacing_factor
        )
        tag = lambda record, layout: ExperimentRecord(**{
            **record.as_dict(), "plant_list": plant_list,
            "monthly_coverage": _coverage_text(monthly_coverage(layout, context)) if layout.taxa else "",
        })
        constrained = None
        for seed in seeds:
            for order in ("constrained", "random"):
                if order not in methods:
                    continue
                started = time.perf_counter()
                result = greedy_insert(
                    geometry, taxa_data, target, spacing_m, structural_taxa,
                    seed=seed, order=order, context=context, stop_on_failure=False,
                )
                runtime = time.perf_counter() - started
                method = f"greedy_{order}"
                output.records.append(tag(_greedy_record(
                    geometry_name, seed, method, result, target, runtime, check(result.layout), experiment
                ), result.layout))
                output.layouts[(geometry_name, seed, method)] = result.layout
                if order == "constrained":
                    constrained, constrained_time = result, runtime
            if "sa" in methods and constrained is not None and constrained.feasible:
                started = time.perf_counter()
                annealed = simulated_annealing(
                    constrained.layout, geometry, taxa_data, spacing_m, structural_taxa,
                    seed=seed, context=context,
                    iterations=annealing.iterations,
                    initial_temperature=annealing.initial_temperature,
                    cooling_rate=annealing.cooling_rate,
                    initial_acceptance=annealing.initial_acceptance,
                    final_temperature_ratio=annealing.final_temperature_ratio,
                    shift_radius_cells=annealing.shift_radius_cells,
                    group_shift_cells=annealing.group_shift_cells,
                )
                runtime = time.perf_counter() - started + constrained_time
                output.records.append(tag(_annealing_record(
                    geometry_name, seed, annealed, target, runtime,
                    constrained.evaluations, check(annealed.layout), experiment,
                ), annealed.layout))
                output.layouts[(geometry_name, seed, "greedy_sa")] = annealed.layout
                output.traces[(geometry_name, seed)] = annealed.trace
            if lns is not None and constrained is not None and constrained.feasible:
                # Optional third method (config [lns] enabled = true):
                # LNS from the same greedy start; with growth as a 4th row.
                variants = [("greedy_lns", replace(lns, growth=False))]
                if lns.growth:
                    variants.append(("greedy_lns_growth", lns))
                for method, settings in variants:
                    started = time.perf_counter()
                    searched = large_neighbourhood_search(
                        constrained.layout, geometry, taxa_data, spacing_m, structural_taxa,
                        seed=seed, context=context, supplied_counts=supplied_counts, settings=settings,
                    )
                    runtime = time.perf_counter() - started + constrained_time
                    output.records.append(tag(_lns_record(
                        geometry_name, seed, method, searched, target, runtime,
                        constrained.evaluations, check(searched.layout), experiment,
                    ), searched.layout))
                    output.layouts[(geometry_name, seed, method)] = searched.layout
            if restarts and constrained is not None and constrained.feasible:
                started = time.perf_counter()
                best, evaluations, feasible_runs = constrained, constrained.evaluations, 1
                for k in range(1, restarts):
                    run = greedy_insert(
                        geometry, taxa_data, target, spacing_m, structural_taxa,
                        seed=seed * 1000 + k, context=context,
                    )
                    evaluations += run.evaluations
                    if run.feasible:
                        feasible_runs += 1
                        if run.energy < best.energy:
                            best = run
                runtime = time.perf_counter() - started + constrained_time
                record = _greedy_record(
                    geometry_name, seed, "greedy_restarts", best, target, runtime,
                    check(best.layout), experiment,
                )
                output.records.append(tag(ExperimentRecord(**{
                    **record.as_dict(), "start_energy": constrained.energy,
                    "improvement": _improvement(constrained.energy, best.energy),
                    "evaluations": evaluations,
                }), best.layout))
                output.layouts[(geometry_name, seed, "greedy_restarts")] = best.layout
            if progress:
                progress(geometry_name, seed)
    return output.records


def default_geometries(cell_size_m: float = 0.2) -> dict[str, GridGeometry]:
    """Build the three proposal geometries with the configured cell size."""
    return {
        name.value: build_geometry(name, cell_size_m=cell_size_m)
        for name in GeometryName
    }


def _is_nested(counts) -> bool:
    return bool(counts) and isinstance(next(iter(counts.values())), Mapping)


def _greedy_record(geometry, seed, method, result: GreedyResult, target, runtime, violations=0, experiment="E2"):
    b = result.breakdown or EnergyBreakdown(*(float("nan"),) * 6)
    energy = result.energy if result.feasible else float("nan")
    return ExperimentRecord(
        geometry, seed, method, result.feasible, sum(target.values()),
        len(result.layout.taxa), result.failed_placements, energy, energy, 0.0,
        *_terms(b, result.feasible),
        *_deviations(result.layout, target),
        runtime, result.evaluations,
        hard_violations=violations, experiment=experiment,
        spread_term=b.spread if result.feasible else float("nan"),
    )


def _annealing_record(geometry, seed, result: AnnealingResult, target, runtime, greedy_evals, violations=0, experiment="E2"):
    proposals = sum(result.proposed.values())
    return ExperimentRecord(
        geometry, seed, "greedy_sa", True, sum(target.values()), len(result.layout.taxa), 0,
        result.initial_energy, result.best_energy,
        _improvement(result.initial_energy, result.best_energy),
        *_terms(result.best_breakdown, True),
        *_deviations(result.layout, target),
        runtime, result.evaluations + greedy_evals,
        result.initial_temperature,
        result.accepted_moves / proposals if proposals else float("nan"),
        violations, experiment, spread_term=result.best_breakdown.spread,
    )


def _lns_record(geometry, seed, method, result: LNSResult, target, runtime, greedy_evals, violations, experiment):
    tried = sum(result.operator_tried.values())
    return ExperimentRecord(
        geometry, seed, method, True, sum(target.values()), result.n_final, 0,
        result.initial_energy, result.best_energy,
        _improvement(result.initial_energy, result.best_energy),
        *_terms(result.best_breakdown, True),
        *_deviations(result.layout, target),
        runtime, result.iterations + greedy_evals,
        result.initial_temperature,
        result.accepted / tried if tried else float("nan"),
        violations, experiment, spread_term=result.best_breakdown.spread,
    )


def _terms(b: EnergyBreakdown, feasible: bool) -> tuple[float, ...]:
    if not feasible:
        return (float("nan"),) * 5
    return b.grouping, b.height_structure, b.local_flowering, b.structural_plants, b.spacing


def monthly_coverage(layout: Layout, context: RuleContext) -> dict[int, float]:
    """Share of occupied flowering blocks with at least one plant in bloom,
    for every season month (the proposal's monthly flowering coverage)."""
    from .rules import layout_cells

    cells = layout_cells(layout.positions_m, context.cell_size_m)
    blocks: dict[tuple[int, int], set[int]] = {}
    for (row, column), name in zip(cells, layout.taxa):
        key = (int(row) // context.block_cells, int(column) // context.block_cells)
        blocks.setdefault(key, set()).update(context.traits[name].bloom_months)
    return {
        month: sum(month in months for months in blocks.values()) / len(blocks)
        for month in sorted(context.season)
    }


def _coverage_text(coverage: dict[int, float]) -> str:
    return ";".join(f"{month}:{share:.4f}" for month, share in coverage.items())


def _improvement(initial: float, final: float) -> float:
    return (initial - final) / initial if initial else 0.0


def _deviations(layout: Layout, target_counts: Mapping[str, int]) -> tuple[float, float]:
    """Total-variation distance and maximum share difference to the target."""
    if not layout.taxa:
        return 1.0, 1.0
    total_target = sum(target_counts.values())
    total = len(layout.taxa)
    differences = np.array([
        layout.taxa.count(name) / total - target_counts[name] / total_target
        for name in target_counts
    ])
    return float(np.abs(differences).sum() / 2), float(np.abs(differences).max())


def layout_distance(a: Layout, b: Layout) -> float:
    """Mean distance (m) from each plant to the nearest same-taxon plant of
    the other layout, averaged both ways: 0 = identical plans."""
    def one_way(x: Layout, y: Layout) -> list[float]:
        taxa_y = np.asarray(y.taxa, dtype=object)
        out = []
        for position, name in zip(x.positions_m, x.taxa):
            same = y.positions_m[taxa_y == name]
            if len(same):
                out.append(float(np.min(np.linalg.norm(same - position, axis=1))))
        return out
    values = one_way(a, b) + one_way(b, a)
    return float(np.mean(values)) if values else float("nan")


def layout_stability(output: RunOutput) -> list[dict[str, object]]:
    """Mean pairwise layout distance across seeds per geometry and method."""
    groups: dict[tuple[str, str], list[Layout]] = {}
    for (geometry, _seed, method), layout in output.layouts.items():
        groups.setdefault((geometry, method), []).append(layout)
    rows = []
    for (geometry, method), layouts in groups.items():
        full = [l for l in layouts if len(l.taxa) == max(len(x.taxa) for x in layouts)]
        pairs = [layout_distance(a, b) for i, a in enumerate(full) for b in full[:i]]
        rows.append({
            "geometry": geometry, "method": method, "layouts": len(full),
            "mean_pair_distance_m": float(np.mean(pairs)) if pairs else float("nan"),
        })
    return rows
