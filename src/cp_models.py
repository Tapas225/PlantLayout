"""Constraint programming models of the hard planting rules (E6).

Following the crop-layout study of Adamo et al. (2024), the placement is
written as a constraint programming (CP) problem in two ways and solved
with Google OR-Tools CP-SAT. Only the HARD rules are modelled (allowed
cell, edge clearance, pair spacing, exact species counts): CP answers
"does a plan with N plants exist?" (RQ2), not "which plan is best".

Model A, grid (Boolean/integer variables)
    x[c, t] = 1 if a plant of taxon t stands in cell c (only cells where t
    keeps its edge clearance get a variable).
    sum_c x[c, t] = n_t                         exact counts
    x[c, t] -> not x[c', t'] if |c - c'| < r_t + r_t'   pair spacing (exact,
                                                Euclidean, same as the code)
    (two plants in one cell are covered by the spacing rule)

Model B, interval variables
    one plant = one square box of side d_t (its planting distance) around
    its cell centre; the cell is restricted to the cells where t keeps its
    edge clearance; NoOverlap2D over all boxes. Two squares that do not
    overlap have centres at least (d_i + d_j)/2 apart in the max-norm,
    which is never more than the true distance: Model B is STRICTER than
    the real rule (squares stand in for circles). Plants of one taxon are
    ordered by cell index to remove symmetric copies.

``ortools`` is an optional dependency: pip install ortools
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Mapping

import numpy as np

from .geometry import GridGeometry
from .rules import EPS, Layout, cells_to_positions

STATUS = {0: "UNKNOWN", 1: "MODEL_INVALID", 2: "FEASIBLE", 3: "INFEASIBLE", 4: "OPTIMAL"}


@dataclass(frozen=True)
class CPResult:
    model: str
    n_plants: int
    status: str  # FEASIBLE / OPTIMAL (= a plan exists), INFEASIBLE (proven: none exists), UNKNOWN (time out)
    seconds: float
    build_seconds: float
    variables: int
    constraints: int
    layout: Layout | None

    @property
    def found(self) -> bool:
        return self.status in ("FEASIBLE", "OPTIMAL")


def _solver(time_limit: float, workers: int, seed: int):
    from ortools.sat.python import cp_model

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = int(workers)
    solver.parameters.random_seed = int(seed)
    return solver


def _radii_cells(spacing_m: Mapping[str, float], cell_size_m: float) -> dict[str, float]:
    return {t: d / 2 / cell_size_m for t, d in spacing_m.items()}


def solve_grid(geometry: GridGeometry, counts: Mapping[str, int], spacing_m: Mapping[str, float], *,
               time_limit: float = 30.0, workers: int = 2, seed: int = 0) -> CPResult:
    """Model A: Boolean variable per (cell, taxon)."""
    from ortools.sat.python import cp_model

    t0 = time.perf_counter()
    taxa = [t for t, n in counts.items() if n > 0]
    radius = _radii_cells(spacing_m, geometry.cell_size_m)
    model = cp_model.CpModel()
    cells = {t: [tuple(c) for c in np.argwhere(geometry.admissible_cells(spacing_m[t] / 2 - EPS))] for t in taxa}
    x = {t: {c: model.NewBoolVar(f"x_{k}_{c[0]}_{c[1]}") for c in cells[t]} for k, t in enumerate(taxa)}
    constraints = 0
    for t in taxa:
        model.Add(sum(x[t].values()) == counts[t])
        constraints += 1
    # conflict offsets for every taxon pair: cells closer than r_t + r_t'
    offsets = {}
    for t in taxa:
        for u in taxa:
            need = radius[t] + radius[u]
            reach = int(np.ceil(need))
            dr, dc = np.mgrid[-reach:reach + 1, -reach:reach + 1]
            close = dr ** 2 + dc ** 2 < need ** 2 - EPS
            offsets[t, u] = list(zip(dr[close].tolist(), dc[close].tolist()))
    order = {t: k for k, t in enumerate(taxa)}
    for t in taxa:
        for c, var in x[t].items():
            others = []
            for u in taxa:
                for dr, dc in offsets[t, u]:
                    q = (c[0] + dr, c[1] + dc)
                    # each conflicting pair once: only partners "after" (t, c)
                    if (order[u], q) <= (order[t], c):
                        continue
                    other = x[u].get(q)
                    if other is not None:
                        others.append(other.Not())
            if others:
                model.AddBoolAnd(others).OnlyEnforceIf(var)
                constraints += 1
    variables = sum(len(v) for v in x.values())
    build = time.perf_counter() - t0
    solver = _solver(time_limit, workers, seed)
    t1 = time.perf_counter()
    status = STATUS[solver.Solve(model)]
    seconds = time.perf_counter() - t1
    layout = None
    if status in ("FEASIBLE", "OPTIMAL"):
        chosen = [(c, t) for t in taxa for c, var in x[t].items() if solver.Value(var)]
        arr = np.array([c for c, _ in chosen], dtype=int)
        layout = Layout(cells_to_positions(arr, geometry.cell_size_m), tuple(t for _, t in chosen))
    return CPResult("A: grid", sum(counts.values()), status, seconds, build, variables, constraints, layout)


def solve_interval(geometry: GridGeometry, counts: Mapping[str, int], spacing_m: Mapping[str, float], *,
                   time_limit: float = 30.0, workers: int = 2, seed: int = 0) -> CPResult:
    """Model B: one square interval box per plant, NoOverlap2D (stricter than the real rule)."""
    from ortools.sat.python import cp_model

    t0 = time.perf_counter()
    mm = lambda v: int(round(v * 1000))
    cell = mm(geometry.cell_size_m)
    rows, columns = geometry.shape
    model = cp_model.CpModel()
    xs, ys, plants = [], [], []
    for t, n in counts.items():
        if n <= 0:
            continue
        side = mm(spacing_m[t])
        allowed = [tuple(int(v) for v in c) for c in np.argwhere(geometry.admissible_cells(spacing_m[t] / 2 - EPS))]
        previous = None
        for j in range(n):
            r = model.NewIntVar(0, rows - 1, f"r_{len(plants)}")
            c = model.NewIntVar(0, columns - 1, f"c_{len(plants)}")
            model.AddAllowedAssignments([r, c], allowed)
            # box of side d around the cell centre, in millimetres (half sizes stay whole: d/2 in mm)
            x0 = model.NewIntVar(-side, columns * cell + side, f"x0_{len(plants)}")
            y0 = model.NewIntVar(-side, rows * cell + side, f"y0_{len(plants)}")
            model.Add(2 * x0 == 2 * cell * c + cell - side)
            model.Add(2 * y0 == 2 * cell * r + cell - side)
            xs.append(model.NewFixedSizeIntervalVar(x0, side, f"ix_{len(plants)}"))
            ys.append(model.NewFixedSizeIntervalVar(y0, side, f"iy_{len(plants)}"))
            index = model.NewIntVar(0, rows * columns, f"k_{len(plants)}")
            model.Add(index == r * columns + c)
            if previous is not None:  # symmetry: same-taxon plants in cell order
                model.Add(index > previous)
            previous = index
            plants.append((t, r, c))
    model.AddNoOverlap2D(xs, ys)
    build = time.perf_counter() - t0
    solver = _solver(time_limit, workers, seed)
    t1 = time.perf_counter()
    status = STATUS[solver.Solve(model)]
    seconds = time.perf_counter() - t1
    layout = None
    if status in ("FEASIBLE", "OPTIMAL"):
        arr = np.array([[solver.Value(r), solver.Value(c)] for _, r, c in plants], dtype=int)
        layout = Layout(cells_to_positions(arr, geometry.cell_size_m), tuple(t for t, _, _ in plants))
    stats = model.Proto()
    return CPResult("B: interval", sum(counts.values()), status, seconds, build, len(stats.variables),
                    len(stats.constraints), layout)
