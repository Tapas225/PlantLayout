"""Incremental layout state with exact, fast energy updates.

``LayoutState`` keeps per-plant and per-block bookkeeping so that adding,
moving or re-labelling a plant only touches its local neighbourhood. The
values are exact: every aggregate is re-summed from the per-element arrays,
and the tests in ``tests/test_state.py`` compare them with the full reference
in ``rules.py`` after random operation sequences.

``candidate_energies`` scores *all* candidate cells for one new plant at once
with NumPy; this is what makes greedy insertion fast.
"""

from __future__ import annotations

import math

import numpy as np

from .rules import (
    EPS,
    EnergyBreakdown,
    Layout,
    RuleContext,
    cells_to_positions,
    cluster_labels,
    cv_penalty,
    interval_deviation_array,
    layout_cells,
    pair_minimum,
    squared_cell_distances,
)


class LayoutState:
    """Mutable plan on the grid with incremental rule bookkeeping."""

    def __init__(self, context: RuleContext, capacity: int) -> None:
        self.ctx = context
        geometry = context.geometry
        cs = context.cell_size_m
        self.names: list[str] = sorted(context.traits)
        self.index = {name: i for i, name in enumerate(self.names)}
        traits = [context.traits[n] for n in self.names]
        season = np.zeros(12, dtype=bool)
        for month in context.season:
            season[month - 1] = True
        self.season_n = int(season.sum())

        # Per-taxon arrays.
        self.t_radius_m = np.array([t.spacing_m / 2 for t in traits])
        self.t_radius_c = self.t_radius_m / cs
        self.t_height = np.array([t.height_cm for t in traits], dtype=float)
        self.t_finite = np.isfinite(self.t_height)
        self.t_height0 = np.where(self.t_finite, self.t_height, 0.0)
        self.t_bloom = np.zeros((len(traits), 12), dtype=bool)
        for i, t in enumerate(traits):
            for month in t.bloom_months:
                self.t_bloom[i, month - 1] = True
        self.t_bloom &= season
        self.t_struct = np.array([t.structural for t in traits], dtype=bool)
        self.t_intervals = [t.intervals for t in traits]
        self.t_group2 = np.array(
            [(context.group_radius_factor * t.spacing_m / cs) ** 2 for t in traits]
        )
        self.height_r2 = (context.height_radius_m / cs) ** 2
        self.cv_target = context.height_cv_target
        self.area_m2 = context.plantable_area_m2
        self.pair_rule = context.pair_rule
        self.hard_factor = context.hard_spacing_factor
        self.soft_spacing = context.soft_spacing

        # Static admissible cells per taxon (mask + boundary clearance).
        self.admissible = [
            np.argwhere(geometry.admissible_cells(r - EPS)) for r in self.t_radius_m
        ]

        # Plants.
        self.n = 0
        self.cells = np.zeros((capacity, 2), dtype=int)
        self.taxon = np.zeros(capacity, dtype=int)
        self.active = np.zeros(capacity, dtype=bool)

        # Height bookkeeping (sums over finite-height neighbours incl. self).
        self.h_n = np.zeros(capacity)
        self.h_s1 = np.zeros(capacity)
        self.h_s2 = np.zeros(capacity)
        self.h_pen = np.zeros(capacity)
        self.h_valid = np.zeros(capacity, dtype=bool)
        # Soft spacing: per-plant sum of pair shortfalls (E3 variant only).
        self.sp = np.zeros(capacity)

        # Flowering blocks.
        bc = context.block_cells
        rows, columns = geometry.shape
        shape = (math.ceil(rows / bc), math.ceil(columns / bc))
        self.block_cells = bc
        self.blk_months = np.zeros((*shape, 12), dtype=int)
        self.blk_plants = np.zeros(shape, dtype=int)
        self.blk_pen = np.zeros(shape)
        # Spread rule: plantable share of each block.
        from .rules import block_areas

        area = block_areas(context).astype(float)
        self.blk_share = area / area.sum()

        # Grouping per taxon.
        self.g_sum = np.zeros(len(traits))
        self.g_cnt = np.zeros(len(traits), dtype=int)

        # Structural plants.
        self.s_value = 0.0

    # ------------------------------------------------------------ build

    @classmethod
    def from_layout(cls, context: RuleContext, layout: Layout) -> "LayoutState":
        state = cls(context, max(1, len(layout.taxa)))
        for cell, name in zip(layout_cells(layout.positions_m, context.cell_size_m), layout.taxa):
            state.add(cell, state.index[name])
        return state

    def to_layout(self) -> Layout:
        return Layout(
            cells_to_positions(self.cells[: self.n], self.ctx.cell_size_m),
            tuple(self.names[t] for t in self.taxon[: self.n]),
        )

    def snapshot(self) -> tuple[np.ndarray, np.ndarray]:
        return self.cells[: self.n].copy(), self.taxon[: self.n].copy()

    def layout_from_snapshot(self, snapshot: tuple[np.ndarray, np.ndarray]) -> Layout:
        cells, taxa = snapshot
        return Layout(
            cells_to_positions(cells, self.ctx.cell_size_m),
            tuple(self.names[t] for t in taxa),
        )

    # ------------------------------------------------------------ energy

    def breakdown(self) -> EnergyBreakdown:
        g_cnt = int(self.g_cnt.sum())
        grouping = float(self.g_sum.sum() / g_cnt) if g_cnt else 0.0
        valid = self.h_valid[: self.n]
        height = float(self.h_pen[: self.n][valid].mean()) if valid.any() else 0.0
        occupied = self.blk_plants > 0
        flowering = float(self.blk_pen[occupied].mean()) if occupied.any() else 0.0
        spacing = 0.0
        if self.soft_spacing:
            act = self.active[: self.n]
            count = int(act.sum())
            x = self.sp[: self.n][act]
            spacing = float(np.mean(x / (1.0 + x))) if count else 0.0
        n_plants = int(self.blk_plants.sum())
        spread = float(0.5 * np.abs(self.blk_plants / n_plants - self.blk_share).sum()) if n_plants else 0.0
        return EnergyBreakdown(grouping, height, flowering, self.s_value, spacing, spread)

    def energy(self) -> float:
        return self.breakdown().weighted(self.ctx.weights)

    # -------------------------------------------------------- feasibility

    def feasible(self, cell: np.ndarray, taxon: int, exclude: tuple[int, ...] = ()) -> bool:
        """Mask, clearance and spacing check for one plant at ``cell``."""
        geometry = self.ctx.geometry
        row, column = int(cell[0]), int(cell[1])
        if not (0 <= row < geometry.shape[0] and 0 <= column < geometry.shape[1]):
            return False
        if not geometry.mask[row, column]:
            return False
        if geometry.clearance_m[row, column] < self.t_radius_m[taxon] - EPS:
            return False
        others = self.active[: self.n].copy()
        for i in exclude:
            others[i] = False
        if not others.any():
            return True
        diff = self.cells[: self.n][others] - cell
        d2 = np.einsum("ij,ij->i", diff, diff)
        need = (self.hard_factor * pair_minimum(self.t_radius_c[taxon], self.t_radius_c[self.taxon[: self.n][others]], self.pair_rule)) ** 2
        return bool(np.all(d2 >= need - EPS))

    # --------------------------------------------------------- operations

    def add(self, cell, taxon: int) -> int:
        if self.n == len(self.cells):
            self._grow()
        i = self.n
        self.n += 1
        self.cells[i] = cell
        self.taxon[i] = taxon
        self._attach(i)
        self._refresh_taxa({taxon})
        return i

    def move(self, indices, new_cells) -> None:
        indices = list(indices)
        for i in indices:
            self._detach(i)
        for i, cell in zip(indices, new_cells):
            self.cells[i] = cell
        for i in indices:
            self._attach(i)
        self._refresh_taxa({int(self.taxon[i]) for i in indices})

    def relabel(self, indices, new_taxa) -> None:
        indices = list(indices)
        affected = {int(self.taxon[i]) for i in indices} | {int(t) for t in new_taxa}
        for i in indices:
            self._detach(i)
        for i, taxon in zip(indices, new_taxa):
            self.taxon[i] = taxon
        for i in indices:
            self._attach(i)
        self._refresh_taxa(affected)

    def remove(self, i: int) -> None:
        """Remove plant ``i``. The last plant takes over index ``i``."""
        taxon = int(self.taxon[i])
        self._detach(i)
        last = self.n - 1
        if i != last:
            for name in ("cells", "taxon", "active", "h_n", "h_s1", "h_s2", "h_pen", "h_valid", "sp"):
                array = getattr(self, name)
                array[i] = array[last]
        self.active[last] = False
        self.h_valid[last] = False
        self.h_pen[last] = 0.0
        self.sp[last] = 0.0
        self.n -= 1
        self._refresh_taxa({taxon})

    _SAVED = ("cells", "taxon", "active", "h_n", "h_s1", "h_s2", "h_pen", "h_valid", "sp",
              "blk_months", "blk_plants", "blk_pen", "g_sum", "g_cnt")

    def save(self) -> dict:
        """Snapshot of the whole bookkeeping (for exact undo of big moves)."""
        snap = {name: getattr(self, name).copy() for name in self._SAVED}
        snap["n"], snap["s_value"] = self.n, self.s_value
        return snap

    def restore(self, snap: dict) -> None:
        for name in self._SAVED:
            setattr(self, name, snap[name].copy())
        self.n, self.s_value = snap["n"], snap["s_value"]

    def members(self, taxon: int) -> np.ndarray:
        return np.flatnonzero(self.active[: self.n] & (self.taxon[: self.n] == taxon))

    def cluster_of(self, i: int) -> np.ndarray:
        """Indices of the same-taxon cluster that contains plant ``i``."""
        taxon = int(self.taxon[i])
        members = self.members(taxon)
        labels, _ = cluster_labels(self.cells[members], self.t_group2[taxon])
        own = labels[np.flatnonzero(members == i)[0]]
        return members[labels == own]

    # ---------------------------------------------------------- internals

    def _grow(self) -> None:
        extra = max(16, len(self.cells))
        for name in ("cells",):
            setattr(self, name, np.concatenate([getattr(self, name), np.zeros((extra, 2), dtype=int)]))
        for name, dtype in (
            ("taxon", int), ("active", bool), ("h_n", float), ("h_s1", float),
            ("h_s2", float), ("h_pen", float), ("h_valid", bool), ("sp", float),
        ):
            setattr(self, name, np.concatenate([getattr(self, name), np.zeros(extra, dtype=dtype)]))

    def _neighbours(self, i: int) -> np.ndarray:
        """Active finite-height plants within the height radius of ``i``."""
        candidates = self.active[: self.n] & self.t_finite[self.taxon[: self.n]]
        candidates[i] = False
        idx = np.flatnonzero(candidates)
        if not len(idx):
            return idx
        diff = self.cells[idx] - self.cells[i]
        d2 = np.einsum("ij,ij->i", diff, diff)
        return idx[d2 <= self.height_r2 + EPS]

    def _update_height_pen(self, idx: np.ndarray) -> None:
        self.h_pen[idx] = cv_penalty(self.h_n[idx], self.h_s1[idx], self.h_s2[idx], self.cv_target)
        self.h_valid[idx] = self.h_n[idx] >= 2

    def _block(self, i: int) -> tuple[int, int]:
        return int(self.cells[i, 0]) // self.block_cells, int(self.cells[i, 1]) // self.block_cells

    def _update_block(self, block: tuple[int, int]) -> None:
        covered = int(np.count_nonzero(self.blk_months[block] > 0))
        self.blk_pen[block] = (self.season_n - covered) / self.season_n

    def _attach(self, i: int) -> None:
        taxon = int(self.taxon[i])
        if self.t_finite[taxon]:
            h = self.t_height[taxon]
            nb = self._neighbours(i)
            self.h_n[nb] += 1
            self.h_s1[nb] += h
            self.h_s2[nb] += h * h
            self._update_height_pen(nb)
            hn = self.t_height[self.taxon[nb]]
            self.h_n[i] = 1 + len(nb)
            self.h_s1[i] = h + hn.sum()
            self.h_s2[i] = h * h + (hn * hn).sum()
            self._update_height_pen(np.array([i]))
        else:
            self.h_n[i] = self.h_s1[i] = self.h_s2[i] = 0.0
            self.h_pen[i] = 0.0
            self.h_valid[i] = False
        block = self._block(i)
        self.blk_months[block] += self.t_bloom[taxon]
        self.blk_plants[block] += 1
        self._update_block(block)
        if self.soft_spacing:
            idx, shortfall = self._shortfalls(i)
            self.sp[idx] += shortfall
            self.sp[i] = shortfall.sum()
        self.active[i] = True

    def _detach(self, i: int) -> None:
        taxon = int(self.taxon[i])
        self.active[i] = False
        if self.t_finite[taxon]:
            h = self.t_height[taxon]
            nb = self._neighbours(i)
            self.h_n[nb] -= 1
            self.h_s1[nb] -= h
            self.h_s2[nb] -= h * h
            self._update_height_pen(nb)
        self.h_valid[i] = False
        self.h_pen[i] = 0.0
        block = self._block(i)
        self.blk_months[block] -= self.t_bloom[taxon]
        self.blk_plants[block] -= 1
        self._update_block(block)
        if self.soft_spacing:
            idx, shortfall = self._shortfalls(i)
            self.sp[idx] -= shortfall
            self.sp[i] = 0.0

    def _shortfalls(self, i: int) -> tuple[np.ndarray, np.ndarray]:
        """Active plants closer to ``i`` than recommended, and their shortfall."""
        others = self.active[: self.n].copy()
        others[i] = False
        idx = np.flatnonzero(others)
        if not len(idx):
            return idx, np.zeros(0)
        diff = self.cells[idx] - self.cells[i]
        distance = np.sqrt(np.einsum("ij,ij->i", diff, diff).astype(float))
        need = pair_minimum(self.t_radius_c[self.taxon[i]], self.t_radius_c[self.taxon[idx]], self.pair_rule)
        shortfall = np.maximum(0.0, 1.0 - distance / need)
        keep = shortfall > 0
        return idx[keep], shortfall[keep]

    def _refresh_taxa(self, taxa: set[int]) -> None:
        for taxon in taxa:
            if self.t_intervals[taxon]:
                members = self.members(taxon)
                _, sizes = cluster_labels(self.cells[members], self.t_group2[taxon])
                self.g_sum[taxon] = float(interval_deviation_array(sizes, self.t_intervals[taxon]).sum())
                self.g_cnt[taxon] = len(sizes)
        if any(self.t_struct[t] for t in taxa):
            self.s_value = self._structural_value()

    def _structural_value(self) -> float:
        idx = np.flatnonzero(self.active[: self.n] & self.t_struct[self.taxon[: self.n]])
        if len(idx) < 2:
            return 0.0
        d = np.sqrt(squared_cell_distances(self.cells[idx], self.cells[idx]).astype(float))
        d *= self.ctx.cell_size_m
        np.fill_diagonal(d, np.inf)
        observed = float(d.min(axis=1).mean())
        expected = 0.5 * math.sqrt(self.area_m2 / len(idx))
        return max(0.0, 1.0 - observed / expected)

    # ------------------------------------------------- greedy (vectorized)

    def feasible_candidates(self, taxon: int) -> np.ndarray:
        """All cells where a new plant of ``taxon`` satisfies hard constraints."""
        cand = self.admissible[taxon]
        act = np.flatnonzero(self.active[: self.n])
        if not len(act) or not len(cand):
            return cand
        d2 = squared_cell_distances(cand, self.cells[act])
        need = (self.hard_factor * pair_minimum(self.t_radius_c[taxon], self.t_radius_c[self.taxon[act]], self.pair_rule)) ** 2
        return cand[np.all(d2 >= need[None, :] - EPS, axis=1)]

    def candidate_energies(self, cand: np.ndarray, taxon: int) -> np.ndarray:
        """Exact energy after adding one plant of ``taxon`` at each cell."""
        m = len(cand)
        weights = self.ctx.weights
        current = self.breakdown()
        act = np.flatnonzero(self.active[: self.n])
        cells = self.cells[act]
        taxa = self.taxon[act]
        d2 = squared_cell_distances(cand, cells) if len(act) else np.zeros((m, 0), dtype=int)

        # Grouping.
        intervals = self.t_intervals[taxon]
        if intervals:
            g_sum, g_cnt = float(self.g_sum.sum()), int(self.g_cnt.sum())
            own = taxa == taxon
            if own.any():
                labels, sizes = cluster_labels(cells[own], self.t_group2[taxon])
                near = d2[:, own] <= self.t_group2[taxon] + EPS
                onehot = np.zeros((len(labels), len(sizes)))
                onehot[np.arange(len(labels)), labels] = 1.0
                touched = (near.astype(float) @ onehot) > 0
                dev = interval_deviation_array(sizes, intervals)
                merged = 1 + touched.astype(float) @ sizes
                new_sum = g_sum - touched.astype(float) @ dev + interval_deviation_array(merged, intervals)
                new_cnt = g_cnt - touched.sum(axis=1) + 1
            else:
                new_sum = np.full(m, g_sum + interval_deviation_array(np.array([1.0]), intervals)[0])
                new_cnt = np.full(m, g_cnt + 1)
            grouping = np.where(new_cnt > 0, new_sum / np.maximum(new_cnt, 1), 0.0)
        else:
            grouping = np.full(m, current.grouping)

        # Height structure.
        if self.t_finite[taxon] and len(act):
            h = self.t_height[taxon]
            finite = self.t_finite[taxa]
            within = (d2 <= self.height_r2 + EPS) & finite[None, :]
            wf = within.astype(float)
            valid = self.h_valid[act]
            pen = self.h_pen[act]
            n2 = self.h_n[act] + 1
            pen2 = cv_penalty(n2, self.h_s1[act] + h, self.h_s2[act] + h * h, self.cv_target)
            valid2 = finite & (n2 >= 2)
            dsum = np.where(valid2, pen2, 0.0) - np.where(valid, pen, 0.0)
            dcnt = valid2.astype(float) - valid.astype(float)
            base_sum = float(pen[valid].sum())
            base_cnt = int(valid.sum())
            new_sum = base_sum + wf @ dsum
            new_cnt = base_cnt + wf @ dcnt
            hk = self.t_height0[taxa]
            own_n = 1 + within.sum(axis=1)
            own_pen = cv_penalty(own_n, h + wf @ hk, h * h + wf @ (hk * hk), self.cv_target)
            own_valid = own_n >= 2
            new_sum = new_sum + np.where(own_valid, own_pen, 0.0)
            new_cnt = new_cnt + own_valid
            height = np.where(new_cnt > 0, new_sum / np.maximum(new_cnt, 1), 0.0)
        else:
            height = np.full(m, current.height_structure)

        # Local flowering.
        occupied = self.blk_plants > 0
        f_sum = float(self.blk_pen[occupied].sum())
        f_cnt = int(occupied.sum())
        covered = np.count_nonzero((self.blk_months > 0) | self.t_bloom[taxon], axis=2)
        new_pen = (self.season_n - covered) / self.season_n
        dsum = new_pen - np.where(occupied, self.blk_pen, 0.0)
        dcnt = (~occupied).astype(int)
        br = cand[:, 0] // self.block_cells
        bc = cand[:, 1] // self.block_cells
        flowering = (f_sum + dsum[br, bc]) / (f_cnt + dcnt[br, bc])

        # Structural plants.
        if self.t_struct[taxon]:
            mask = self.t_struct[taxa]
            ns = int(mask.sum())
            if ns == 0:
                structural = np.zeros(m)
            else:
                cs = self.ctx.cell_size_m
                sc = cells[mask]
                ds = np.sqrt(d2[:, mask].astype(float)) * cs
                if ns >= 2:
                    dd = np.sqrt(squared_cell_distances(sc, sc).astype(float)) * cs
                    np.fill_diagonal(dd, np.inf)
                    nn = dd.min(axis=1)
                else:
                    nn = np.full(1, np.inf)
                nn_new = np.minimum(nn[None, :], ds)
                observed = (nn_new.sum(axis=1) + ds.min(axis=1)) / (ns + 1)
                expected = 0.5 * math.sqrt(self.area_m2 / (ns + 1))
                structural = np.maximum(0.0, 1.0 - observed / expected)
        else:
            structural = np.full(m, current.structural_plants)

        # Soft spacing (E3 variant).
        if self.soft_spacing:
            squash = lambda x: x / (1.0 + x)
            x = self.sp[act]
            base = float(squash(x).sum())
            if len(act):
                need = pair_minimum(self.t_radius_c[taxon], self.t_radius_c[taxa], self.pair_rule)
                shortfall = np.maximum(0.0, 1.0 - np.sqrt(d2.astype(float)) / need[None, :])
                neighbours = (squash(x[None, :] + shortfall) - squash(x)[None, :]).sum(axis=1)
                own = squash(shortfall.sum(axis=1))
            else:
                neighbours, own = np.zeros(m), np.zeros(m)
            spacing = (base + neighbours + own) / (len(act) + 1)
        else:
            spacing = np.zeros(m)

        # Spread over the whole bed (only when weighted).
        if weights.spread:
            n1 = float(self.blk_plants.sum()) + 1.0
            v = self.blk_plants / n1 - self.blk_share
            base = float(np.abs(v).sum())
            vb = v[br, bc]
            spread = 0.5 * (base - np.abs(vb) + np.abs(vb + 1.0 / n1))
        else:
            spread = np.full(m, current.spread)

        return (
            weights.grouping * grouping
            + weights.height_structure * height
            + weights.local_flowering * flowering
            + weights.structural_plants * structural
            + weights.spacing * spacing
            + weights.spread * spread
        )
