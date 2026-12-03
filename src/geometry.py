"""Grid geometries and hard plantable-area clearance calculations."""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Mapping

import numpy as np
from scipy.ndimage import distance_transform_edt


class GeometryName(StrEnum):
    """Geometries used by the proposal's initial experiments."""

    RECTANGLE = "rectangle"
    PATH = "path"
    HOLE = "hole"


@dataclass(frozen=True)
class GridGeometry:
    """A regular grid with a plantable mask and boundary clearance map."""

    mask: np.ndarray
    cell_size_m: float
    clearance_m: np.ndarray

    def __post_init__(self) -> None:
        if self.mask.ndim != 2 or self.mask.dtype != np.bool_:
            raise ValueError("mask must be a two-dimensional boolean array")
        if self.cell_size_m <= 0:
            raise ValueError("cell_size_m must be positive")
        if self.clearance_m.shape != self.mask.shape:
            raise ValueError("clearance_m must have the same shape as mask")
        if np.any(self.clearance_m[~self.mask] != 0):
            raise ValueError("non-plantable cells must have zero clearance")

    @property
    def shape(self) -> tuple[int, int]:
        return self.mask.shape

    @property
    def plantable_cells(self) -> int:
        return int(np.count_nonzero(self.mask))

    def admissible_cells(self, radius_m: float) -> np.ndarray:
        """Return coordinates whose cell centre has enough boundary clearance."""
        if radius_m < 0:
            raise ValueError("radius_m must not be negative")
        return self.mask & (self.clearance_m >= radius_m)


def build_geometry(
    name: GeometryName | str,
    *,
    cell_size_m: float = 0.2,
    width_m: float = 5.0,
    height_m: float = 10.0,
) -> GridGeometry:
    """Build a deterministic 5 m by 10 m geometry at the requested resolution.

    The path and hole use the same outer bounding box as the rectangle. This
    holds the external geometry constant while measuring the effect of lost
    plantable cells.
    """
    try:
        geometry_name = GeometryName(name)
    except ValueError as exc:
        raise ValueError(f"unknown geometry: {name!r}") from exc

    columns = _dimension_to_cells(width_m, cell_size_m, "width_m")
    rows = _dimension_to_cells(height_m, cell_size_m, "height_m")
    mask = np.ones((rows, columns), dtype=bool)

    if geometry_name is GeometryName.PATH:
        path_width = max(1, round(0.4 / cell_size_m))
        start = (columns - path_width) // 2
        mask[:, start : start + path_width] = False
    elif geometry_name is GeometryName.HOLE:
        hole_width = max(1, round(2.0 / cell_size_m))
        hole_height = max(1, round(2.0 / cell_size_m))
        column_start = (columns - hole_width) // 2
        row_start = (rows - hole_height) // 2
        mask[row_start : row_start + hole_height, column_start : column_start + hole_width] = False

    return geometry_from_mask(mask, cell_size_m)


def geometry_from_mask(mask: np.ndarray, cell_size_m: float) -> GridGeometry:
    """Any plantable mask -> geometry with the boundary clearance map.

    ``mask[row, column]``: row 0 is the bottom edge (y = 0), column 0 the
    left edge (x = 0); True = plantable.
    """
    mask = np.asarray(mask, dtype=bool)
    if mask.ndim != 2 or not mask.any():
        raise ValueError("a bed mask must be 2-D and contain at least one plantable cell")
    padded_mask = np.pad(mask, 1, mode="constant", constant_values=False)
    # Distance from each cell centre to the nearest non-plantable cell
    # centre, minus half a cell: the distance to the actual boundary edge
    # (exact for straight edges, conservative at corners).
    clearance = distance_transform_edt(
        padded_mask, sampling=cell_size_m
    )[1:-1, 1:-1] - cell_size_m / 2
    clearance[~mask] = 0.0
    return GridGeometry(mask=mask, cell_size_m=cell_size_m, clearance_m=clearance)


def taxa_that_cannot_fit(geometry: GridGeometry, spacing_m: Mapping[str, float]) -> list[str]:
    """Taxa whose edge clearance (half the planting distance) is larger than
    the widest spot of the bed: they can never be placed there, so the
    capacity of that bed stops where the plant list first asks for one."""
    widest = float(geometry.clearance_m.max())
    return sorted(name for name, d in spacing_m.items() if d / 2 > widest + 1e-9)


def read_mask_csv(path: str | Path) -> np.ndarray:
    """Read a bed drawn as a grid of 1 (plantable) and 0 (not plantable).

    The file is read like a map or a picture: the FIRST line is the TOP
    (far) edge of the bed and the first column is the left edge. Values may
    be separated by commas, semicolons, spaces or nothing ("0110"). Empty
    lines and lines starting with # are ignored.
    """
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        cells = [c for c in re.split(r"[,;\s]+", line) if c] if re.search(r"[,;\s]", line) else list(line)
        if any(c not in ("0", "1") for c in cells):
            raise ValueError(f"{path}: only 0 and 1 are allowed, found {line!r}")
        rows.append([c == "1" for c in cells])
    if not rows or len({len(r) for r in rows}) != 1:
        raise ValueError(f"{path}: every line must have the same number of cells")
    return np.array(rows[::-1], dtype=bool)  # first line = top -> last row index


def write_mask_csv(mask: np.ndarray, path: str | Path) -> None:
    """Write a mask in the format read by ``read_mask_csv`` (top line first)."""
    lines = ["# 1 = plantable, 0 = not plantable; first line = top edge"]
    lines += [",".join("1" if v else "0" for v in row) for row in np.asarray(mask)[::-1]]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def resolve_geometry(
    name: str,
    cell_size_m: float,
    areas: Mapping[str, Mapping] | None = None,
    root: str | Path = ".",
    mask_dir: str | Path | None = None,
) -> GridGeometry:
    """A bed by name: a saved mask from a results folder, a user-defined
    mask file from the config ([areas.<name>] mask_csv), or a built-in test
    bed (rectangle, path, hole).

    A mask drawn at a coarser cell size (``[areas.<name>] cell_size_m``) is
    refined when the run uses a finer grid (e.g. 0.2 m -> 0.1 m); the ratio
    must be a whole number.
    """
    if mask_dir is not None and (Path(mask_dir) / f"{name}.csv").exists():
        return geometry_from_mask(read_mask_csv(Path(mask_dir) / f"{name}.csv"), cell_size_m)
    if areas and name in areas:
        spec = areas[name]
        mask = read_mask_csv(Path(root) / spec["mask_csv"])
        mask_cell = float(spec.get("cell_size_m", cell_size_m))
        if abs(mask_cell - cell_size_m) > 1e-9:
            factor = mask_cell / cell_size_m
            if abs(factor - round(factor)) > 1e-9 or factor < 1:
                raise ValueError(f"area {name!r}: mask cell {mask_cell} m cannot be refined to {cell_size_m} m")
            mask = np.kron(mask, np.ones((round(factor), round(factor)), dtype=bool))
        return geometry_from_mask(mask, cell_size_m)
    return build_geometry(name, cell_size_m=cell_size_m)


def _dimension_to_cells(value_m: float, cell_size_m: float, name: str) -> int:
    if value_m <= 0:
        raise ValueError(f"{name} must be positive")
    cells = round(value_m / cell_size_m)
    if not np.isclose(cells * cell_size_m, value_m):
        raise ValueError(f"{name} must be a multiple of cell_size_m")
    return cells
