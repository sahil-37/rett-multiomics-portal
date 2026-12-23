"""Cell selection logic, kept free of Dash so it can be tested directly."""

import numpy as np
import pandas as pd


def of_type(cells: pd.DataFrame, cell_type: str | None) -> np.ndarray:
    if cell_type is None:
        return np.ones(len(cells), dtype=bool)
    return (cells["cell_type"] == cell_type).to_numpy()


def at_least(values: np.ndarray, minimum: float) -> np.ndarray:
    """A minimum of zero means detected at all, so cells with no reads never pass."""
    return (values > 0) & (values >= minimum)


def inside(points: np.ndarray, region: dict) -> np.ndarray:
    """Which points fall in the outline: count its edges crossed by a ray to the right."""
    px, py = points[:, 0], points[:, 1]
    xs, ys = np.asarray(region["x"], float), np.asarray(region["y"], float)
    result = np.zeros(len(points), dtype=bool)
    for x1, y1, x2, y2 in zip(xs, ys, np.roll(xs, -1), np.roll(ys, -1), strict=True):
        crosses = (y1 > py) != (y2 > py)
        if crosses.any():
            result ^= crosses & (px < (x2 - x1) * (py - y1) / ((y2 - y1) or 1) + x1)
    return result


def share_passing(
    cells: pd.DataFrame, pool: np.ndarray, passing: np.ndarray, min_cells: int = 20
) -> pd.DataFrame:
    """Per sample and cell type, the share of pooled cells that pass."""
    d = cells.loc[pool, ["sample", "genotype", "cell_type"]].assign(value=passing[pool])
    g = d.groupby(["sample", "genotype", "cell_type"])["value"]
    out = g.agg(["mean", "size"]).reset_index().rename(columns={"mean": "value"})
    return out[out["size"] >= min_cells]
