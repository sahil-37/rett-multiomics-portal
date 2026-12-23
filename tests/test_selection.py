import numpy as np
import pandas as pd

from rettportal.app import selection


def test_inside_handles_a_concave_outline():
    u = {"x": [0, 3, 3, 2, 2, 1, 1, 0], "y": [0, 0, 3, 3, 1, 1, 3, 3]}
    pts = np.array([[0.5, 2], [1.5, 2], [2.5, 2], [1.5, 0.5], [4, 1], [-1, 1]])
    assert selection.inside(pts, u).tolist() == [True, False, True, True, False, False]


def test_zero_minimum_still_needs_a_detected_read():
    assert selection.at_least(np.array([0, 0.2, 1.0]), 0).tolist() == [False, True, True]


def test_share_counts_only_pooled_cells_and_drops_small_groups():
    cells = pd.DataFrame({"sample": ["A"] * 40 + ["B"] * 10, "genotype": "CTRL", "cell_type": "N"})
    pool = np.ones(50, dtype=bool)
    pool[:10] = False
    out = selection.share_passing(cells, pool, np.arange(50) < 25)
    assert out[["sample", "size", "value"]].to_numpy().tolist() == [["A", 30, 0.5]]
