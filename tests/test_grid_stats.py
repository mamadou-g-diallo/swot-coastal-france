import numpy as np

from swot_coastal import stats
from swot_coastal.gridding import Grid, bin_points, block_reduce


def test_grid_index_and_bin():
    g = Grid.from_bounds(0, 0, 100, 50, 10)
    assert g.shape == (5, 10)
    r, c = g.index(np.array([5, 95, 150]), np.array([45, 5, 5]))
    assert r.tolist() == [0, 4, -1] and c.tolist() == [0, 9, -1]
    x = np.array([5, 5, 5, 15])
    y = np.array([45, 45, 45, 45])
    z = np.array([1.0, 2.0, 30.0, 4.0])
    b = bin_points(g, x, y, z, min_count=2)
    assert b["median"][0, 0] == 2.0 and b["count"][0, 0] == 3
    assert np.isnan(b["median"][0, 1])
    assert np.isclose(b["nmad"][0, 0], 1.4826)


def test_block_reduce():
    a = np.arange(16, dtype=float).reshape(4, 4)
    r = block_reduce(a, 2)
    assert r.shape == (2, 2) and r[0, 0] == np.mean([0, 1, 4, 5])


def test_error_stats():
    rng = np.random.default_rng(0)
    ref = rng.normal(0, 1, 20000)
    est = ref + 0.1 + rng.normal(0, 0.2, ref.size)
    s = stats.error_stats(est, ref)
    assert abs(s["bias"] - 0.1) < 0.01
    assert abs(s["std"] - 0.2) < 0.01
    assert abs(s["nmad"] - 0.2) < 0.01
    assert abs(s["rmse"] - np.hypot(0.1, 0.2)) < 0.01


def test_linear_fit():
    x = np.arange(10.0)
    f = stats.linear_fit(x, 2 * x + 1)
    assert np.isclose(f["slope"], 2) and np.isclose(f["intercept"], 1) and np.isclose(f["r2"], 1)
