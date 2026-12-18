import numpy as np

from swot_coastal import stats


def test_error_stats_bias_rmse_nmad():
    rng = np.random.default_rng(0)
    ref = rng.normal(0, 1, 20000)
    est = ref + 0.1 + rng.normal(0, 0.2, ref.size)
    s = stats.error_stats(est, ref)
    assert abs(s["bias"] - 0.1) < 0.01
    assert abs(s["std"] - 0.2) < 0.01
    assert abs(s["nmad"] - 0.2) < 0.01
    assert abs(s["rmse"] - np.hypot(0.1, 0.2)) < 0.01


def test_linear_fit_recovers_slope():
    x = np.arange(10.0)
    f = stats.linear_fit(x, 2 * x + 1)
    assert np.isclose(f["slope"], 2) and np.isclose(f["intercept"], 1) and np.isclose(f["r2"], 1)
