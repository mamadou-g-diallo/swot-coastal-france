import numpy as np

from swot_coastal import uncertainty


def test_sigma_of_median_and_gaussian_zscores():
    s = uncertainty.sigma_of_median(np.array([0.04, 0.04]), np.array([4, 0]))
    assert np.isclose(s[0], np.sqrt(np.pi / 2 * 0.01)) and np.isnan(s[1])
    rng = np.random.default_rng(0)
    sig = rng.uniform(0.05, 0.5, 20000)
    err = rng.normal(0, sig)
    st = uncertainty.zscore_stats(err, sig)
    assert abs(st["nmad_z"] - 1) < 0.03 and abs(st["within_2sigma"] - 0.9545) < 0.01


def test_fit_scale_floor_recovers_parameters():
    sp = np.linspace(0.05, 0.5, 10)
    so = np.sqrt((1.5 * sp) ** 2 + 0.1**2)
    fit = uncertainty.fit_scale_floor(sp, so)
    assert np.isclose(fit["scale"], 1.5, atol=1e-6) and np.isclose(fit["floor"], 0.1, atol=1e-6)


def test_weighted_median_ignores_nan():
    v = np.array([[1.0, 1.0], [2.0, np.nan], [10.0, 3.0]])
    w = np.array([[1.0, 1.0], [1.0, 1.0], [5.0, 1.0]])
    out = uncertainty.weighted_median(v, w, axis=0)
    assert out[0] == 10.0 and out[1] in (1.0, 3.0)
