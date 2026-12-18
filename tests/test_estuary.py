import numpy as np

from swot_coastal import estuary


def test_profile_and_slope_recover_linear_surface():
    s = np.linspace(0, 50_000, 5000)
    h = 0.0002 * s + np.random.default_rng(0).normal(0, 0.05, s.size)  # 20 cm/km
    p = estuary.profile(s, h, bin_km=2)
    sl = estuary.slope(p)
    assert abs(sl["slope_cm_per_km"] - 20) < 0.5
    p.loc[3, "h_median"] += 5.0  # one aberrant bin
    assert abs(estuary.slope(p, robust=True)["slope_cm_per_km"] - 20) < 1.0
    assert abs(estuary.slope(p)["slope_cm_per_km"] - 20) > 1.0


def test_along_channel_abscissa_and_offset():
    from shapely.geometry import LineString

    line = LineString([(0, 0), (1000, 0), (1000, 1000)])
    s, n = estuary.along_channel(line, np.array([500, 1100]), np.array([10, 500]))
    assert np.allclose(s, [500, 1500]) and np.allclose(n, [10, 100])
