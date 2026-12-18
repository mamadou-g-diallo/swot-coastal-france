import numpy as np

from swot_coastal import reference, sentinel2


def test_otsu_threshold_bounds_and_flat_water_mask():
    rng = np.random.default_rng(0)
    v = np.concatenate([rng.normal(-0.4, 0.05, 5000), rng.normal(0.4, 0.05, 5000)])
    assert -0.15 <= sentinel2.otsu(v) <= 0.25
    dem = rng.normal(0, 0.2, (50, 50))
    dem[:20, :20] = -1.4
    m = reference.flat_water_mask(dem, res=2.0, window_m=6, max_std=0.03, below=-1.0)
    assert m[5:15, 5:15].all() and not m[30:, 30:].any()
