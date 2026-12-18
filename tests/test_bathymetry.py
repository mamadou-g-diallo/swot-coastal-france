import numpy as np


def test_stumpf_ratio_and_linear_calibration():
    from swot_coastal import bathymetry

    rng = np.random.default_rng(1)
    depth = rng.uniform(0.5, 8, 500)
    # synthetic water column: the blue/green log ratio grows linearly with depth
    p_true = 1.0 + 0.02 * depth
    green = np.full(500, 0.05)
    blue = np.exp(p_true * np.log(1000 * green)) / 1000
    p = bathymetry.psdb(blue, green)
    assert np.allclose(p, p_true)
    m = bathymetry.fit_linear(p, depth)
    assert np.isclose(m["m1"], 50.0, rtol=1e-3) and np.isclose(m["m0"], 50.0, rtol=1e-3)
    assert np.allclose(bathymetry.apply_linear(p, m), depth, atol=1e-2)
    assert bathymetry.water_pixels([0.05, 0.05], [0.01, 0.2]).tolist() == [True, False]
