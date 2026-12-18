import numpy as np

from swot_coastal import intertidal


def test_waterline_threshold_recovers_elevation():
    rng = np.random.default_rng(1)
    levels = rng.uniform(-2, 2, 80)
    z_true = np.array([-1.0, 0.0, 0.7, 1.5])
    wet = (levels[:, None] > z_true[None, :]).astype(float)
    wet[5, 0] = np.nan  # cloud
    out = intertidal.waterline_threshold(wet, levels)
    assert np.all(np.abs(out["z"] - z_true) < 0.15)
    assert np.all(out["errors"] == 0)


def test_waterline_status_flags_always_wet_or_dry():
    levels = np.array([0.0, 1.0, 2.0])
    wet = np.array([[1, 0], [1, 0], [1, 0]], dtype=float)
    out = intertidal.waterline_threshold(wet, levels)
    assert out["status"].tolist() == [1, 2]
    assert np.all(np.isnan(out["z"]))


def test_waterline_tolerates_misclassified_observations():
    rng = np.random.default_rng(2)
    levels = rng.uniform(-2, 2, 200)
    wet = (levels > 0.3).astype(float)
    flip = rng.random(200) < 0.05
    wet[flip] = 1 - wet[flip]
    out = intertidal.waterline_threshold(wet[:, None], levels)
    assert abs(out["z"][0] - 0.3) < 0.2


def test_emerged_cells_and_multi_pass_median():
    h = np.array([[0.5, 0.1], [1.0, np.nan]])
    m = intertidal.emerged_cells(h, np.full_like(h, 0.2), np.full(h.shape, 9), water_level=0.0)
    assert m.tolist() == [[True, False], [True, False]]
    stack = np.stack([h, h + 0.1, h - 0.1])
    em = np.stack([m, m, np.zeros_like(m)])
    dem, n = intertidal.combine_passes(stack, em, min_passes=2)
    assert np.isclose(dem[0, 0], 0.55) and n[0, 0] == 2 and np.isnan(dem[0, 1])


def test_inundation_frequency_isotonic_calibration():
    rng = np.random.default_rng(3)
    z = rng.uniform(-2, 2, 500)
    levels = rng.uniform(-2.5, 2.5, 60)
    wet = (levels[:, None] > z[None, :]).astype(float)
    f, n = intertidal.inundation_frequency(wet)
    assert n.min() == 60
    model, z_hat = intertidal.calibrate_frequency(f, z + rng.normal(0, 0.1, z.size), freq_all=f)
    assert np.sqrt(np.mean((z_hat - z) ** 2)) < 0.25
