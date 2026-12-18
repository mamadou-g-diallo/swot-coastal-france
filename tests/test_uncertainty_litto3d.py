import numpy as np
import pandas as pd

from swot_coastal import litto3d, pixc, uncertainty
from swot_coastal.gridding import Grid


def test_height_uncertainty_from_phase_noise():
    df = pd.DataFrame({"dheight_dphase": [-2.0, 3.0], "phase_noise_std": [0.05, 0.1]})
    assert np.allclose(pixc.height_uncertainty(df), [0.1, 0.3])
    assert np.isnan(pixc.height_uncertainty(pd.DataFrame({"height": [1.0]}))).all()


def test_sigma_of_median_and_zscores():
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


def test_weighted_median():
    v = np.array([[1.0, 1.0], [2.0, np.nan], [10.0, 3.0]])
    w = np.array([[1.0, 1.0], [1.0, 1.0], [5.0, 1.0]])
    out = uncertainty.weighted_median(v, w, axis=0)
    assert out[0] == 10.0 and out[1] in (1.0, 3.0)


def test_litto3d_package_bounds_and_selection():
    assert litto3d.package_bounds("0145_6840") == (145000, 6835000, 150000, 6840000)
    g = Grid.from_bounds(140000, 6830000, 160000, 6850000, 500.0)
    X, Y = g.centers()
    m = (np.abs(X - 147250) < 300) & (np.abs(Y - 6837250) < 300)
    assert litto3d.select_packages(["0145_6840", "0150_6840", "0145_6845"], g, m) == ["0145_6840"]


def test_litto3d_aggregation(tmp_path):
    # one 1-km ASCII tile with a west-east ramp; aggregated to 10 m it must keep the ramp
    n = 1000
    a = np.tile(np.arange(n, dtype=float) * 0.01, (n, 1))
    a[0, 0] = -99999
    hdr = f"ncols {n}\nnrows {n}\nxllcorner 147999.5\nyllcorner 6836000.5\ncellsize 1\nnodata_value -99999\n"
    p = tmp_path / "LITTO3D_FRA_0148_6837_MNT_x.asc"
    with open(p, "w") as f:
        f.write(hdr)
        np.savetxt(f, a, fmt="%.2f")
    g = Grid.from_bounds(147000, 6835000, 150000, 6838000, 10.0)
    mean = np.full(g.shape, np.nan)
    std = np.full(g.shape, np.nan)
    cnt = np.zeros(g.shape, int)
    litto3d.aggregate_into([p], g, mean, std, cnt)
    r = int((g.y0 - 6836500) // 10)
    c0 = int((148000 - g.x0) // 10)
    assert np.isclose(mean[r, c0], np.mean(np.arange(10) * 0.01))
    assert np.isclose(mean[r, c0 + 50], np.mean((500 + np.arange(10)) * 0.01))
    assert np.isfinite(mean).sum() == 100 * 100 and cnt.max() == 1


def test_stumpf_psdb_and_linear_fit():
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
