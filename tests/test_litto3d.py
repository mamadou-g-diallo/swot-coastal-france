import numpy as np

from swot_coastal import litto3d
from swot_coastal.gridding import Grid


def test_package_bounds_and_selection_on_mask():
    assert litto3d.package_bounds("0145_6840") == (145000, 6835000, 150000, 6840000)
    g = Grid.from_bounds(140000, 6830000, 160000, 6850000, 500.0)
    X, Y = g.centers()
    m = (np.abs(X - 147250) < 300) & (np.abs(Y - 6837250) < 300)
    assert litto3d.select_packages(["0145_6840", "0150_6840", "0145_6845"], g, m) == ["0145_6840"]


def test_aggregation_of_one_metre_tile_to_ten_metres(tmp_path):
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
