import numpy as np
import pandas as pd
import pytest

from swot_coastal import datum, tide
from swot_coastal.gridding import Grid, write_geotiff


def test_geoid_grid_bilinear(tmp_path):
    # geographic grid 0.1 deg, value = 50 + lon (linear -> exact bilinear)
    g = Grid(-2.0, 46.0, 0.1, 20, 20, crs="EPSG:4326")
    lon, lat = g.centers()
    write_geotiff(tmp_path / "n.tif", (50 + lon).astype("float32"), g)
    n = datum.GeoidGrid(tmp_path / "n.tif")
    assert np.isclose(n(-1.23, 45.2), 50 - 1.23, atol=1e-6)
    h = datum.ellipsoid_to_ign69(np.array([100.0]), np.array([-1.23]), np.array([45.2]), n)
    assert np.isclose(h[0], 100 - (50 - 1.23), atol=1e-6)


def test_zh_offset_and_clean_and_interp():
    info = {"verticalRef": {"nom_ref": "IGN69", "zh_ref": "-1.98"}}
    assert tide.zh_to_ign69_offset(info) == -1.98
    t = pd.date_range("2025-01-01", periods=61, freq="1min")
    h = np.linspace(0, 1, 61)
    h[30] += 2.0  # spike
    df = tide.clean(pd.DataFrame({"time": t, "h_zh": h, "source": 1}))
    assert len(df) == 60
    ser = pd.DataFrame({"time": df["time"], "h_ign69": df["h_zh"] - 1.98})
    v = tide.level_at(ser, [pd.Timestamp("2025-01-01 00:10:30")])
    assert v[0] == pytest.approx(10.5 / 60 - 1.98, abs=1e-6)
    gap = ser.drop(index=range(10, 40))
    assert np.isnan(tide.level_at(gap, [pd.Timestamp("2025-01-01 00:25:00")])[0])


def test_tide_phase_rising():
    t = pd.date_range("2025-01-01", periods=12 * 60, freq="1min")
    h = 2 * np.sin(2 * np.pi * np.arange(t.size) / (12.42 * 60))
    ser = pd.DataFrame({"time": t, "h_ign69": h})
    p = tide.tide_phase(ser, t[60])
    assert p["rising"] is True and 0 < p["fraction"] < 1
