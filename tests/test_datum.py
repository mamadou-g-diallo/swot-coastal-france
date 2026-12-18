import numpy as np

from swot_coastal import datum
from swot_coastal.gridding import Grid, write_geotiff


def test_geoid_grid_interpolates_bilinearly(tmp_path):
    # geographic grid 0.1 deg, value = 50 + lon (linear -> exact bilinear)
    g = Grid(-2.0, 46.0, 0.1, 20, 20, crs="EPSG:4326")
    lon, lat = g.centers()
    write_geotiff(tmp_path / "n.tif", (50 + lon).astype("float32"), g)
    n = datum.GeoidGrid(tmp_path / "n.tif")
    assert np.isclose(n(-1.23, 45.2), 50 - 1.23, atol=1e-6)
    h = datum.ellipsoid_to_ign69(np.array([100.0]), np.array([-1.23]), np.array([45.2]), n)
    assert np.isclose(h[0], 100 - (50 - 1.23), atol=1e-6)
