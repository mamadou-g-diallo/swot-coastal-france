import numpy as np

from swot_coastal import estuary, opendap, reference, sentinel2

DMR = """<?xml version="1.0" encoding="ISO-8859-1"?>
<Dataset xmlns="http://xml.opendap.org/ns/DAP/4.0#" name="x">
  <Group name="pixel_cloud">
    <Dimension name="points" size="1000"/>
    <Float32 name="height"><Dim name="/pixel_cloud/points"/>
      <Attribute name="units" type="String"><Value>m</Value></Attribute></Float32>
    <UInt32 name="geolocation_qual"><Dim name="/pixel_cloud/points"/>
      <Attribute name="flag_masks" type="UInt32"><Value>1</Value><Value>2</Value></Attribute>
      <Attribute name="flag_meanings" type="String"><Value>a_suspect b_bad</Value></Attribute></UInt32>
  </Group>
</Dataset>"""


def test_parse_dmr():
    d = opendap.parse_dmr(DMR)
    assert d["dims"]["pixel_cloud/points"] == 1000
    v = d["vars"]["/pixel_cloud/geolocation_qual"]
    assert v["attrs"]["flag_masks"] == ["1", "2"] and v["type"] == "UInt32"
    assert d["vars"]["/pixel_cloud/height"]["attrs"]["units"] == "m"


def test_bbox_index_range():
    lat = np.linspace(44, 45, 101)
    lon = np.full(101, -1.1)
    assert opendap.bbox_index_range(lat, lon, (-1.2, 44.5, -1.0, 44.6), stride=10, n_total=1010, pad=0) == (500, 600)
    assert opendap.bbox_index_range(lat, lon, (0, 0, 1, 1), 10, 1010) is None


def test_profile_and_slope():
    s = np.linspace(0, 50_000, 5000)
    h = 0.0002 * s + np.random.default_rng(0).normal(0, 0.05, s.size)  # 20 cm/km
    p = estuary.profile(s, h, bin_km=2)
    sl = estuary.slope(p)
    assert abs(sl["slope_cm_per_km"] - 20) < 0.5
    p.loc[3, "h_median"] += 5.0  # one aberrant bin
    assert abs(estuary.slope(p, robust=True)["slope_cm_per_km"] - 20) < 1.0
    assert abs(estuary.slope(p)["slope_cm_per_km"] - 20) > 1.0


def test_along_channel():
    from shapely.geometry import LineString

    line = LineString([(0, 0), (1000, 0), (1000, 1000)])
    s, n = estuary.along_channel(line, np.array([500, 1100]), np.array([10, 500]))
    assert np.allclose(s, [500, 1500]) and np.allclose(n, [10, 100])


def test_otsu_bounds_and_flat_mask():
    rng = np.random.default_rng(0)
    v = np.concatenate([rng.normal(-0.4, 0.05, 5000), rng.normal(0.4, 0.05, 5000)])
    assert -0.15 <= sentinel2.otsu(v) <= 0.25
    dem = rng.normal(0, 0.2, (50, 50))
    dem[:20, :20] = -1.4
    m = reference.flat_water_mask(dem, res=2.0, window_m=6, max_std=0.03, below=-1.0)
    assert m[5:15, 5:15].all() and not m[30:, 30:].any()
