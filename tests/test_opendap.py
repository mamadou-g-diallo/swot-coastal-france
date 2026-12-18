import numpy as np

from swot_coastal import opendap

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


def test_parse_dmr_reads_dimensions_and_attributes():
    d = opendap.parse_dmr(DMR)
    assert d["dims"]["pixel_cloud/points"] == 1000
    v = d["vars"]["/pixel_cloud/geolocation_qual"]
    assert v["attrs"]["flag_masks"] == ["1", "2"] and v["type"] == "UInt32"
    assert d["vars"]["/pixel_cloud/height"]["attrs"]["units"] == "m"


def test_bbox_index_range_pads_strided_hits():
    lat = np.linspace(44, 45, 101)
    lon = np.full(101, -1.1)
    assert opendap.bbox_index_range(lat, lon, (-1.2, 44.5, -1.0, 44.6), stride=10, n_total=1010, pad=0) == (500, 600)
    assert opendap.bbox_index_range(lat, lon, (0, 0, 1, 1), 10, 1010) is None
