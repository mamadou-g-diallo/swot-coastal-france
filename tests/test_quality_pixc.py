import numpy as np
import pandas as pd

from swot_coastal import pixc, quality


def test_flag_table_from_attrs_and_reject_bits():
    attrs = {"flag_meanings": "a_suspect b_degraded c_bad", "flag_masks": ["1", "2", "4"]}
    tab = quality.flag_table(attrs)
    assert tab == {"a_suspect": 1, "b_degraded": 2, "c_bad": 4}
    assert quality.reject_mask_bits(tab) == 6
    ok = quality.good(np.array([0, 1, 2, 4, 5]), tab)
    assert ok.tolist() == [True, True, False, False, False]


def test_default_geolocation_table_rejects_bad_not_suspect():
    tab = quality.GEOLOCATION_QUAL
    q = np.array([0, tab["phase_noise_suspect"], tab["no_geolocation_bad"], tab["xovercal_missing"]])
    assert quality.good(q, tab).tolist() == [True, True, False, False]


def _frame():
    return pd.DataFrame({
        "height": [10.0, 10.0, 10.0, np.nan, 10.0],
        "solid_earth_tide": [0.1] * 5, "load_tide_fes": [0.02] * 5, "pole_tide": [-0.01] * 5,
        "classification": [4, 5, 1, 4, 4],
        "geolocation_qual": [0, 0, 0, 0, quality.GEOLOCATION_QUAL["tvp_bad"]],
        "cross_track": [20_000.0, 20_000.0, 5_000.0, 20_000.0, 20_000.0],
    })


def test_corrected_height_removes_tides():
    h = pixc.corrected_height(_frame())
    assert np.isclose(h[0], 10.0 - 0.11)


def test_quality_mask():
    m = pixc.quality_mask(_frame())
    # dark water, near-nadir, NaN height and bad geolocation are rejected
    assert m.tolist() == [True, False, False, False, False]
    m = pixc.quality_mask(_frame(), min_cross_track=1000)
    assert m.tolist() == [True, False, True, False, False]
