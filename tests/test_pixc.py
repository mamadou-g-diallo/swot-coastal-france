import numpy as np
import pandas as pd

from swot_coastal import pixc, quality


def _frame():
    return pd.DataFrame({
        "height": [10.0, 10.0, 10.0, np.nan, 10.0],
        "solid_earth_tide": [0.1] * 5, "load_tide_fes": [0.02] * 5, "pole_tide": [-0.01] * 5,
        "classification": [4, 5, 1, 4, 4],
        "geolocation_qual": [0, 0, 0, 0, quality.GEOLOCATION_QUAL["tvp_bad"]],
        "cross_track": [20_000.0, 20_000.0, 5_000.0, 20_000.0, 20_000.0],
    })


def test_corrected_height_removes_geophysical_tides():
    h = pixc.corrected_height(_frame())
    assert np.isclose(h[0], 10.0 - 0.11)


def test_quality_mask_rejects_dark_water_nadir_and_bad_flags():
    m = pixc.quality_mask(_frame())
    # dark water, near-nadir, NaN height and bad geolocation are rejected
    assert m.tolist() == [True, False, False, False, False]
    m = pixc.quality_mask(_frame(), min_cross_track=1000)
    assert m.tolist() == [True, False, True, False, False]


def test_height_uncertainty_from_phase_noise():
    df = pd.DataFrame({"dheight_dphase": [-2.0, 3.0], "phase_noise_std": [0.05, 0.1]})
    assert np.allclose(pixc.height_uncertainty(df), [0.1, 0.3])
    assert np.isnan(pixc.height_uncertainty(pd.DataFrame({"height": [1.0]}))).all()
