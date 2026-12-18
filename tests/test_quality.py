import numpy as np

from swot_coastal import quality


def test_flag_table_from_attributes_and_rejected_bits():
    attrs = {"flag_meanings": "a_suspect b_degraded c_bad", "flag_masks": ["1", "2", "4"]}
    tab = quality.flag_table(attrs)
    assert tab == {"a_suspect": 1, "b_degraded": 2, "c_bad": 4}
    assert quality.reject_mask_bits(tab) == 6
    ok = quality.good(np.array([0, 1, 2, 4, 5]), tab)
    assert ok.tolist() == [True, True, False, False, False]


def test_default_table_rejects_bad_but_keeps_suspect():
    tab = quality.GEOLOCATION_QUAL
    q = np.array([0, tab["phase_noise_suspect"], tab["no_geolocation_bad"], tab["xovercal_missing"]])
    assert quality.good(q, tab).tolist() == [True, True, False, False]
