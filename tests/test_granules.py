from swot_coastal import granules

A = "SWOT_L2_HR_PIXC_032_348_076R_20250510T103552_20250510T103603_PID0_01"


R = "SWOT_L2_HR_Raster_100m_UTM30T_N_x_x_x_021_113_117F_20240914T131611_20240914T131632_PGD0_01_swot"


def test_parse_name_reads_pixc_fields():
    g = granules.parse_name(A + ".nc")
    assert (g.cycle, g.pass_number, g.tile, g.crid, g.counter) == (32, 348, "076R", "PID0", 1)
    assert g.name == A
    assert g.start.hour == 10


def test_parse_name_keeps_full_raster_name():
    g = granules.parse_name(R)
    assert g.product == "Raster_100m" and g.tile == "117F" and g.pass_number == 113
    assert g.name.endswith("_swot")


B = "SWOT_L2_HR_PIXC_032_348_076R_20250510T103552_20250510T103603_PGD0_01"


C = "SWOT_L2_HR_PIXC_032_348_076L_20250510T103552_20250510T103603_PID2_01"


def test_best_granules_prefers_reprocessed_version_and_filters_tiles():
    best = granules.best_granules([A, B, C, "junk"], tiles={"076R"})
    assert [g.name for g in best] == [B]
    best = granules.best_granules([A, C])
    assert len(best) == 2
