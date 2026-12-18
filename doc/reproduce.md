Reproducing the study
=====================

Steps
-----

The scripts are numbered in the order they run. Each one reads `config/sites.yaml` and writes its
tables to `results/tables`.

| Step | Script | Notes |
|---|---|---|
| 01 | `01_inventory.py [site...]` | CMR search, one granule per acquisition |
| 02 | `02_fetch_pixc.py site [--tag _v2]` | OPeNDAP subsetting, resumable; `--tag` re-extracts with new variables |
| 03 | `03_fetch_tides.py [site...]` | REFMAR series, cleaned, ZH to NGF-IGN69 |
| 04 | `04_fetch_reference.py site` | LiDAR HD tiles at 2 m, aggregated to 10 m |
| 05 | `05_fetch_raster.py site` | Raster 100 m subsetting (axis 2) |
| 06 | `06_fetch_s2.py site` | Sentinel-2 NDWI masks |
| 07 | `07_fetch_litto3d.py site product` | Litto3D packages, 10-m aggregation |
| 10–12 | `10_axis1_passes.py`, `11_axis1_dem.py`, `12_axis1_s2.py` | per-pass grids, SWOT DEMs, Sentinel-2 DEMs |
| 13 | `13_uncertainty.py site...` | calibration of the SWOT uncertainties |
| 14 | `14_sdb.py site` | Sentinel-2 bathymetry calibrated by SWOT |
| 15 | `15_second_reference.py site` | comparisons with Litto3D, consensus reference |
| 16 | `16_temporal.py site [n_periods]` | period DEMs and change detection |
| 20 | `20_axis2_estuary.py gironde` | profiles, gauge match-ups, slopes |
| 30–35 | figures, diagram, key numbers, production costs, LaTeX values | no heavy computation |

`scripts/diagnostics/` holds the checks that motivated some choices (open water against the gauge,
layover against nearby relief, filter thresholds).

Long runs
---------

Downloads and the per-pass steps can take tens of minutes. Run them as transient user services so that
an out-of-memory event kills the step and not the session, and so that they survive a closed terminal:

    SWOT_COASTAL_DATA=/data SWOT_MEMORY_MAX=4G scripts/run_service.sh swot-pixc-brest scripts/02_fetch_pixc.py brest --workers 2
    tail -f /data/logs/swot-pixc-brest.log

Each step prints `[label] i/N  elapsed, remaining` lines and keeps a state file; restarting the same
command resumes where it stopped. On a 7-GB machine, run one PIXC extraction at a time.

Measured durations (4-core laptop, home connection) are in `results/tables/production_costs.csv`:
about 25 s of wall time per PIXC acquisition for the subsetting (50–80 thread-seconds), 3 s per pass for the gridding,
and under a minute for each DEM and validation step.

Rebuilding the documents
------------------------

    python scripts/30_figures.py fr && python scripts/30_figures.py en
    python scripts/34_figures_extensions.py fr && python scripts/34_figures_extensions.py en
    python scripts/32_values.py && python scripts/35_values_extensions.py
    cd report && lualatex rapport_fr.tex && lualatex rapport_fr.tex
    cd ../poster && lualatex poster_swot_fr.tex

Every number of the report and the poster is a LaTeX macro written by steps 32 and 35 from the
result tables.
