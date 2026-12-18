# swot-coastal-france

[![tests](https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml/badge.svg)](https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml)

**Feasibility study: SWOT KaRIn high-rate data for coastal environments.** End-to-end tests on real data of
two applications:

1. **Intertidal topography** of Arcachon Bay and of the Brest roadstead (Brittany) from SWOT PIXC heights at
   low tide, validated against the IGN LiDAR HD DTM and SHOM Litto3D, and combined with Sentinel-2.
2. **Water levels and surface slopes** along the Gironde estuary from the SWOT 100-m Raster, validated
   against six REFMAR tide gauges.

📄 Reports: [French](report/rapport_fr.pdf) · [English](report/report_en.pdf) — 🖼️ [A0 poster (FR)](poster/poster_swot_fr.pdf) —
🧭 Architecture: [EN](docs/architecture_en.md) · [FR](docs/architecture_fr.md) —
📐 Methods, equations and references: [EN](docs/methods_en.md) · [FR](docs/methods_fr.md)

![Architecture](results/figures/architecture_en.png)

## Key results (July 2023 – December 2026)

| | Data | Reference | Median | NMAD | RMSE | Coverage / r |
|---|---|---|---|---|---|---|
| Axis 1 – SWOT direct heights, 50 m | 35 low-tide PIXC passes (of 114) | LiDAR HD | −0.09 m | 0.15 m | 0.53 m | 98 % of the flats |
| Axis 1 – Sentinel-2 waterline + gauge, 10 m | 120 scenes | LiDAR HD | −0.10 m | 0.16 m | 0.47 m | 83 % |
| Axis 1 – Sentinel−2 frequency calibrated by SWOT, 10 m (no gauge) | 120 scenes + filtered SWOT DEM | LiDAR HD | −0.06 m | 0.17 m | 0.43 m | 87 % |
| Axis 2 – SWOT Raster 100 m water levels | 198 acquisitions, 768 match-ups | 6 tide gauges | −0.04 m | 0.06 m | 0.12 m | r = 0.996 |
| Axis 2 – water-surface slopes (Theil–Sen) | 145 profiles | slopes between gauges | −0.02 cm/km | 0.18 cm/km | 0.21 cm/km | r = 0.993 |

On flat mudflats the SWOT DEM reaches an NMAD of 0.11 m. The RMSE is driven by heavy tails at channel
banks, dykes and salt marshes (3.9 % of cells beyond 1 m). Both axes are judged **feasible**; the limits
(low-tide sampling, datum biases of a few cm, the narrow tidal Garonne not resolved by the 100-m Raster,
tide-gauge quality control) are discussed in the reports. All numbers above come from
`results/tables/key_numbers.json`.

| Arcachon: SWOT DEM vs LiDAR | Gironde: SWOT vs tide gauges and slopes |
|---|---|
| ![](results/figures/a1_dem_maps_en.png) | ![](results/figures/a2_validation_slopes_en.png) |

## Extensions (gaps of the internship call, December 2026)

| Topic | Result |
|---|---|
| **Brittany site** (Brest roadstead, 210 passes, 58 at low tide) | Same chain, unchanged. In this ria, layover from the steep banks degrades the raw DEM (NMAD 0.77 m, RMSE 3.27 m vs LiDAR HD); flat mudflats stay at NMAD 0.09 m against a consensus reference (LiDAR HD and Litto3D agreeing within 0.5 m). A fixed filtering rule (predicted σ ≤ 0.3 m, cells classified as wet) gives RMSE 1.02 m on 51 % of the flats (Arcachon: 0.28 m on 82 %). **Partly feasible.** |
| **Per-pixel uncertainties** (PIXC `dheight_dphase × phase_noise_std`, Raster `wse_uncert`) | Informative (the observed error rises monotonically with σ) but underestimated: observed² = (0.76 σ)² + (0.35 m)² at Arcachon. Filtering at σ ≤ 0.15 m lowers the Arcachon RMSE from 0.53 to 0.34 m (86 % coverage). Raster `wse_uncert` is exact at pixel level (scatter 8.7 vs 8.6 cm), but levels have a 5.4-cm floor that does not average out. |
| **Second reference: Litto3D** (SHOM/IGN, open download) | Agrees with LiDAR HD at Arcachon (median −0.5 cm, NMAD 6 cm): the −9 cm SWOT bias is not a reference artefact. At Brest the two surveys disagree (RMSE 4.1 m: water at flight, 2011 vs 2021): the reference itself is uncertain. |
| **Time series** (three periods, null test, 1-km block bootstrap) | Detectable change 0.34 m (Arcachon) and 0.49 m (Brest) per 50-m cell; 4–5 % of cells significant between periods, i.e. the false-alarm rate: no morphological change above noise in 2023–2026. A common −2 cm shift is within the per-track biases. |
| **Link with Hytech products: Sentinel-2 bathymetry calibrated by SWOT** | At Arcachon (11 scenes), calibrating the log-ratio SDB with SWOT intertidal depths is as good as calibrating with Litto3D (r 0.58 vs 0.66); NMAD 0.25 m at 1–2 m depth, saturation beyond 2–3 m (turbid water); seamless junction with the SWOT DEM (median −3 cm). Not feasible at Brest (optical limit). |
| **Production** | 52 MB per PIXC acquisition (17 × less than whole granules); ~35 acquisitions per site and year, 1.8 GB, < 2 CPU-minutes; 30 sites ≈ 54 GB and 19 download thread-hours per year. |

Details: report Section 6 ([FR](report/rapport_fr.pdf) · [EN](report/report_en.pdf)), equations 16–23 in the methods
annex. All numbers come from `results/tables/key_numbers_extensions.json`.

| Brest: SWOT DEM vs LiDAR HD | Extensions at a glance |
|---|---|
| ![](results/figures/e1_brest_dem_maps_en.png) | ![](results/figures/p1_extensions_en.png) |

## Repository layout

- `src/swot_coastal/`: reusable, tested package.
  - `granules`: CMR search, one granule per acquisition.
  - `opendap`: server-side subsetting via OPeNDAP/Hyrax.
  - `quality`: bit-flag decoding.
  - `pixc`: corrections and filters.
  - `datum`: RAF20 → NGF-IGN69.
  - `tide`: REFMAR access and quality control.
  - `gridding`: robust binning.
  - `intertidal`: direct heights, waterline, isotonic calibration.
  - `estuary`: along-channel profiles and slopes.
  - `sentinel2`: NDWI masks.
  - `reference`: IGN LiDAR HD.
  - `stats`: validation statistics.
  - `uncertainty`: predicted vs observed uncertainties, weighted median.
  - `litto3d`: Litto3D download (SHOM INSPIRE) and 10-m aggregation.
  - `bathymetry`: log-ratio satellite-derived bathymetry.
  - `progress`: resumable state.
- `scripts/`: numbered steps.
  - `01`–`06`: data acquisition.
  - `10`–`12`: axis 1.
  - `20`: axis 2.
  - `07`: Litto3D; `13`–`16`: uncertainties, SDB, second reference, time series.
  - `30`–`35`: figures, diagram, key numbers, production costs and LaTeX tables.
  - `diagnostics/`: open-water check, layover and filter diagnostics.
  - `run_service.sh`: runs a step as a memory-capped `systemd --user` service.
- `config/sites.yaml`: sites, passes, tide gauges, validation domain.
- `results/tables`, `results/figures`: all results; figures and text numbers are generated from the tables.
- `report/`, `poster/`, `docs/`: LaTeX sources and PDFs, architecture notes.

## Reproduce

```bash
pip install .                                  # or: pip install ".[dev]" for tests and ruff
export SWOT_COASTAL_DATA=/path/to/data         # heavy data, never versioned
# Earthdata credentials: machine urs.earthdata.nasa.gov in ~/.netrc (read by earthaccess)
python scripts/01_inventory.py
scripts/run_service.sh swot-pixc scripts/02_fetch_pixc.py arcachon   # resumable, prints i/N
python scripts/03_fetch_tides.py
python scripts/04_fetch_reference.py arcachon
python scripts/05_fetch_raster.py gironde
python scripts/06_fetch_s2.py arcachon
python scripts/10_axis1_passes.py arcachon && python scripts/11_axis1_dem.py arcachon && python scripts/12_axis1_s2.py arcachon
python scripts/20_axis2_estuary.py gironde
python scripts/07_fetch_litto3d.py arcachon naq2020
python scripts/13_uncertainty.py arcachon brest gironde && python scripts/15_second_reference.py arcachon
python scripts/16_temporal.py arcachon 3 && python scripts/14_sdb.py arcachon
python scripts/30_figures.py en && python scripts/31_architecture.py en && python scripts/32_values.py
python scripts/33_production.py && python scripts/34_figures_extensions.py en && python scripts/35_values_extensions.py
pytest -q
```

## Data and references

SWOT L2 HR PIXC and Raster, version D (NASA/CNES, PO.DAAC); REFMAR tide gauges (SHOM and partners);
IGN LiDAR HD and RAF20 (Licence Ouverte Etalab 2.0); SHOM/IGN Litto3D Nouvelle-Aquitaine 2020–2022 and Finistère 2014 (open licence); Copernicus Sentinel-2 L2A Collection 1 (ESA/EU, via
Earth Search). Methods follow Fu et al. (2024, GRL), Salameh et al. (2024, RSE), Sun et al. (2025, GRL)
the waterline method of Mason et al. (1995, GRL) and the log-ratio bathymetry of Stumpf et al. (2003, L&O) and Caballero & Stumpf (2020, Remote Sensing).

Sibling studies by the same author that use the `nisar_s1` package:
[nisar-s1-forest-france](https://github.com/mamadou-g-diallo/nisar-s1-forest-france),
[nisar-s1-mangroves-senegal](https://github.com/mamadou-g-diallo/nisar-s1-mangroves-senegal).

License: Apache-2.0.
