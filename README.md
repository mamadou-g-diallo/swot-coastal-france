# swot-coastal-france

[![tests](https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml/badge.svg)](https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml)

**Feasibility study: SWOT KaRIn high-rate data for coastal environments.** End-to-end tests on real data of
two applications:

1. **Intertidal topography** of Arcachon Bay from SWOT PIXC heights at low tide, validated against the
   IGN LiDAR HD DTM, and combined with Sentinel-2 waterlines.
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
| Axis 1 – Sentinel-2 frequency calibrated by SWOT, 10 m (no gauge) | 120 scenes + SWOT DEM | LiDAR HD | −0.05 m | 0.17 m | 0.40 m | 87 % |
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
  - `progress`: resumable state.
- `scripts/`: numbered steps.
  - `01`–`06`: data acquisition.
  - `10`–`12`: axis 1.
  - `20`: axis 2.
  - `30`–`32`: figures, diagram, key numbers and LaTeX tables.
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
python scripts/30_figures.py en && python scripts/31_architecture.py en && python scripts/32_values.py
pytest -q
```

## Data and references

SWOT L2 HR PIXC and Raster, version D (NASA/CNES, PO.DAAC); REFMAR tide gauges (SHOM and partners);
IGN LiDAR HD and RAF20 (Licence Ouverte Etalab 2.0); Copernicus Sentinel-2 L2A Collection 1 (ESA/EU, via
Earth Search). Methods follow Fu et al. (2024, GRL), Salameh et al. (2024, RSE), Sun et al. (2025, GRL)
and the waterline method of Mason et al. (1995, GRL).

Sibling studies by the same author that use the `nisar_s1` package:
[nisar-s1-forest-france](https://github.com/mamadou-g-diallo/nisar-s1-forest-france),
[nisar-s1-mangroves-senegal](https://github.com/mamadou-g-diallo/nisar-s1-mangroves-senegal).

License: Apache-2.0.
