# Processing-chain architecture

*[Version française](architecture_fr.md)*

![Diagram](../results/figures/architecture_en.png)

The chain runs from acquisition search to the poster. Each block is a module of the `swot_coastal`
package called by a numbered script in `scripts/`. Heavy data live in `$SWOT_COASTAL_DATA` (outside
Git); Earthdata credentials stay in `~/.netrc`.

## 1. Data access and selection (`granules`, `opendap`)

| Choice | Rationale |
|---|---|
| CMR search through `earthaccess` (`scripts/01_inventory.py`) | Official NASA entry point; searches start on 2023-07-26 to exclude the 1-day calibration orbit. |
| One granule per acquisition (`best_granules`) | The same acquisition is archived several times (forward `PI*` and reprocessed `PG*` products, production counters); the newest version, then reprocessing, is kept. |
| Server-side subsetting with OPeNDAP/Hyrax (`opendap.subset_pixc`) | A PIXC tile is about 0.9 GB and the site covers a few percent of it. A 1-in-200 latitude sample locates the index range, then only 13 variables are requested over that range: each acquisition gives a 20–75 MB Parquet file instead of a 0.9 GB granule. This also bypassed an outage of the PO.DAAC download server (HTTP 502) during the study. |
| Tile choice | Pass 348 sees Arcachon in its right half-swath (076R, 3–22 km from nadir; 075R/076L only graze the bay at nadir and are dropped); pass 113 in its left half-swath (233L). For the Gironde, passes 042/113/348/419 are covered by the **100-m Raster** (tiles 037F/038F/117F/118F). |
| PIXC for tidal flats, Raster for the estuary | Tidal flats need native resolution (tens of metres) and the heights of *emerged* surfaces, which the Raster (water aggregation only) does not provide. For the estuary, the 100-m Raster is sufficient and already corrected. |

## 2. Quality and corrections (`quality`, `pixc`, `datum`)

* **Quality flags**: `geolocation_qual` bits are decoded from their names (`flag_meanings`); *bad*,
  *degraded*, *missing* and `large_karin_gap` bits are rejected, *suspect* bits are kept.
* **Classification**: dark water (class 5) is excluded because its interferogram is too noisy. On tidal
  flats the other classes are kept: wet, Ka-band-bright emerged mudflats are often classified as
  "water", yet they carry the topographic information.
* **Geometry**: cross-track distance 3–64 km (PIXC) and 10–60 km (Raster); KaRIn precision degrades near
  nadir. The error is tabulated against this distance.
* **`sig0`, ice cover, dark-water fraction**: `sig0` and `dark_frac` are read (Raster pixels with
  `dark_frac` ≥ 0.5 are rejected). The ice flags (`ice_clim_flag`, `ice_dyn_flag`) are irrelevant on
  these temperate sites; they are documented but not used as a filter.
* **Corrections**: in the PIXC, `height` already includes the dry/wet troposphere, ionosphere and
  crossover calibration corrections; the solid-earth, load (FES) and pole tides are *not* applied and are
  removed to obtain crust-fixed heights, comparable with tide gauges and LiDAR:
  `h_corr = height − solid_earth_tide − load_tide_fes − pole_tide`. In the Raster, `wse` already has these
  tides removed but refers to the EGM2008 geoid.
* **Vertical datum**: NGF-IGN69 altitudes with the IGN **RAF20** grid: `H = h − N_RAF20` (PIXC),
  `H = wse + geoid − N_RAF20` (Raster). EGM2008 − RAF20 ≈ 0.64 m at Arcachon, so it cannot be neglected.

## 3. Tide attribution (`tide`)

1-min REFMAR series (SHOM, source 1) are downloaded month by month and cached. Spikes (more than 0.3 m
from an 11-min rolling median) are removed. Heights are converted from chart datum to IGN69 with the
datum connection published by SHOM (`zh_ref`). For each pass we compute:

* the level at illumination time (linear interpolation, no interpolation across gaps longer than 15 min);
* the tide phase (rising/falling, position between local low and high water).

Bassens and Bordeaux publish no IGN69 connection, so these two gauges are excluded.

## 4. Intertidal reconstruction (`intertidal`)

1. **Direct interferometric heights** (after Salameh et al., 2024): 50-m median binning of the PIXC
   heights (with NMAD and count). A cell is *emerged* when its height exceeds the water level by
   `max(0.30 m, 2·NMAD/√n)`. Only passes with the Eyrac level ≤ 0 m IGN69 are used: at low tide, the
   emerged area contains those of all higher tides. The DEM is the median of the emerged heights.
2. **Sentinel-2 waterline + tide gauge**: for each 10-m pixel, the level that best separates its wet
   from its dry observations (NDWI water mask with Otsu threshold, SCL cloud mask). Pixels that
   contradict this level in more than 15 % of their observations are rejected.
3. **Sentinel-2 inundation frequency calibrated by SWOT** (in the spirit of Sun et al., 2025): a monotonic
   mapping (decreasing isotonic regression) from frequency to elevation is learnt on the 50-m cells where
   the SWOT DEM exists, then applied at 10 m. **No tide gauge is needed.**

## 5. Validation (`stats`, `reference`)

* **Reference**: IGN LiDAR HD DTM, read as raw floats (`image/x-bil;bits=32`) from the Géoplateforme
  WMS-R service, at 2 m, then averaged to 10 and 50 m. Surfaces under water at LiDAR flight time (flat
  cells with standard deviation below 2 cm, below −0.9 m) are masked.
* **Domain**: the lagoon interior between −1.0 m (above the water at LiDAR flight time) and +2.9 m
  (highest astronomical tide). The oceanic beaches, the Cap Ferret spit and the inlet banks are
  excluded: there, waves and inlet hydrodynamics decouple the water level from Eyrac.
* **Statistics**: bias, median, standard deviation, RMSE, NMAD (`1.4826 · median|d − median(d)|`), mean
  absolute error, 95th percentile of absolute errors and Pearson r. Errors are also broken down by
  elevation class, cross-track distance and height above water. Profiles and difference maps are
  produced as well.

## 6. Estuary (`estuary`)

The channel axis runs from the mouth to Bordeaux. Each pixel gets a curvilinear abscissa `s` and a
distance to the axis. Profiles are 2-km medians; a value is rejected when it departs from its bin
median by more than `max(0.5 m, 3 NMAD)`. Slopes are least-squares fits. Validation compares the SWOT
median within 3 km of each gauge with the gauge level at the same time. The SWOT slope is also compared
with the slope between gauges, computed over the same reach.

## 7. Resumable execution

* Each long step writes a JSON state (`$SWOT_COASTAL_DATA/logs/*.json`) and `.part` files renamed on
  completion, so a restarted step resumes where it stopped.
* `scripts/run_service.sh` runs a step as a transient `systemd --user` service with a memory cap
  (`MemoryMax`) and `OOMScoreAdjust=900`, so an out-of-memory event kills the step, not the session.
  Progress (`i/N`, elapsed and remaining time) goes to `$SWOT_COASTAL_DATA/logs/<unit>.log`.
* Figures and the poster are generated only from `results/tables` and the result grids.

## Extensions (December 2026)

| Module / script | Role |
|---|---|
| `pixc.height_uncertainty`, `uncertainty` (`13_uncertainty.py`) | Per-pixel σ from `dheight_dphase × phase_noise_std` (extra variable in the OPeNDAP subset), σ of the cell median, reliability tables, fit σ_obs² = (aσ)² + b², z-scores, σ-filtering and weighted median. |
| `11_axis1_dem.py` (filtered variant) | Fixed rule for all sites: per pass σ ≤ 0.3 m, per cell the PIXC classifies the emerged surface as water in most passes; removes rocky/land-like cells and layover from nearby slopes. |
| `litto3d` (`07_fetch_litto3d.py`, `15_second_reference.py`) | Open Litto3D packages from the SHOM INSPIRE service (resumable download, MD5 check, 7z extraction of the 1-m DTM, 10-m aggregation, archives deleted); consensus reference where LiDAR HD and Litto3D agree within 0.5 m. |
| `16_temporal.py` | Equal-count period DEMs, null test (random halves), empirical detection threshold, 1-km block bootstrap of the median change. |
| `bathymetry`, `sentinel2.read_reflectance` (`14_sdb.py`) | Stumpf (blue/green) and Caballero–Stumpf (green/red) log-ratio SDB calibrated on SWOT intertidal depths at high tide; benchmark calibration on Litto3D. |
| `33_production.py`, `34_figures_extensions.py`, `35_values_extensions.py` | Measured costs and volumes, figures and LaTeX values of the extensions. |
| `config/sites.yaml` (`brest`) | Second axis-1 site: Brest roadstead, passes 070/169/376/475, REFMAR gauge 3 (Brest). |
