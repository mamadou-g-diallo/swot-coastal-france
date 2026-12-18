<h1 align="center">swot-coastal</h1>

<p align="center">
  <strong>SWOT KaRIn high-rate data on French coasts: tidal-flat topography and estuarine water levels</strong>
</p>

<p align="center">
  <a href="https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml"><img src="https://github.com/mamadou-g-diallo/swot-coastal-france/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-Apache--2.0-blue" alt="License"></a>
  <img src="https://img.shields.io/badge/version-0.2.0-informational" alt="Version">
  <img src="https://img.shields.io/badge/python-3.11%20%7C%203.12-informational" alt="Python">
</p>

<p align="center">
  <a href="doc/index.md">Documentation</a> ·
  <a href="doc/install.md">Install</a> ·
  <a href="#quick-look">Quick look</a> ·
  <a href="CONTRIBUTING.md">Contributing</a>
</p>

swot-coastal is a Python package and a set of numbered processing steps that test, on real data, two
coastal uses of the SWOT mission (NASA–CNES). The first is the topography of tidal flats: at low tide
the exposed mud stays wet and bright in Ka band, and the interferometric height of the PIXC product is
the ground elevation. The second is the water surface of an estuary, which the 100-m Raster product
gives along its whole length at once, where tide gauges only sample a few points.

The study sites are Arcachon Bay and the Brest roadstead for the tidal flats, and the Gironde estuary
for water levels. Results are validated against independent references: the IGN LiDAR HD DTM, the
SHOM/IGN Litto3D topo-bathymetric survey and six REFMAR tide gauges. Sentinel-2 is used in two ways,
as a 10-m waterline DEM calibrated by SWOT without any tide gauge, and as a bathymetry whose
calibration depths come from SWOT alone.

The work was done as a feasibility study for an internship on SWOT in coastal environments. It aims at
a clear statement of what works, with numbers and their limits, rather than at a finished product.
Data access goes through server-side subsetting (OPeNDAP), every long step is resumable, and every
number of the report and the poster is generated from the result tables.

Quick look
----------

List the configured sites, then print the validation statistics of a processed site from
`results/tables` (no heavy data needed):

```console
$ swot-coastal sites
site       axis  bbox (lon/lat)                     description
arcachon      1  -1.28 44.58 -0.99 44.78            Arcachon Bay (Bassin d'Arcachon)
brest         1  -4.60 48.26 -4.15 48.45            Rade de Brest (Brittany)
gironde       2  -1.12 44.84 -0.50 45.66            Gironde estuary and tidal Garonne
$ swot-coastal summary arcachon
arcachon: 112 PIXC passes, 35 at low tide (<= +0.0 m NGF-IGN69), 46763 validation cells of 50 m
product                          reference           n  median   NMAD   RMSE  cover
SWOT direct, 50 m                LiDAR HD        45810   -0.09   0.15   0.53  98.0%
SWOT filtered, 50 m              LiDAR HD        38394   -0.09   0.13   0.28  82.1%
S2 waterline + gauge, 10 m       LiDAR HD       955654   -0.10   0.16   0.47  82.7%
S2 frequency (SWOT cal.), 10 m   LiDAR HD      1005209   -0.06   0.17   0.43  87.0%
$ swot-coastal summary gironde
gironde: 198 Raster acquisitions, 768 gauge match-ups
product                          reference           n  median   NMAD   RMSE  cover
water level, 100 m Raster        tide gauges       768   -0.04   0.06   0.12
surface slope (cm/km)            gauge slopes      145   -0.02   0.18   0.21
```

Run a processing step as a memory-capped user service and follow its progress (the log is in French):

```console
$ export SWOT_COASTAL_DATA=/data/swot_coastal
$ scripts/run_service.sh swot-pixc-brest scripts/02_fetch_pixc.py brest --workers 2
started swot-pixc-brest ; log: /data/swot_coastal/logs/swot-pixc-brest.log
$ tail -n 2 /data/swot_coastal/logs/swot-pixc-brest.log
[PIXC brest] 201/202   83.4 min écoulées, ~  0.4 min restantes  SWOT_L2_HR_PIXC_060_169_...
[PIXC brest] 202/202   83.9 min écoulées, ~  0.0 min restantes  SWOT_L2_HR_PIXC_060_169_...
```

The full sequence of steps is described in [doc/reproduce.md](doc/reproduce.md).

Results
-------

Period July 2023 – December 2026. Errors are SWOT (or Sentinel-2) minus the reference; NMAD is the
robust spread (1.4826 × median absolute deviation).

On the open mudflats of Arcachon, the direct SWOT DEM at 50 m has a median error of −0.09 m, an NMAD
of 0.15 m (0.11 m on flat mudflats) and an RMSE of 0.53 m driven by channel banks, dykes and salt
marshes. Filtering on the predicted uncertainty and on the PIXC classification brings the RMSE to
0.28 m over 82 % of the flats. In the Brest roadstead, a ria, layover from the steep banks degrades the
raw DEM (RMSE 3.27 m); flat mudflats stay at an NMAD of 0.09 m against the cells where LiDAR HD and
Litto3D agree, and the filtered DEM reaches an RMSE of 1.02 m over half of the flats. On the Gironde,
water levels agree with six gauges within 0.06 m (NMAD) and surface slopes with r = 0.993 and an error
of 0.18 cm/km.

The per-pixel SWOT uncertainty ranks the errors well but misses a floor of 0.35 m (PIXC) and 5 cm
(Raster) that does not average out. No morphological change above 0.34 m per 50-m cell is detected
between 2023 and 2026. At Arcachon, a Sentinel-2 bathymetry calibrated on SWOT tidal-flat depths is as
good as one calibrated on Litto3D (NMAD 0.25 m at 1–2 m depth) and saturates beyond 2–3 m in this
turbid water.

Both applications are judged feasible on open flats and estuaries, and only partly in rias. The report
([French](report/rapport_fr.pdf), [English](report/report_en.pdf)) gives the methods, the error budget
and the limits; the [A0 poster](poster/poster_swot_fr.pdf) summarises them.

Requirements
------------

 * Python 3.11 or 3.12 and the dependencies declared in `pyproject.toml`
 * A NASA Earthdata account in `~/.netrc` for the SWOT steps
 * Optional: `7z` (Litto3D), `lualatex` (report, poster), `systemd --user` (long runs)

Repository layout
-----------------

    src/swot_coastal/   package: access, quality, corrections, datum, tides, gridding,
                        intertidal, estuary, uncertainty, litto3d, bathymetry, stats, cli
    scripts/            numbered processing steps (01-35) and diagnostics/
    config/sites.yaml   sites, passes, tide gauges, validation domains
    tests/              unit tests (pytest), no network or data needed
    results/            tables and figures produced by the steps
    doc/                installation, data access, reproduction, architecture, methods
    report/, poster/    LaTeX sources and PDFs

Citation
--------

If you use this code or its results, please cite it with the metadata in [CITATION.cff](CITATION.cff).
The methods build on Fu et al. (2024, GRL), Salameh et al. (2024, RSE), Sun et al. (2025, GRL),
Mason et al. (1995, GRL), Stumpf et al. (2003, L&O) and Caballero & Stumpf (2020, Remote Sensing);
see [doc/methods.md](doc/methods.md).

The sibling studies [nisar-s1-forest-france](https://github.com/mamadou-g-diallo/nisar-s1-forest-france)
and [nisar-s1-mangroves-senegal](https://github.com/mamadou-g-diallo/nisar-s1-mangroves-senegal) use
the `nisar_s1` package.

License
-------

swot-coastal is distributed under the Apache License 2.0; see `LICENSE` and `NOTICE`. The input data
keep their own licences, listed in [doc/data.md](doc/data.md).

Acknowledgements
----------------

SWOT data are provided by NASA and CNES through PO.DAAC; tide-gauge data by SHOM and its REFMAR
partners; LiDAR HD and RAF20 by IGN; Litto3D by SHOM and IGN; Sentinel-2 by the Copernicus programme.
Code development was assisted by an AI coding tool; scientific choices, site selection and validation
were reviewed by the author.
