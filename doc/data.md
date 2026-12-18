Data and access
===============

All inputs are open. Nothing heavy is stored in Git: the repository keeps the configuration, the code,
the result tables (`results/tables`) and the figures. Raw subsets and grids live under
`$SWOT_COASTAL_DATA`.

| Product | Provider and access | Used for | Licence |
|---|---|---|---|
| SWOT L2 HR PIXC, version D | NASA/CNES, PO.DAAC; CMR search with `earthaccess`, server-side subsetting with OPeNDAP Hyrax | tidal-flat heights (Arcachon, Brest) | NASA open data |
| SWOT L2 HR Raster 100 m, version D | same | estuary water levels (Gironde) | NASA open data |
| REFMAR tide gauges | SHOM, `services.data.shom.fr/maregraphie` API, 1-min real-time source | water level at each pass | Licence Ouverte |
| LiDAR HD DTM | IGN Géoplateforme, WMS-R raw elevation (`image/x-bil;bits=32`) | reference DTM | Licence Ouverte 2.0 |
| RAF20 grid | IGN | ellipsoid to NGF-IGN69 | Licence Ouverte 2.0 |
| Litto3D Nouvelle-Aquitaine 2020–2022, Finistère 2014 | SHOM/IGN, INSPIRE download service (`prepackageGroup`, 7z packages of 5 km) | second reference, bathymetry | Licence Ouverte 2.0 |
| Sentinel-2 L2A Collection 1 | ESA/Copernicus, Element 84 Earth Search STAC, public COGs | water masks, reflectances | Copernicus open licence |

Notes on access
---------------

The PO.DAAC download endpoint returned HTTP 502 during the study (December 2026). The subsetting is
done through OPeNDAP instead: a strided read of latitude/longitude locates the index range of the
site, then only the needed variables are requested over that range. One PIXC acquisition then weighs
about 50 MB instead of 0.9 GB. The Earthdata login server also showed intermittent TLS errors; every
request is retried and each step keeps a JSON state so that a rerun only fetches what is missing.

The SHOM WMS-R service lists a raw-value format for Litto3D but returns rendered colour images: it
cannot be used for elevations. The INSPIRE download service gives the 1-m DTMs; `swot_coastal.litto3d`
selects the packages that intersect the site polygon, checks the published MD5, extracts only the
1-m DTM and aggregates it to 10 m.

Layout of `$SWOT_COASTAL_DATA`
------------------------------

    pixc/<site>/<granule>.parquet       PIXC subsets (points, selected variables)
    raster/<site>/<granule>.parquet     Raster subsets (valid water pixels)
    s2/<site>/<item>.npz                Sentinel-2 NDWI masks on the 10-m grid
    tide/<station>.parquet              cleaned gauge series in NGF-IGN69
    reference/<site>/ref_*_10m_*.tif    LiDAR HD and Litto3D at 10 m (mean, std)
    ref/datum/fr_ign_RAF20.tif          RAF20 grid
    work/<site>/                        per-pass grids, DEMs, arrays used by the figures
    logs/                               progress logs and step states
