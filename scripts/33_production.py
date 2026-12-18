"""Step 33 - Production figures measured on this study: data volumes, processing times, update frequency.

Reads the progress logs of the long steps (<DATA>/logs/*.log, lines "[label] i/N  x min écoulées") and the
sizes of the stored subsets, and writes results/tables/production_costs.csv and production_summary.json.
All measurements come from this laptop run (4 cores, 7 GB RAM, home internet connection); the scaling
to a coastline uses the explicit assumptions written in the summary.

Usage: python scripts/33_production.py
"""

import json
import re

import pandas as pd
from common import DATA, TABLES

LOGS = {
    # step: (log file, number of threads, output directory relative to DATA or None)
    "PIXC subsetting, Arcachon (OPeNDAP)": ("swot-pixc-arcachon-v2.log", 3, "pixc/arcachon"),
    "PIXC subsetting, Brest (OPeNDAP)": ("swot-pixc-brest3.log", 2, "pixc/brest"),
    "Raster 100 m subsetting, Gironde (OPeNDAP)": ("swot-raster-gironde.log", 2, "raster/gironde"),
    "Sentinel-2 NDWI masks, Arcachon": ("swot-s2-arcachon.log", 3, "s2/arcachon"),
    "Sentinel-2 NDWI masks, Brest": ("swot-s2-brest.log", 3, "s2/brest"),
    "Axis 1 per-pass gridding, Arcachon": ("swot-axis1-passes-v2.log", 1, None),
    "Axis 1 per-pass gridding, Brest": ("swot-axis1-passes-brest.log", 1, None),
    "Axis 2 profiles and validation, Gironde": ("swot-axis2-v2.log", 1, None),
    "Litto3D download and 10-m aggregation, Brest": ("swot-litto3d-brest.log", 1, None),
}
RX = re.compile(r"^\[(?P<label>[^\]]+)\]\s+(?P<i>\d+)/(?P<n>\d+)\s+(?P<min>[\d.]+) min")


def du(path):
    p = DATA / path
    files = [f for f in p.rglob("*") if f.is_file() and not f.name.startswith("_")]
    return sum(f.stat().st_size for f in files), len(files)


rows = []
for step, (log, threads, outdir) in LOGS.items():
    f = DATA / "logs" / log
    if not f.exists():
        continue
    last = None
    for line in f.read_text(errors="ignore").splitlines():
        m = RX.match(line)
        if m:
            last = m
    if last is None:
        continue
    n, minutes = int(last["i"]), float(last["min"])
    row = {"step": step, "items": n, "wall_minutes": minutes, "threads": threads,
           "seconds_per_item": 60 * minutes / max(n, 1)}
    if outdir:
        size, nf = du(outdir)
        row |= {"stored_MB": size / 1e6, "stored_files": nf, "MB_per_item": size / 1e6 / max(nf, 1)}
    rows.append(row)
tab = pd.DataFrame(rows)
tab.to_csv(TABLES / "production_costs.csv", index=False)

# scaling assumptions (stated, not measured)
pixc_full_gb = 0.9           # one PIXC tile (granule) as archived at PO.DAAC, measured in step 2 design
days_per_cycle = 20.86       # SWOT science orbit repeat
pixc = tab[tab["step"].str.startswith("PIXC")]
mb_item = float(pixc["MB_per_item"].mean()) if len(pixc) else float("nan")
# thread-seconds per acquisition of the OPeNDAP subsetting (network-bound, not CPU)
s_item = float((pixc["seconds_per_item"] * pixc["threads"]).mean()) if len(pixc) else float("nan")
grid = tab[tab["step"].str.startswith("Axis 1 per-pass")]
g_item = float(grid["seconds_per_item"].mean()) if len(grid) else float("nan")
acq_per_year_per_tile = 365.25 / days_per_cycle
summary = {
    "pixc_subset_MB_per_acquisition": mb_item,
    "pixc_full_granule_GB": pixc_full_gb,
    "subset_reduction_factor": pixc_full_gb * 1000 / mb_item if mb_item == mb_item else None,
    "pixc_download_thread_seconds_per_acquisition": s_item,
    "pixc_gridding_cpu_seconds_per_acquisition": g_item,
    "acquisitions_per_year_per_tile": acq_per_year_per_tile,
    "per_site_per_year": {
        "n_acquisitions_2_tiles": 2 * acq_per_year_per_tile,
        "subset_volume_GB": 2 * acq_per_year_per_tile * mb_item / 1000,
        "full_granule_volume_GB": 2 * acq_per_year_per_tile * pixc_full_gb,
        "download_thread_hours": 2 * acq_per_year_per_tile * s_item / 3600,
        "gridding_cpu_minutes": 2 * acq_per_year_per_tile * g_item / 60,
    },
}
# scenario (assumption): 30 tidal-flat sites of the French Atlantic and Channel coasts, 2 PIXC tiles each
N_SITES = 30
k = summary["per_site_per_year"]
summary["scenario_30_sites_per_year"] = {key: N_SITES * val for key, val in k.items()}
(TABLES / "production_summary.json").write_text(json.dumps(summary, indent=1, default=float))
print(tab.round(2).to_string(index=False), flush=True)
print(json.dumps(summary, indent=1, default=float), flush=True)
