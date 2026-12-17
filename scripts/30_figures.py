"""Step 30 - Figures of the study, generated only from the result tables and result grids.

Usage: python scripts/30_figures.py [fr|en]
Writes results/figures/*.png (and the poster uses the French versions).
"""

import json
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from common import DATA, FIGS, TABLES, site  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from pyproj import Transformer  # noqa: E402

from swot_coastal import datum, estuary  # noqa: E402
from swot_coastal.gridding import Grid  # noqa: E402

lang = sys.argv[1] if len(sys.argv) > 1 else "fr"
SHORT = {"ROYAN_VIGICRUES": "Royan", "RICHARD": "Richard", "LAMENA": "Lamena", "PAUILLAC_TROMPELOUP": "Pauillac",
         "FORT_MEDOC": "Fort Médoc", "LE_MARQUIS": "Le Marquis"}
FR = lang == "fr"
plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "figure.dpi": 100,
                     "savefig.dpi": 200, "axes.spines.top": False, "axes.spines.right": False})
C_SWOT, C_S2, C_WL, C_REF = "#1f5fae", "#2f855a", "#d4541f", "#333333"


def tr(fr, en):
    return fr if FR else en


def save(fig, name):
    for ax in fig.axes[1:]:
        if ax.get_ylabel() == "y Lambert-93 (km)":
            ax.set_ylabel("")
    fig.savefig(FIGS / f"{name}_{lang}.png", bbox_inches="tight")
    plt.close(fig)
    print("figure", name, flush=True)


def dec(x, n=2):
    s = f"{x:.{n}f}"
    return s.replace(".", ",") if FR else s


# ------------------------------------------------------------------ common axis 1 data
A = site("arcachon")
lo0, la0, lo1, la1 = A["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), A["grid_res_m"])
g50 = g10.coarsen(5)
work = DATA / "work" / "arcachon"
sw = np.load(work / "axis1_swot_arrays.npz")
s2 = np.load(work / "axis1_s2_arrays.npz")
passes = pd.read_csv(TABLES / "axis1_passes_arcachon.csv")
s2sc = pd.read_csv(TABLES / "axis1_s2_scenes_arcachon.csv")
ext10 = [g10.x0 / 1e3, (g10.x0 + g10.nx * g10.res) / 1e3, (g10.y0 - g10.ny * g10.res) / 1e3, g10.y0 / 1e3]
ext50 = [g50.x0 / 1e3, (g50.x0 + g50.nx * g50.res) / 1e3, (g50.y0 - g50.ny * g50.res) / 1e3, g50.y0 / 1e3]
gx, gy = datum.to_lambert93([-1.16355], [44.665])
lag = np.array(A["lagoon_polygon"])
lx, ly = datum.to_lambert93(lag[:, 0], lag[:, 1])
ref10 = s2["ref10"]
dom10 = s2["dom10"]
ref50, dom50 = sw["ref50"], sw["dom50"]
dem50 = sw["dem1"]
VMIN, VMAX = -1.5, 3.0
TER = "terrain"


def mapax(ax, title):
    ax.set_title(title)
    ax.set_xlabel("x Lambert-93 (km)")
    ax.set_ylabel("y Lambert-93 (km)")
    ax.set_aspect("equal")
    ax.plot(np.r_[lx, lx[0]] / 1e3, np.r_[ly, ly[0]] / 1e3, color="k", lw=0.8, ls="--")


# F1 site + tide sampling
fig, axs = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [1.05, 1]})
im = axs[0].imshow(np.where(ref10 < 8, ref10, np.nan), extent=ext10, cmap=TER, vmin=VMIN, vmax=6)
mapax(axs[0], tr("a) Bassin d'Arcachon : MNT LiDAR HD (IGN)", "a) Arcachon Bay: IGN LiDAR HD DTM"))
axs[0].plot(gx[0] / 1e3, gy[0] / 1e3, "r*", ms=16, mec="k", label=tr("marégraphe Eyrac", "Eyrac tide gauge"))
axs[0].legend(loc="lower left")
plt.colorbar(im, ax=axs[0], shrink=0.8, label=tr("altitude (m NGF-IGN69)", "elevation (m NGF-IGN69)"))
ser = pd.read_parquet(DATA / "tide" / "190.parquet")
axs[1].hist(ser["h_ign69"], bins=np.arange(-2.2, 3.8, 0.1), density=True, color="#cccccc",
            label=tr("marée observée 2023-2026 (1 min)", "observed tide 2023-2026 (1 min)"))
for p, c, mk in ((348, "#1f5fae", "v"), (113, "#7a3db8", "^")):
    v = passes[passes["pass"] == p]["tide_ign69"].dropna()
    axs[1].plot(v, np.full(v.size, 0.62 if p == 348 else 0.58), mk, color=c, ms=7, alpha=0.8,
                label=tr(f"SWOT passe {p} ({v.size})", f"SWOT pass {p} ({v.size})"))
u = s2sc[s2sc["used"]]["tide_ign69"]
axs[1].plot(u, np.full(u.size, 0.54), "o", color=C_S2, ms=5, alpha=0.7,
            label=tr(f"Sentinel-2 retenues ({u.size})", f"Sentinel-2 used ({u.size})"))
axs[1].axvline(A["low_tide_max_ign69"], color="k", ls=":", lw=1)
axs[1].text(A["low_tide_max_ign69"] - 0.05, 0.45, tr("seuil marée basse\n(MNT SWOT)", "low-tide threshold\n(SWOT DEM)"),
            fontsize=9, ha="right")
axs[1].set_xlabel(tr("niveau d'eau à Eyrac (m NGF-IGN69)", "water level at Eyrac (m NGF-IGN69)"))
axs[1].set_ylabel(tr("densité", "density"))
axs[1].set_title(tr("b) Échantillonnage de la marée", "b) Tide sampling"))
axs[1].legend(fontsize=9, loc="upper left", ncol=2)
axs[1].set_ylim(0, 0.85)
save(fig, "a1_site_tide")

# F2 one low-tide and one high-tide pass
low = passes[passes["tile"] == "233L"].sort_values("tide_ign69").iloc[0]
high = passes[passes["tile"] == "233L"].sort_values("tide_ign69").iloc[-1]
fig, axs = plt.subplots(1, 2, figsize=(14, 6))
for ax, r, ttl in ((axs[0], low, tr("a) marée basse", "a) low tide")), (axs[1], high, tr("b) marée haute", "b) high tide"))):
    z = np.load(work / "passes" / f"{r['granule']}.npz", allow_pickle=True)
    d = z["h"] - r["tide_ign69"]
    im = ax.imshow(d, extent=ext50, cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 3))
    mapax(ax, f"{ttl} {r['time'][:10]} ({tr('niveau', 'level')} {dec(r['tide_ign69'])} m)")
    plt.colorbar(im, ax=ax, shrink=0.8, label=tr("hauteur SWOT − niveau d'eau (m)", "SWOT height − water level (m)"))
save(fig, "a1_passes_low_high")

# F3 DEM maps
dd = np.where(dom50, dem50 - ref50, np.nan)
fig, axs = plt.subplots(1, 3, figsize=(19, 6))
for ax, arr, ttl in ((axs[0], np.where(dom50, dem50, np.nan), tr("a) SWOT, hauteurs directes (50 m)", "a) SWOT direct heights (50 m)")),
                     (axs[1], np.where(dom50, ref50, np.nan), tr("b) LiDAR HD (moyenne 50 m)", "b) LiDAR HD (50 m mean)"))):
    im = ax.imshow(arr, extent=ext50, cmap=TER, vmin=VMIN, vmax=VMAX)
    mapax(ax, ttl)
    plt.colorbar(im, ax=ax, shrink=0.75, label="m NGF-IGN69")
im = axs[2].imshow(dd, extent=ext50, cmap="RdBu_r", vmin=-1, vmax=1)
mapax(axs[2], tr("c) écart SWOT − LiDAR", "c) SWOT − LiDAR difference"))
plt.colorbar(im, ax=axs[2], shrink=0.75, label="m")
for ax in axs:
    ax.set_xlim(366, 385)
    ax.set_ylim(6398, 6418.5)
save(fig, "a1_dem_maps")

# F4 scatter + error budget
v1 = json.loads((TABLES / "axis1_swot_summary_arcachon.json").read_text())["validation"]["swot_direct_min1pass"]
fig, axs = plt.subplots(1, 3, figsize=(18, 5.5))
m = dom50 & np.isfinite(dem50)
hb = axs[0].hexbin(ref50[m], dem50[m], gridsize=70, extent=(-1, 3, -1.5, 3.5), cmap="Blues", mincnt=1, bins="log")
axs[0].plot([-1, 3], [-1, 3], "k--", lw=1)
axs[0].set_xlabel(tr("LiDAR HD (m)", "LiDAR HD (m)"))
axs[0].set_ylabel(tr("SWOT (m)", "SWOT (m)"))
axs[0].set_title(tr("a) SWOT direct vs LiDAR (50 m)", "a) SWOT direct vs LiDAR (50 m)"))
axs[0].text(-0.9, 3.0, f"n = {v1['n']}\n{tr('médiane', 'median')} = {dec(v1['median'])} m\nNMAD = {dec(v1['nmad'])} m\n"
            f"RMSE = {dec(v1['rmse'])} m\nr = {dec(v1['r'])}", va="top", fontsize=10)
eb = pd.read_csv(TABLES / "axis1_swot_error_vs_elevation_arcachon.csv")
c = (eb["lo"] + eb["hi"]) / 2
axs[1].errorbar(c, eb["median"], yerr=eb["nmad"], fmt="o-", color=C_SWOT, capsize=4, label="SWOT")
for lab, col, f_ in ((tr("S2 ligne d'eau", "S2 waterline"), C_WL, "axis1_s2_waterline_gauge_error_vs_elevation_arcachon.csv"),
                     (tr("S2 fréquence calibrée SWOT", "S2 frequency, SWOT-calibrated"), C_S2,
                      "axis1_s2_frequency_swot_calibrated_error_vs_elevation_arcachon.csv")):
    e = pd.read_csv(TABLES / f_)
    axs[1].errorbar((e["lo"] + e["hi"]) / 2 + (0.05 if col == C_WL else 0.1), e["median"], yerr=e["nmad"],
                    fmt="s-", color=col, capsize=4, label=lab)
axs[1].axhline(0, color="k", lw=0.8)
axs[1].set_xlabel(tr("altitude LiDAR (m)", "LiDAR elevation (m)"))
axs[1].set_ylabel(tr("écart médian ± NMAD (m)", "median difference ± NMAD (m)"))
axs[1].set_title(tr("b) Erreur selon l'altitude", "b) Error vs elevation"))
axs[1].legend(fontsize=9)
ct = pd.read_csv(TABLES / "axis1_swot_error_vs_crosstrack_arcachon.csv")
ct = ct[ct["n"] >= 200]
axs[2].errorbar((ct["lo"] + ct["hi"]) / 2, ct["median"], yerr=ct["nmad"], fmt="o-", color=C_SWOT, capsize=4)
axs[2].axhline(0, color="k", lw=0.8)
axs[2].set_xlabel(tr("distance à la trace au sol (km)", "cross-track distance (km)"))
axs[2].set_ylabel(tr("écart médian ± NMAD (m)", "median difference ± NMAD (m)"))
axs[2].set_title(tr("c) Erreur par passage selon la géométrie", "c) Per-pass error vs geometry"))
save(fig, "a1_scatter_errors")

# F5 Sentinel-2 DEMs + calibration
fig, axs = plt.subplots(1, 3, figsize=(19, 6))
for ax, arr, ttl in ((axs[0], np.where(dom10, s2["z_wl"], np.nan), tr("a) S2 ligne d'eau + marégraphe (10 m)", "a) S2 waterline + tide gauge (10 m)")),
                     (axs[1], np.where(dom10, s2["z_cal"], np.nan), tr("b) S2 fréquence calibrée par SWOT (10 m)", "b) S2 frequency calibrated by SWOT (10 m)"))):
    im = ax.imshow(arr, extent=ext10, cmap=TER, vmin=VMIN, vmax=VMAX)
    mapax(ax, ttl)
    ax.set_xlim(366, 385)
    ax.set_ylim(6398, 6418.5)
    plt.colorbar(im, ax=ax, shrink=0.75, label="m NGF-IGN69")
cal = pd.read_csv(TABLES / "axis1_s2_frequency_calibration_arcachon.csv")
fq = s2["freq"]
F50 = np.full(g50.shape, np.nan)
from swot_coastal.gridding import block_reduce  # noqa: E402

F50 = block_reduce(fq, 5, np.nanmean, 0.8)[: g50.ny, : g50.nx]
tm = np.isfinite(F50) & np.isfinite(dem50) & dom50
axs[2].hexbin(F50[tm], dem50[tm], gridsize=50, cmap="Greens", mincnt=1, bins="log", extent=(0, 1, -1.5, 3))
axs[2].plot(cal["freq"], cal["z_swot_calibrated"], color="k", lw=2.2, label=tr("régression isotone", "isotonic fit"))
fr10 = fq[dom10 & np.isfinite(fq)]
r10 = ref10[dom10 & np.isfinite(fq)]
bins = np.linspace(0, 1, 21)
idx = np.digitize(fr10, bins)
med = [np.median(r10[idx == k]) if (idx == k).sum() > 50 else np.nan for k in range(1, len(bins))]
axs[2].plot((bins[:-1] + bins[1:]) / 2, med, "o", color=C_REF, label=tr("LiDAR (médiane, contrôle)", "LiDAR (median, check)"))
axs[2].set_xlabel(tr("fréquence d'immersion Sentinel-2", "Sentinel-2 inundation frequency"))
axs[2].set_ylabel(tr("altitude (m NGF-IGN69)", "elevation (m NGF-IGN69)"))
axs[2].set_title(tr("c) Fréquence → altitude apprise sur SWOT", "c) Frequency → elevation learnt on SWOT"))
axs[2].legend(fontsize=9)
save(fig, "a1_s2_dems")

# F6 transect
p0, p1 = (371370.0, 6412160.0), (379370.0, 6405160.0)
n = 400
tx = np.linspace(p0[0], p1[0], n)
ty = np.linspace(p0[1], p1[1], n)
dist = np.hypot(tx - tx[0], ty - ty[0]) / 1e3


def sample(arr, g):
    r, c = g.index(tx, ty)
    out = np.full(n, np.nan)
    ok = r >= 0
    out[ok] = arr[r[ok], c[ok]]
    return out


fig, ax = plt.subplots(figsize=(13, 4.8))
ax.plot(dist, sample(ref10, g10), color=C_REF, lw=2, label="LiDAR HD (10 m)")
ax.plot(dist, sample(dem50, g50), color=C_SWOT, lw=1.6, label=tr("SWOT hauteurs directes (50 m)", "SWOT direct heights (50 m)"))
ax.plot(dist, sample(s2["z_wl"], g10), color=C_WL, lw=1, alpha=0.8, label=tr("S2 ligne d'eau (10 m)", "S2 waterline (10 m)"))
ax.plot(dist, sample(s2["z_cal"], g10), color=C_S2, lw=1, alpha=0.8, label=tr("S2 calibrée SWOT (10 m)", "S2 SWOT-calibrated (10 m)"))
ax.set_xlabel(tr("distance le long du profil (km)", "distance along the transect (km)"))
ax.set_ylabel("m NGF-IGN69")
ax.set_ylim(-2.5, 3.5)
ax.set_title(tr("Profil à travers les estrans de l'est du Bassin", "Transect across the eastern tidal flats"))
ax.legend(ncol=2, fontsize=9)
save(fig, "a1_transect")

# F7 methods summary
v_sw = json.loads((TABLES / "axis1_swot_summary_arcachon.json").read_text())["validation"]
v_s2 = json.loads((TABLES / "axis1_s2_summary_arcachon.json").read_text())["validation"]
rows = [(tr("SWOT direct\n50 m", "SWOT direct\n50 m"), v_sw["swot_direct_min1pass"]),
        (tr("S2 ligne d'eau\n10 m", "S2 waterline\n10 m"), v_s2["s2_waterline_gauge"]),
        (tr("S2 calibrée SWOT\n10 m", "S2 SWOT-calib.\n10 m"), v_s2["s2_frequency_swot_calibrated"]),
        (tr("S2 ligne d'eau\n50 m", "S2 waterline\n50 m"), v_s2["s2_waterline_gauge_at50m"]),
        (tr("S2 calibrée SWOT\n50 m", "S2 SWOT-calib.\n50 m"), v_s2["s2_frequency_swot_calibrated_at50m"])]
fig, ax = plt.subplots(figsize=(12, 4.8))
xx = np.arange(len(rows))
w = 0.26
for k, (key, lab, col) in enumerate((("median", tr("écart médian", "median difference"), "#888888"),
                                     ("nmad", "NMAD", C_SWOT), ("rmse", "RMSE", C_WL))):
    vals = [r[1][key] for r in rows]
    ax.bar(xx + (k - 1) * w, vals, w, color=col, label=lab)
    for xi, v in zip(xx, vals):
        ax.text(xi + (k - 1) * w, v + (0.02 if v >= 0 else -0.06), dec(v), ha="center", fontsize=8.5)
ax.set_xticks(xx, [r[0] for r in rows])
ax.axhline(0, color="k", lw=0.8)
ax.set_ylabel("m")
ax.set_title(tr("Validation contre le LiDAR HD (lagune, -1 à +2,9 m)", "Validation against LiDAR HD (lagoon, -1 to +2.9 m)"))
ax.legend()
save(fig, "a1_methods")

# ------------------------------------------------------------------ axis 2
G = site("gironde")
prof = pd.read_csv(TABLES / "axis2_profiles.csv", parse_dates=["time"])
val = pd.read_csv(TABLES / "axis2_gauge_matchups.csv", parse_dates=["time"])
slopes = pd.read_csv(TABLES / "axis2_slopes.csv", parse_dates=["time"])
gauges = pd.read_csv(TABLES / "axis2_gauges_along_channel.csv")
pg = pd.read_csv(TABLES / "axis2_validation_per_gauge.csv")
line = estuary.centerline(G["centerline"])
lxy = np.array(line.coords)

# F8 map of one pass
best = prof.groupby("granule")["n"].sum().sort_values().index[-1]
dfp = pd.concat([pd.read_parquet(DATA / "raster" / "gironde" / f"{g_}.parquet") for g_ in best.split(";")
                 if (DATA / "raster" / "gironde" / f"{g_}.parquet").exists()], ignore_index=True)
trn = Transformer.from_crs(G["epsg_utm"], 2154, always_xy=True)
X, Y = trn.transform(dfp["x"].to_numpy(), dfp["y"].to_numpy())
raf = datum.GeoidGrid(DATA / "ref" / "datum" / "fr_ign_RAF20.tif")
H = dfp["wse"] + dfp["geoid"] - raf(dfp["longitude"].to_numpy(), dfp["latitude"].to_numpy())
sx_, nx_ = estuary.along_channel(line, X, Y)
ok = ((dfp["wse_qual"] <= 1) & (dfp["water_frac"] >= 0.5) & (nx_ <= G["max_distance_to_axis_m"])
      & (sx_ <= G["reach_km"][1] * 1000)).to_numpy()
fig, axs = plt.subplots(1, 2, figsize=(15, 7.5), gridspec_kw={"width_ratios": [1, 1.25]})
sc = axs[0].scatter(X[ok] / 1e3, Y[ok] / 1e3, c=H[ok], s=1.2, cmap="viridis",
                    vmin=np.nanpercentile(H[ok], 2), vmax=np.nanpercentile(H[ok], 98))
axs[0].plot(lxy[:, 0] / 1e3, lxy[:, 1] / 1e3, "k-", lw=1)
gxx, gyy = datum.to_lambert93(gauges["lon"].to_numpy(), gauges["lat"].to_numpy())
axs[0].plot(gxx / 1e3, gyy / 1e3, "r^", ms=8, mec="k")
for nm_, a_, b_ in zip(gauges["name"], gxx, gyy):
    axs[0].text(a_ / 1e3 + 1.5, b_ / 1e3, SHORT.get(nm_, nm_), fontsize=9, weight="bold")
axs[0].set_aspect("equal")
axs[0].set_xlabel("x Lambert-93 (km)")
axs[0].set_ylabel("y Lambert-93 (km)")
t0 = prof[prof["granule"] == best]["time"].iloc[0]
axs[0].set_title(tr(f"a) SWOT Raster 100 m, {t0:%d/%m/%Y %H:%M} UTC", f"a) SWOT Raster 100 m, {t0:%Y-%m-%d %H:%M} UTC"))
plt.colorbar(sc, ax=axs[0], shrink=0.7, label=tr("surface de l'eau (m NGF-IGN69)", "water surface (m NGF-IGN69)"))
# hovmoller: profiles sorted by Richard level
sl = slopes.dropna(subset=["level_richard"]).sort_values("level_richard")
order = sl["granule"].tolist()
sk = np.arange(1, G["reach_km"][1] + 1, 2.0)
M = np.full((len(order), sk.size), np.nan)
for i, gname in enumerate(order):
    p_ = prof[prof["granule"] == gname]
    j = np.searchsorted(sk, p_["s_km"].to_numpy())
    j = np.clip(j, 0, sk.size - 1)
    M[i, j] = p_["h_median"].to_numpy()
im = axs[1].imshow(M, aspect="auto", cmap="viridis", origin="lower", vmin=-2.5, vmax=3.5,
                   extent=[sk[0] - 1, sk[-1] + 1, -0.5, len(order) - 0.5], interpolation="nearest")
for s_g, nm_ in zip(gauges["s_km"], gauges["name"]):
    axs[1].axvline(s_g, color="w", lw=0.6, ls=":")
axs[1].set_xlabel(tr("distance depuis l'embouchure (km)", "distance from the mouth (km)"))
axs[1].set_ylabel(tr("acquisitions classées par niveau à Richard", "acquisitions sorted by level at Richard"))
axs[1].set_title(tr("b) Répartition spatio-temporelle des niveaux (profils 2 km)", "b) Space-time distribution of levels (2-km profiles)"))
plt.colorbar(im, ax=axs[1], label="m NGF-IGN69")
save(fig, "a2_map_hovmoller")

# F9 profiles with gauges
fig, ax = plt.subplots(figsize=(13, 6))
sel = sl.iloc[np.linspace(0, len(sl) - 1, 7).astype(int)]
cmap = plt.get_cmap("coolwarm")
for k, r in enumerate(sel.itertuples()):
    p_ = prof[prof["granule"] == r.granule]
    col = cmap(k / (len(sel) - 1))
    lab = f"{r.time:%d/%m/%y %Hh%M} ({tr('montant', 'rising') if r.rising_richard else tr('descendant', 'falling')})"
    ax.fill_between(p_["s_km"], p_["h_median"] - p_["h_nmad"], p_["h_median"] + p_["h_nmad"], color=col, alpha=0.2)
    ax.plot(p_["s_km"], p_["h_median"], "-", color=col, lw=1.8, label=lab)
    v_ = val[val["granule"] == r.granule]
    ax.plot(v_["s_km"], v_["h_gauge"], "D", color=col, mec="k", ms=8)
for s_g, nm_ in zip(gauges["s_km"], gauges["name"]):
    ax.text(s_g, 4.3, SHORT.get(nm_, nm_), rotation=90, fontsize=9, ha="center", va="top")
ax.set_ylim(-3, 4.5)
ax.set_xlabel(tr("distance depuis l'embouchure (km)", "distance from the mouth (km)"))
ax.set_ylabel("m NGF-IGN69")
ax.set_title(tr("Profils SWOT (médiane ± NMAD) et marégraphes au même instant (losanges)",
                "SWOT profiles (median ± NMAD) and tide gauges at the same time (diamonds)"))
ax.legend(fontsize=8.5, ncol=2, loc="lower left")
save(fig, "a2_profiles")

# F10 validation + slopes
fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
for (sid, nm_), v_ in val.groupby(["station", "name"]):
    axs[0].plot(v_["h_gauge"], v_["h_swot"], "o", ms=5, alpha=0.8,
                label=SHORT.get(nm_, nm_))
axs[0].plot([-3, 5], [-3, 5], "k--", lw=1)
axs[0].set_xlim(-3, 5)
axs[0].set_ylim(-3, 5)
axs[0].set_xlabel(tr("marégraphe (m NGF-IGN69)", "tide gauge (m NGF-IGN69)"))
axs[0].set_ylabel(tr("SWOT, rayon 3 km (m)", "SWOT, 3-km radius (m)"))
al = pg[pg["station"] == "all"].iloc[0]
axs[0].set_title(tr("a) SWOT vs marégraphes", "a) SWOT vs tide gauges"))
axs[0].text(-2.8, 4.7, f"n = {int(al['n'])}\n{tr('médiane', 'median')} = {dec(al['median'])} m\nNMAD = {dec(al['nmad'])} m\n"
            f"RMSE = {dec(al['rmse'])} m\nr = {dec(al['r'], 3)}", va="top", fontsize=10)
axs[0].legend(fontsize=8, loc="lower right")
pgs = pg[pg["station"] != "all"].sort_values("s_km")
axs[1].errorbar(pgs["s_km"], pgs["median"], yerr=pgs["nmad"], fmt="o", color=C_SWOT, capsize=4)
for r in pgs.itertuples():
    axs[1].text(r.s_km, r.median + r.nmad + 0.02, f"{SHORT.get(r.name, r.name)}\n(n={r.n})",
                ha="center", fontsize=8)
axs[1].axhline(0, color="k", lw=0.8)
axs[1].set_ylim(-0.3, 0.3)
axs[1].set_xlabel(tr("distance depuis l'embouchure (km)", "distance from the mouth (km)"))
axs[1].set_ylabel(tr("SWOT − marégraphe : médiane ± NMAD (m)", "SWOT − gauge: median ± NMAD (m)"))
axs[1].set_title(tr("b) Écart par marégraphe", "b) Difference per gauge"))
ok = slopes.dropna(subset=["swot_slope_gauge_span_cm_per_km", "gauge_slope_cm_per_km"])
cc = np.where(ok["rising_richard"] == True, "#d4541f", "#1f5fae")  # noqa: E712
axs[2].scatter(ok["gauge_slope_cm_per_km"], ok["swot_slope_gauge_span_cm_per_km"], c=cc, s=30, alpha=0.85)
lim = np.nanpercentile(np.abs(ok[["gauge_slope_cm_per_km", "swot_slope_gauge_span_cm_per_km"]].to_numpy()), 98) * 1.1
axs[2].plot([-lim, lim], [-lim, lim], "k--", lw=1)
axs[2].set_xlim(-lim, lim)
axs[2].set_ylim(-lim, lim)
axs[2].set_xlabel(tr("pente entre marégraphes (cm/km)", "slope between gauges (cm/km)"))
axs[2].set_ylabel(tr("pente SWOT (cm/km)", "SWOT slope (cm/km)"))
axs[2].set_title(tr("c) Pente de la surface (rouge : montant, bleu : descendant)",
                    "c) Surface slope (red: rising, blue: falling)"))
save(fig, "a2_validation_slopes")
print("done", flush=True)
