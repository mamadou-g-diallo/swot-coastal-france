"""Step 34 - Figures of the extensions (Brest site, uncertainties, Litto3D, time series, Sentinel-2 bathymetry).

Generated only from the result tables and result grids of steps 11-16 and 33.
Usage: python scripts/34_figures_extensions.py [fr|en]
"""

import json
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from common import DATA, FIGS, TABLES, site  # noqa: E402

from swot_coastal import datum  # noqa: E402
from swot_coastal.gridding import Grid  # noqa: E402

lang = sys.argv[1] if len(sys.argv) > 1 else "fr"
FR = lang == "fr"
plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "figure.dpi": 100,
                     "savefig.dpi": 200, "axes.spines.top": False, "axes.spines.right": False})
C_ARC, C_BRE, C_GIR, C_REF, C_ALT = "#1f5fae", "#c2410c", "#2f855a", "#333333", "#7c3aed"
TER = plt.get_cmap("terrain")


def tr(fr, en):
    return fr if FR else en


def dec(x, n=2):
    s_ = f"{x:.{n}f}"
    return s_.replace(".", ",") if FR else s_


def save(fig, name):
    fig.savefig(FIGS / f"{name}_{lang}.png", bbox_inches="tight")
    plt.close(fig)
    print("figure", name, flush=True)


def grid50(name):
    s = site(name)
    lo0, la0, lo1, la1 = s["bbox"]
    x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
    g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
    return g10, g10.coarsen(int(s["swot_res_m"] / s["grid_res_m"]))


def extent(g):
    return (g.x0 / 1000, (g.x0 + g.nx * g.res) / 1000, (g.y0 - g.ny * g.res) / 1000, g.y0 / 1000)


def mapax(ax, ttl):
    ax.set_title(ttl)
    ax.set_xlabel("x Lambert-93 (km)")
    ax.set_ylabel("y Lambert-93 (km)")
    ax.set_aspect("equal")


def crop(ax, arr, g, pad=1.0):
    ok = np.argwhere(np.isfinite(arr))
    if ok.size == 0:
        return
    (r0, c0), (r1, c1) = ok.min(0), ok.max(0)
    ax.set_xlim((g.x0 + c0 * g.res) / 1000 - pad, (g.x0 + (c1 + 1) * g.res) / 1000 + pad)
    ax.set_ylim((g.y0 - (r1 + 1) * g.res) / 1000 - pad, (g.y0 - r0 * g.res) / 1000 + pad)


def exists(*paths):
    return all(p.exists() for p in paths)


# ---------------------------------------------------------------- E1 Brest DEM maps + site comparison
wb = DATA / "work" / "brest"
if exists(wb / "axis1_swot_arrays.npz", TABLES / "axis1_swot_summary_brest.json"):
    _, g50 = grid50("brest")
    z = np.load(wb / "axis1_swot_arrays.npz")
    dem, ref, dom = z["dem1"], z["ref50"], z["dom50"]
    vb = json.loads((TABLES / "axis1_swot_summary_brest.json").read_text())["validation"]["swot_direct_min1pass"]
    va = json.loads((TABLES / "axis1_swot_summary_arcachon.json").read_text())["validation"]["swot_direct_min1pass"]
    rng_b = site("brest")["intertidal_range_ign69"]
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.8))
    ext = extent(g50)
    for ax, arr, ttl in ((axs[0], np.where(dom, dem, np.nan), tr("a) SWOT, hauteurs directes (50 m)", "a) SWOT direct heights (50 m)")),
                         (axs[1], np.where(dom, ref, np.nan), tr("b) LiDAR HD (moyenne 50 m)", "b) LiDAR HD (50 m mean)"))):
        im = ax.imshow(arr, extent=ext, cmap=TER, vmin=rng_b[0] - 0.5, vmax=rng_b[1])
        mapax(ax, ttl)
        crop(ax, np.where(dom, ref, np.nan), g50)
        plt.colorbar(im, ax=ax, shrink=0.75, label="m NGF-IGN69")
    im = axs[2].imshow(np.where(dom, dem - ref, np.nan), extent=ext, cmap="RdBu_r", vmin=-1, vmax=1)
    mapax(axs[2], tr("c) écart SWOT − LiDAR", "c) SWOT − LiDAR difference"))
    crop(axs[2], np.where(dom, ref, np.nan), g50)
    plt.colorbar(im, ax=axs[2], shrink=0.75, label="m")
    for ax in axs[1:]:
        ax.set_ylabel("")
    save(fig, "e1_brest_dem_maps")

    # site comparison: error vs elevation normalised by the tidal range + summary bars
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8))
    for nm, col, lab in (("arcachon", C_ARC, "Arcachon"), ("brest", C_BRE, tr("Rade de Brest", "Brest roadstead"))):
        eb = pd.read_csv(TABLES / f"axis1_swot_error_vs_elevation_{nm}.csv")
        r_ = site(nm)["intertidal_range_ign69"]
        xc = ((eb["lo"] + eb["hi"]) / 2 - r_[0]) / (r_[1] - r_[0])
        ok = eb["n"] >= 30
        axs[0].errorbar(xc[ok], eb["median"][ok], yerr=eb["nmad"][ok], fmt="o-", color=col, capsize=3, label=lab)
    axs[0].axhline(0, color="k", lw=0.8)
    axs[0].set_xlabel(tr("position dans le marnage (0 = PBMA, 1 = PHMA)", "position in the tidal range (0 = LAT, 1 = HAT)"))
    axs[0].set_ylabel(tr("SWOT − LiDAR : médiane ± NMAD (m)", "SWOT − LiDAR: median ± NMAD (m)"))
    axs[0].set_title(tr("a) Erreur selon l'altitude", "a) Error versus elevation"))
    axs[0].legend()
    keys = ["median", "nmad", "rmse"]
    xx = np.arange(len(keys))
    axs[1].bar(xx - 0.2, [va[k] for k in keys], 0.4, color=C_ARC, label="Arcachon")
    axs[1].bar(xx + 0.2, [vb[k] for k in keys], 0.4, color=C_BRE, label=tr("Rade de Brest", "Brest roadstead"))
    for i, k in enumerate(keys):
        axs[1].text(i - 0.2, va[k] + 0.01 * np.sign(va[k] or 1), dec(va[k]), ha="center", va="bottom" if va[k] >= 0 else "top", fontsize=9)
        axs[1].text(i + 0.2, vb[k] + 0.01 * np.sign(vb[k] or 1), dec(vb[k]), ha="center", va="bottom" if vb[k] >= 0 else "top", fontsize=9)
    axs[1].axhline(0, color="k", lw=0.8)
    axs[1].set_xticks(xx, [tr("médiane", "median"), "NMAD", "RMSE"])
    axs[1].set_ylabel("m")
    axs[1].set_title(tr("b) MNT SWOT direct (50 m) contre LiDAR HD", "b) SWOT direct DEM (50 m) vs LiDAR HD"))
    axs[1].legend()
    save(fig, "e2_sites_comparison")

# ---------------------------------------------------------------- E3 uncertainties
fig, axs = plt.subplots(1, 3, figsize=(19, 5.4))
for nm, col, lab in (("arcachon", C_ARC, "Arcachon"), ("brest", C_BRE, tr("Brest", "Brest"))):
    f_ = TABLES / f"uncertainty_axis1_reliability_{nm}.csv"
    if not f_.exists():
        continue
    cal = pd.read_csv(f_)
    cal = cal[cal["n"] >= 30]
    js = json.loads((TABLES / f"uncertainty_axis1_summary_{nm}.json").read_text())
    axs[0].plot(cal["sigma_pred_rms"], cal["obs_nmad"], "o", color=col, ms=7, label=f"{lab} ({tr('observé', 'observed')})")
    sp = np.linspace(0, cal["sigma_pred_rms"].max() * 1.05, 50)
    fit = js["fit_nmad"]
    axs[0].plot(sp, np.sqrt((fit["scale"] * sp) ** 2 + fit["floor"] ** 2), "-", color=col, lw=1.2,
                label=f"a = {dec(fit['scale'])}, b = {dec(fit['floor'])} m")
    ct = pd.read_csv(TABLES / f"uncertainty_axis1_crosstrack_{nm}.csv")
    xc = (ct["ct_lo_km"] + ct["ct_hi_km"]) / 2
    axs[1].plot(xc, ct["obs_nmad"], "o-", color=col, label=f"{lab} : {tr('erreur observée (NMAD)', 'observed error (NMAD)')}")
    axs[1].plot(xc, ct["sigma_pred_median"], "s--", color=col, alpha=0.7, label=f"{lab} : σ {tr('prédit', 'predicted')}")
lim = axs[0].get_xlim()[1]
axs[0].plot([0, lim], [0, lim], "k:", lw=1, label="1:1")
axs[0].set_xlabel(tr("σ prédit de la cellule de 50 m (m)", "predicted σ of the 50-m cell (m)"))
axs[0].set_ylabel(tr("erreur observée contre LiDAR, NMAD (m)", "observed error vs LiDAR, NMAD (m)"))
axs[0].set_title(tr("a) PIXC : fiabilité de l'incertitude", "a) PIXC: reliability of the uncertainty"))
axs[0].legend(fontsize=8)
axs[1].set_xlabel(tr("distance à la trace au sol (km)", "cross-track distance (km)"))
axs[1].set_ylabel("m")
axs[1].set_yscale("log")
axs[1].set_title(tr("b) PIXC : erreur et σ selon la fauchée", "b) PIXC: error and σ across the swath"))
axs[1].legend(fontsize=8)
f2 = TABLES / "uncertainty_axis2_pixel_gironde.csv"
if f2.exists():
    px = pd.read_csv(f2)
    j2 = json.loads((TABLES / "uncertainty_axis2_summary_gironde.json").read_text())
    axs[2].plot(px["wse_uncert_median"] * 100, px["pixel_scatter_median"] * 100, "o-", color=C_GIR,
                label=tr("dispersion des pixels autour de leur médiane", "pixel scatter around their median"))
    lim2 = max(px["wse_uncert_median"].max(), px["pixel_scatter_median"].max()) * 110
    axs[2].plot([0, lim2], [0, lim2], "k:", lw=1, label="1:1")
    axs[2].axhline(j2["obs_nmad"] * 100, color=C_GIR, ls="--", lw=1.2,
                   label=tr(f"erreur de la médiane contre marégraphes : {dec(j2['obs_nmad'] * 100, 1)} cm",
                            f"error of the median vs gauges: {dec(j2['obs_nmad'] * 100, 1)} cm"))
    axs[2].axhline(j2["sigma_pred_median"] * 100, color=C_GIR, ls=":", lw=1.2,
                   label=tr(f"σ prédit de la médiane (pixels indépendants) : {dec(j2['sigma_pred_median'] * 100, 1)} cm",
                            f"predicted σ of the median (independent pixels): {dec(j2['sigma_pred_median'] * 100, 1)} cm"))
    axs[2].set_xlabel(tr("wse_uncert médian (cm)", "median wse_uncert (cm)"))
    axs[2].set_ylabel("cm")
    axs[2].set_title(tr("c) Raster 100 m (Gironde)", "c) Raster 100 m (Gironde)"))
    axs[2].legend(fontsize=8, loc="upper left")
save(fig, "e3_uncertainty")

# ---------------------------------------------------------------- E4 uncertainty usefulness (filtering / weighting)
fig, ax = plt.subplots(figsize=(7.5, 4.8))
for nm, col, lab in (("arcachon", C_ARC, "Arcachon"), ("brest", C_BRE, "Brest")):
    f_ = TABLES / f"uncertainty_axis1_filtering_{nm}.csv"
    if not f_.exists():
        continue
    u = pd.read_csv(f_)
    f1 = u[u["method"].str.startswith("median")]
    ax.plot(f1["coverage_rel"] * 100, f1["rmse"], "o-", color=col, label=f"{lab} : RMSE")
    ax.plot(f1["coverage_rel"] * 100, f1["nmad"], "s--", color=col, label=f"{lab} : NMAD")
    w = u[u["method"].str.startswith("weighted")].iloc[0]
    ax.plot(w["coverage_rel"] * 100, w["rmse"], "*", color=col, ms=14, label=f"{lab} : {tr('médiane pondérée', 'weighted median')} (RMSE)")
    for r in f1.itertuples():
        if np.isfinite(r.threshold_m):
            ax.annotate(f"σ≤{dec(r.threshold_m)}", (r.coverage_rel * 100, r.rmse), fontsize=7, xytext=(3, 3), textcoords="offset points")
ax.set_xlabel(tr("couverture conservée (%)", "coverage kept (%)"))
ax.set_ylabel(tr("erreur contre LiDAR HD (m)", "error vs LiDAR HD (m)"))
ax.set_title(tr("Filtrer ou pondérer selon σ prédit", "Filtering or weighting with the predicted σ"))
ax.invert_xaxis()
ax.legend(fontsize=8)
save(fig, "e4_uncertainty_filtering")

# ---------------------------------------------------------------- E5 Litto3D second reference
rows = []
for nm in ("arcachon", "brest"):
    f_ = TABLES / f"litto3d_validation_{nm}.csv"
    if f_.exists():
        t = pd.read_csv(f_)
        t["site"] = nm
        rows.append(t)
if rows:
    t = pd.concat(rows)
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.8))
    comps = [("lidarhd_minus_litto3d_50m_domain", tr("LiDAR HD − Litto3D", "LiDAR HD − Litto3D")),
             ("swot_minus_lidarhd_common", tr("SWOT − LiDAR HD", "SWOT − LiDAR HD")),
             ("swot_minus_litto3d_common", tr("SWOT − Litto3D", "SWOT − Litto3D")),
             ("swot_minus_litto3d_cells_not_in_lidarhd_domain", tr("SWOT − Litto3D,\nhors domaine LiDAR HD", "SWOT − Litto3D,\noutside LiDAR HD domain"))]
    for k, (stat_, ax) in enumerate(zip(("median", "nmad"), axs)):
        xx = np.arange(len(comps))
        for j, (nm, col) in enumerate((("arcachon", C_ARC), ("brest", C_BRE))):
            sub = t[t["site"] == nm].set_index("comparison")
            vals = [sub[stat_].get(c, np.nan) for c, _ in comps]
            ax.bar(xx + (j - 0.5) * 0.38, vals, 0.38, color=col, label="Arcachon" if nm == "arcachon" else "Brest")
            for i_, v in enumerate(vals):
                if np.isfinite(v):
                    ax.text(xx[i_] + (j - 0.5) * 0.38, v, dec(v), ha="center", va="bottom" if v >= 0 else "top", fontsize=8)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xticks(xx, [c[1] for c in comps], fontsize=9)
        ax.set_ylabel("m")
        ax.set_title(tr("a) Médiane des écarts (50 m)", "a) Median difference (50 m)") if k == 0
                     else tr("b) NMAD des écarts (50 m)", "b) NMAD of the differences (50 m)"))
        ax.legend(fontsize=9)
    save(fig, "e5_litto3d")

# ---------------------------------------------------------------- E6 time series of DEMs
for nm in ("arcachon", "brest"):
    f_ = TABLES / f"temporal_summary_{nm}.json"
    if not f_.exists():
        continue
    js = json.loads(f_.read_text())
    arr = np.load(DATA / "work" / nm / "temporal_arrays.npz")
    per = pd.read_csv(TABLES / f"temporal_periods_{nm}.csv")
    _, g50 = grid50(nm)
    npd = js["n_periods"]
    key = f"d_1_{npd}"
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
    d = arr[key]
    sig = arr[f"sig_1_{npd}"]
    ext = extent(g50)
    im = axs[0].imshow(d, extent=ext, cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    p1, pN = per.iloc[0], per.iloc[npd - 1]
    mapax(axs[0], tr(f"a) Δz période {npd} − période 1", f"a) Δz period {npd} − period 1"))
    crop(axs[0], d, g50)
    plt.colorbar(im, ax=axs[0], shrink=0.75, label="m")
    sigmap = np.where(np.isfinite(d), np.where(sig, np.sign(d), 0), np.nan)
    im = axs[1].imshow(sigmap, extent=ext, cmap=matplotlib.colors.ListedColormap(["#b2182b", "#dddddd", "#2166ac"]), vmin=-1.5, vmax=1.5)
    mapax(axs[1], tr("b) Changements significatifs (rouge : érosion, bleu : dépôt)", "b) Significant changes (red: erosion, blue: accretion)"))
    crop(axs[1], d, g50)
    axs[1].set_ylabel("")
    axs[0].figure.axes[-1].set_ylabel("m")
    ch = pd.DataFrame(js["changes"])
    SEAS = {"winter": tr("hiver", "winter"), "summer": tr("été", "summer")}
    lab = [f"{SEAS.get(r['from'], r['from'])}→{SEAS.get(r['to'], r['to'])}" for r in js["changes"]]
    xx = np.arange(len(ch))
    axs[2].bar(xx, ch["frac_significant"] * 100, color=C_ARC if nm == "arcachon" else C_BRE)
    axs[2].axhline(5, color="k", ls="--", lw=1, label=tr("taux de fausses alarmes (test nul)", "false-alarm rate (null test)"))
    for i_, r in ch.iterrows():
        axs[2].text(i_, r["frac_significant"] * 100 + 0.3,
                    f"{dec(r['median_change_m'] * 100, 1)} cm\n[{dec(r['median_ci95_lo'] * 100, 1)} ; {dec(r['median_ci95_hi'] * 100, 1)}]",
                    ha="center", va="bottom", fontsize=8)
    axs[2].set_ylim(0, max(8.5, ch["frac_significant"].max() * 100 * 1.6))
    axs[2].set_xticks(xx, lab)
    axs[2].set_ylabel(tr("cellules en changement significatif (%)", "cells with a significant change (%)"))
    axs[2].set_title(tr("c) Part significative et Δz médian [IC 95 %]", "c) Significant share and median Δz [95 % CI]"))
    axs[2].legend(fontsize=8, loc="upper left")
    txt = "\n".join(f"{r.period} : {r.start} → {r.end} ({r.n_passes} {tr('passages', 'passes')})"
                    for r in per.iloc[:npd].itertuples())
    axs[2].text(0.0, -0.17, txt, transform=axs[2].transAxes, va="top", fontsize=8)
    save(fig, f"e6_temporal_{nm}")

# ---------------------------------------------------------------- E7 Sentinel-2 bathymetry calibrated by SWOT
for nm in ("brest", "arcachon"):
    f_ = TABLES / f"sdb_summary_{nm}.json"
    if not f_.exists():
        continue
    js = json.loads(f_.read_text())
    a = np.load(DATA / "work" / nm / "sdb_arrays.npz")
    g10, g50 = grid50(nm)
    z_sdb, lit, z_sw, inside = a["z_sdb"], a["litto3d"], a["z_swot"], a["inside"]
    land_sea = np.where(np.isfinite(z_sw), z_sw, np.where(z_sdb < js["z_low_swot_p1"], z_sdb, np.nan))
    land_sea = np.where(inside, land_sea, np.nan)
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
    ext = extent(g10)
    vmin, vmax = -12, site(nm)["intertidal_range_ign69"][1]
    im = axs[0].imshow(land_sea, extent=ext, cmap=TER, vmin=vmin, vmax=vmax)
    mapax(axs[0], tr("a) SWOT (estran) + bathymétrie S2 calibrée par SWOT", "a) SWOT (flats) + S2 bathymetry calibrated by SWOT"))
    crop(axs[0], land_sea, g10)
    plt.colorbar(im, ax=axs[0], shrink=0.75, label="m NGF-IGN69")
    im = axs[1].imshow(np.where(inside & np.isfinite(land_sea), lit, np.nan), extent=ext, cmap=TER, vmin=vmin, vmax=vmax)
    mapax(axs[1], tr("b) Litto3D (référence topo-bathymétrique)", "b) Litto3D (topo-bathymetric reference)"))
    crop(axs[1], land_sea, g10)
    axs[1].set_ylabel("")
    plt.colorbar(im, ax=axs[1], shrink=0.75, label="m NGF-IGN69")
    dep = pd.read_csv(TABLES / f"sdb_validation_by_depth_scenes_{nm}.csv")
    for cal_, col, lab in (("swot_calibrated", C_ARC, tr("calibration SWOT (satellite seul)", "SWOT calibration (satellite only)")),
                           ("litto3d_oracle", C_REF, tr("calibration Litto3D (référence)", "Litto3D calibration (benchmark)"))):
        g = dep[dep["calibration"] == cal_].groupby(["depth_lo", "depth_hi"])
        med = g["nmad"].median().reset_index()
        bia = g["median"].median().reset_index()
        xc = (med["depth_lo"] + med["depth_hi"]) / 2
        axs[2].plot(xc, med["nmad"], "o-", color=col, label=f"NMAD, {lab}")
        axs[2].plot(xc, bia["median"], "s--", color=col, alpha=0.7, label=f"{tr('médiane', 'median')}, {lab}")
    axs[2].axhline(0, color="k", lw=0.8)
    axs[2].axvspan(0, max(0.1, js.get("cal_depth_p95", 0)), color="#cccccc", alpha=0.4,
                   label=tr("profondeurs de calibration (estran)", "calibration depths (flats)"))
    axs[2].set_xlabel(tr("profondeur au moment de l'image (m, d'après Litto3D)", "depth at image time (m, from Litto3D)"))
    axs[2].set_ylabel(tr("erreur d'altitude S2 − Litto3D (m)", "S2 − Litto3D elevation error (m)"))
    axs[2].set_title(tr(f"c) Erreur par profondeur ({js['n_scenes_used']} scènes)", f"c) Error by depth ({js['n_scenes_used']} scenes)"))
    axs[2].legend(fontsize=8)
    save(fig, f"e7_sdb_{nm}")
# ---------------------------------------------------------------- P1 poster synthesis of the extensions
if exists(TABLES / "uncertainty_axis1_reliability_brest.csv", TABLES / "sdb_validation_by_depth_scenes_arcachon.csv",
          TABLES / "temporal_summary_brest.json", TABLES / "axis1_swot_summary_brest.json"):
    fig, axs = plt.subplots(1, 4, figsize=(26, 5.6))
    # a) raw vs filtered DEM against the consensus reference, both sites
    labs, vals = [], {"Arcachon": [], "Brest": []}
    for nm, key in (("arcachon", "FA"), ("brest", "FB")):
        lj = json.loads((TABLES / f"litto3d_summary_{nm}.json").read_text())
        vals["Arcachon" if nm == "arcachon" else "Brest"] = [lj["swot_vs_consensus"]["nmad"], lj["swot_filtered_vs_consensus"]["nmad"],
                                                            lj["swot_vs_consensus"]["rmse"], lj["swot_filtered_vs_consensus"]["rmse"]]
    xx = np.arange(4)
    for j, (nm, col) in enumerate((("Arcachon", C_ARC), ("Brest", C_BRE))):
        axs[0].bar(xx + (j - 0.5) * 0.38, vals[nm], 0.38, color=col, label=nm)
        for i_, v_ in enumerate(vals[nm]):
            axs[0].text(xx[i_] + (j - 0.5) * 0.38, v_ + 0.02, dec(v_), ha="center", fontsize=9)
    axs[0].set_xticks(xx, [tr("NMAD\nbrut", "NMAD\nraw"), tr("NMAD\nfiltré", "NMAD\nfiltered"),
                           tr("RMSE\nbrut", "RMSE\nraw"), tr("RMSE\nfiltré", "RMSE\nfiltered")])
    axs[0].set_ylabel(tr("m (contre la référence consensus)", "m (against the consensus reference)"))
    axs[0].set_title(tr("a) MNT SWOT : vasière ouverte / ria", "a) SWOT DEM: open flats / ria"))
    axs[0].legend()
    # b) uncertainty reliability
    for nm, col in (("arcachon", C_ARC), ("brest", C_BRE)):
        cal = pd.read_csv(TABLES / f"uncertainty_axis1_reliability_{nm}.csv")
        cal = cal[cal["n"] >= 30]
        axs[1].plot(cal["sigma_pred_rms"], cal["obs_nmad"], "o-", color=col, label=nm.capitalize())
    axs[1].plot([0, 2], [0, 2], "k:", lw=1, label="1:1")
    axs[1].set_xlabel(tr("σ prédit (m)", "predicted σ (m)"))
    axs[1].set_ylabel(tr("erreur observée, NMAD (m)", "observed error, NMAD (m)"))
    axs[1].set_title(tr("b) Incertitude PIXC : informative, sous-estimée", "b) PIXC uncertainty: informative, underestimated"))
    axs[1].legend()
    # c) time series: significant share vs null
    for k_, (nm, col) in enumerate((("arcachon", C_ARC), ("brest", C_BRE))):
        js = json.loads((TABLES / f"temporal_summary_{nm}.json").read_text())
        ch = pd.DataFrame(js["changes"])
        xx = np.arange(len(ch))
        axs[2].bar(xx + (k_ - 0.5) * 0.38, ch["frac_significant"] * 100, 0.38, color=col, label=nm.capitalize())
    axs[2].axhline(5, color="k", ls="--", lw=1, label=tr("fausses alarmes", "false alarms"))
    SEAS = {"winter": tr("hiver", "winter"), "summer": tr("été", "summer")}
    axs[2].set_xticks(xx, [f"{SEAS.get(r['from'], r['from'])}→{SEAS.get(r['to'], r['to'])}" for r in js["changes"]])
    axs[2].set_ylim(0, 9)
    axs[2].set_ylabel(tr("cellules en changement significatif (%)", "cells with a significant change (%)"))
    axs[2].set_title(tr("c) Suivi 2023–2026 : rien au-dessus du bruit", "c) 2023–2026 monitoring: nothing above noise"))
    axs[2].legend(fontsize=9)
    # d) SDB Arcachon by depth
    dep = pd.read_csv(TABLES / "sdb_validation_by_depth_scenes_arcachon.csv")
    for cal_, col, lab in (("swot_calibrated", C_ARC, tr("étalonnage SWOT", "SWOT calibration")),
                           ("litto3d_oracle", C_REF, tr("étalonnage Litto3D", "Litto3D calibration"))):
        g = dep[dep["calibration"] == cal_].groupby(["depth_lo", "depth_hi"])[["median", "nmad"]].median().reset_index()
        xc = (g["depth_lo"] + g["depth_hi"]) / 2
        axs[3].plot(xc, g["median"], "o-", color=col, label=f"{tr('médiane', 'median')}, {lab}")
        axs[3].plot(xc, g["nmad"], "s--", color=col, alpha=0.7, label=f"NMAD, {lab}")
    axs[3].axhline(0, color="k", lw=0.8)
    axs[3].set_xlabel(tr("profondeur (m)", "depth (m)"))
    axs[3].set_ylabel(tr("erreur S2 − Litto3D (m)", "S2 − Litto3D error (m)"))
    axs[3].set_title(tr("d) Bathymétrie S2 calibrée par SWOT (Arcachon)", "d) S2 bathymetry calibrated by SWOT (Arcachon)"))
    axs[3].legend(fontsize=8)
    save(fig, "p1_extensions")
print("done", flush=True)
