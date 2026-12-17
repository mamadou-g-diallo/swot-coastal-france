"""Figure: end-to-end architecture of the processing chain (drawn with matplotlib).

Usage: python scripts/31_architecture.py [fr|en]
Writes results/figures/architecture_<lang>.png and .pdf
"""

import sys

import matplotlib.pyplot as plt
from common import FIGS
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

lang = sys.argv[1] if len(sys.argv) > 1 else "fr"
T = {
    "fr": {
        "title": "Chaîne de traitement SWOT côtier (paquet swot_coastal)",
        "cols": ["1. Accès & sélection", "2. Qualité & corrections", "3. Marée & méthodes", "4. Validation & produits"],
        "boxes": [
            [("CMR / earthaccess", "inventaire, 1 granule par\nacquisition (CRID le plus récent)"),
             ("OPeNDAP (Hyrax)", "sous-ensemble serveur :\nvariables + plage d'indices"),
             ("PIXC / Raster 100 m", "passes 348-076R, 113-233L\n(Arcachon) ; 042/113/348/419"),
             ("Sentinel-2 L2A (C1)", "Earth Search, COG\nNDWI + masque SCL")],
            [("Filtre qualité", "geolocation_qual (bits bad,\ndegraded, missing), eau sombre"),
             ("Géométrie", "|cross-track| 3-64 km (PIXC)\n10-60 km (Raster)"),
             ("Marées géophysiques", "h - marée solide - marée de\ncharge FES - marée polaire"),
             ("Référentiel vertical", "ellipsoïde -> NGF-IGN69\ngrille RAF20 (IGN)")],
            [("Marégraphes REFMAR", "SHOM, 1 min, ZH -> IGN69\nniveau + phase par passage"),
             ("Axe 1 : hauteurs directes", "cellules émergées (h > niveau\n+ 0,3 m), marée basse"),
             ("Axe 1 : Sentinel-2", "ligne d'eau (marégraphe) ;\nfréquence calibrée par SWOT"),
             ("Axe 2 : estuaire", "abscisse curviligne, profils\n2 km, pentes, phase")],
            [("Références", "LiDAR HD IGN (10/50 m),\nmasque eau au vol LiDAR"),
             ("Statistiques", "biais, écart-type, RMSE,\nNMAD, r, erreurs par classe"),
             ("Produits", "MNT GeoTIFF, tables CSV,\nprofils, cartes d'écart"),
             ("Diffusion", "figures depuis les tables,\nposter A0, rapports FR/EN")],
        ],
        "foot": "Étapes reprenables (états JSON, fichiers .part) lancées en services systemd --user à mémoire plafonnée ; "
                "données hors Git ($SWOT_COASTAL_DATA) ; identifiants dans ~/.netrc.",
    },
    "en": {
        "title": "Coastal SWOT processing chain (swot_coastal package)",
        "cols": ["1. Access & selection", "2. Quality & corrections", "3. Tide & methods", "4. Validation & products"],
        "boxes": [
            [("CMR / earthaccess", "inventory, one granule per\nacquisition (latest CRID)"),
             ("OPeNDAP (Hyrax)", "server-side subset:\nvariables + index range"),
             ("PIXC / Raster 100 m", "passes 348-076R, 113-233L\n(Arcachon); 042/113/348/419"),
             ("Sentinel-2 L2A (C1)", "Earth Search, COG\nNDWI + SCL mask")],
            [("Quality filter", "geolocation_qual (bad,\ndegraded, missing bits), dark water"),
             ("Geometry", "|cross-track| 3-64 km (PIXC)\n10-60 km (Raster)"),
             ("Geophysical tides", "h - solid earth - load (FES)\n- pole tide"),
             ("Vertical datum", "ellipsoid -> NGF-IGN69\nIGN RAF20 grid")],
            [("REFMAR tide gauges", "SHOM, 1 min, chart datum ->\nIGN69, level + phase per pass"),
             ("Axis 1: direct heights", "emerged cells (h > level\n+ 0.3 m), low tide"),
             ("Axis 1: Sentinel-2", "waterline (gauge);\nfrequency calibrated by SWOT"),
             ("Axis 2: estuary", "along-channel abscissa,\n2-km profiles, slopes, phase")],
            [("References", "IGN LiDAR HD (10/50 m),\nwater mask at LiDAR flight"),
             ("Statistics", "bias, std, RMSE, NMAD,\nr, errors by class"),
             ("Products", "GeoTIFF DEMs, CSV tables,\nprofiles, difference maps"),
             ("Dissemination", "figures from tables,\nA0 poster, FR/EN reports")],
        ],
        "foot": "Resumable steps (JSON states, .part files) run as memory-capped systemd --user services; "
                "data outside Git ($SWOT_COASTAL_DATA); credentials in ~/.netrc.",
    },
}[lang]

colors = ["#d6e6f5", "#fde9cf", "#dcefd9", "#eadcf0"]
edge = ["#2b6cb0", "#c05621", "#2f855a", "#6b46c1"]
fig, ax = plt.subplots(figsize=(16, 8.4))
ax.set_xlim(0, 16)
ax.set_ylim(0, 8.4)
ax.axis("off")
ax.text(8, 8.05, T["title"], ha="center", va="center", fontsize=17, weight="bold")
W, H = 3.4, 1.35
xs = [0.3 + i * 4.0 for i in range(4)]
for c, x0 in enumerate(xs):
    ax.text(x0 + W / 2, 7.45, T["cols"][c], ha="center", fontsize=13, weight="bold", color=edge[c])
    for r, (head, body) in enumerate(T["boxes"][c]):
        y0 = 5.75 - r * 1.62
        ax.add_patch(FancyBboxPatch((x0, y0), W, H, boxstyle="round,pad=0.04,rounding_size=0.12",
                                    fc=colors[c], ec=edge[c], lw=1.6))
        ax.text(x0 + W / 2, y0 + H - 0.3, head, ha="center", va="center", fontsize=11.5, weight="bold")
        ax.text(x0 + W / 2, y0 + 0.5, body, ha="center", va="center", fontsize=9.6, linespacing=1.25)
        if r < 3:
            ax.add_patch(FancyArrowPatch((x0 + W / 2, y0), (x0 + W / 2, y0 - 0.27), arrowstyle="-|>",
                                         mutation_scale=14, color=edge[c], lw=1.4))
    if c < 3:
        ax.add_patch(FancyArrowPatch((x0 + W + 0.05, 4.1), (xs[c + 1] - 0.05, 4.1), arrowstyle="-|>",
                                     mutation_scale=26, color="#444444", lw=2.4))
ax.text(8, 0.25, T["foot"], ha="center", fontsize=9.5, style="italic", color="#333333")
for ext in ("png", "pdf"):
    fig.savefig(FIGS / f"architecture_{lang}.{ext}", dpi=200, bbox_inches="tight")
print("ok", flush=True)
