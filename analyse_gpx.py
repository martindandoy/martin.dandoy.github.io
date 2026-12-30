#!/usr/bin/env python3
"""
Itinérances alpines en données
==============================
Lit des traces GPX (itinéraires de montagne), en tire des indicateurs
(distance, dénivelé, étages altitudinaux, pentes, sinuosité, emprise),
et produit :
  - data/resume_itineraires.csv   : un tableau de synthèse
  - data/etages_altitude.csv      : répartition de la distance par étage altitudinal
  - data/classes_pente.csv        : répartition de la distance par classe de pente
  - data/points_interet.csv       : points d'intérêt (lacs, refuges, cols...)
  - data/itineraires.js           : données allégées pour la carte interactive
  - figures/*.png                 : graphiques statiques

Usage :
    python code/analyse_gpx.py chemin/vers/dossier_gpx

Le dossier doit contenir un fichier .gpx par itinéraire. Les noms affichés et
quelques métadonnées se règlent dans le dictionnaire META ci-dessous.

Dépendances : voir requirements.txt (gpxpy, numpy, pandas, scipy, matplotlib).
"""
import json
import math
import sys
from pathlib import Path

import gpxpy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
DATA, FIG = ROOT / "data", ROOT / "figures"
DATA.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

# ---------------------------------------------------------------- paramètres
STEP_M = 25            # pas de rééchantillonnage (m)
SMOOTH_M = 125         # fenêtre de lissage de l'altitude (m)
HYST_M = 5             # seuil d'hystérésis pour le dénivelé (m)
SLOPE_WIN_M = 100      # longueur sur laquelle la pente est calculée (m)
EXPORT_STEP_M = 100    # pas des points exportés pour la carte (m)
PEAK_PROMINENCE_M = 150  # amplitude minimale d'un "point haut" franchi (m)

# Étages de végétation (bornes approximatives pour les Alpes du Nord et du Sud)
BANDS = [
    ("Collinéen", -1, 1000),
    ("Montagnard", 1000, 1600),
    ("Subalpin", 1600, 2200),
    ("Alpin", 2200, 2800),
    ("Nival", 2800, 9000),
]
BAND_COLORS = ["#8fa86a", "#5f8a4f", "#c9a24a", "#c9532a", "#8aa6b8"]
SLOPE_CLASSES = [
    ("Descente raide (< -25 %)", -1e9, -25),
    ("Descente (-25 à -8 %)", -25, -8),
    ("Quasi plat (-8 à 8 %)", -8, 8),
    ("Montée (8 à 25 %)", 8, 25),
    ("Montée raide (> 25 %)", 25, 1e9),
]

# Nom affiché, couleur, mot-clé du nom de fichier
META = {
    "ECRINS": ("Tour des Écrins", "#c9532a"),
    "GR5 NORD": ("GR5 Nord", "#2f6fa3"),
    "GR5 SUD": ("GR5 Sud", "#3a8f6b"),
    "THABOR": ("Tour du Mont Thabor", "#b58a1e"),
    "CHARTREUSE": ("Chartreuse", "#7a4f9a"),
}
ORDER = ["ECRINS", "GR5 NORD", "GR5 SUD", "THABOR", "CHARTREUSE"]

POI_TYPES = [
    ("Lac", ["lac", "lago", "étang", "etang"]),
    ("Refuge, hébergement", ["refuge", "gîte", "gite", "auberge", "chalet", "hôtel", "hotel"]),
    ("Col, sommet", ["col ", "col de", "col du", "sommet", "pic ", "mont ", "cime", "passage", "brèche", "pas de", "cormet", "croix"]),
    ("Point de vue", ["vue", "view", "panorama", "belvédère", "belvedere", "table d'orientation", "avant-goût", "belle haute"]),
    ("Eau, camping", ["fontaine", "source", "camping", "bivouac", "eau", "pique-nique"]),
    ("Village, patrimoine", ["village", "fort", "chapelle", "église", "eglise", "hameau", "saint-", "sappey", "larche", "roya", "valjouffrey", "valsenestre", "désert en", "relais", "habert", "émeindras"]),
]


# ------------------------------------------------------------------ fonctions
def haversine(lat1, lon1, lat2, lon2):
    r = 6371008.8
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi, dl = p2 - p1, np.radians(lon2 - lon1)
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * r * np.arcsin(np.sqrt(a))


def hysteresis_gain(z, thr):
    """Dénivelé positif/négatif cumulé, en ignorant les variations < thr."""
    up = down = 0.0
    ref = z[0]
    for v in z[1:]:
        if v - ref >= thr:
            up += v - ref
            ref = v
        elif ref - v >= thr:
            down += ref - v
            ref = v
    return up, down


def tobler_hours(dist_m, slope_pct, offroad=0.6):
    """Durée de marche estimée (fonction de Tobler, facteur hors-piste/sentier)."""
    s = slope_pct / 100.0
    v_kmh = 6.0 * np.exp(-3.5 * np.abs(s + 0.05)) * offroad
    return float(np.sum(dist_m / 1000.0 / v_kmh))


def convex_hull_area_km2(lat, lon):
    from scipy.spatial import ConvexHull

    lat0 = np.mean(lat)
    x = np.radians(lon) * 6371.0088 * np.cos(np.radians(lat0))
    y = np.radians(lat) * 6371.0088
    return float(ConvexHull(np.c_[x, y]).volume)


def classify_poi(name):
    n = name.lower()
    for label, keys in POI_TYPES:
        if any(k in n for k in keys):
            return label
    return "Autre"


def load(path):
    g = gpxpy.parse(open(path, encoding="utf8"))
    pts = [p for t in g.tracks for s in t.segments for p in s.points]
    lat = np.array([p.latitude for p in pts])
    lon = np.array([p.longitude for p in pts])
    ele = np.array([p.elevation for p in pts], dtype=float)
    wpts = [(w.name or "", w.latitude, w.longitude) for w in g.waypoints]
    return lat, lon, ele, wpts


def resample(lat, lon, ele):
    d = np.r_[0, np.cumsum(haversine(lat[:-1], lon[:-1], lat[1:], lon[1:]))]
    keep = np.r_[True, np.diff(d) > 0]  # supprime les points confondus
    d, lat, lon, ele = d[keep], lat[keep], lon[keep], ele[keep]
    grid = np.arange(0, d[-1], STEP_M)
    return (grid, np.interp(grid, d, lat), np.interp(grid, d, lon), np.interp(grid, d, ele), d[-1])


def analyse(key, path):
    lat, lon, ele, wpts = load(path)
    raw_len = float(np.sum(haversine(lat[:-1], lon[:-1], lat[1:], lon[1:])))
    raw_up = float(np.sum(np.clip(np.diff(ele), 0, None)))
    d, la, lo, z, total = resample(lat, lon, ele)
    k = max(3, int(SMOOTH_M / STEP_M) | 1)
    zs = uniform_filter1d(median_filter(z, size=5, mode="nearest"), size=k, mode="nearest")
    up, down = hysteresis_gain(zs, HYST_M)
    up0, _ = hysteresis_gain(zs, 0.0)

    w = max(1, int(SLOPE_WIN_M / STEP_M))
    slope = np.zeros_like(zs)
    slope[w:] = (zs[w:] - zs[:-w]) / (w * STEP_M) * 100
    slope[:w] = slope[w]
    seg = np.full_like(zs, STEP_M, dtype=float)

    # étages altitudinaux et classes de pente (en km)
    bands = {name: float(seg[(zs >= lo_) & (zs < hi_)].sum() / 1000) for name, lo_, hi_ in BANDS}
    slopes = {name: float(seg[(slope >= a) & (slope < b)].sum() / 1000) for name, a, b in SLOPE_CLASSES}

    peaks, _ = find_peaks(zs, prominence=PEAK_PROMINENCE_M)
    climb = slope > 8
    mean_climb = float(slope[climb].mean()) if climb.any() else 0.0
    hull = convex_hull_area_km2(la, lo)
    extent = math.hypot(
        (lo.max() - lo.min()) * 111.32 * math.cos(math.radians(la.mean())),
        (la.max() - la.min()) * 111.32,
    )
    hours = tobler_hours(seg, slope)

    # points d'intérêt : altitude lue sur la trace la plus proche
    pois = []
    for name, wla, wlo in wpts:
        i = int(np.argmin(haversine(la, lo, wla, wlo)))
        pois.append(
            {
                "nom": name,
                "type": classify_poi(name),
                "lat": round(wla, 5),
                "lon": round(wlo, 5),
                "alt": int(round(zs[i])),
                "km": round(d[i] / 1000, 1),
            }
        )

    label, color = META[key]
    res = {
        "id": key,
        "itineraire": label,
        "distance_km": round(total / 1000, 1),
        "denivele_positif_m": int(round(up, -1)),
        "denivele_negatif_m": int(round(down, -1)),
        "altitude_min_m": int(round(zs.min())),
        "altitude_max_m": int(round(zs.max())),
        "altitude_moyenne_m": int(round(zs.mean())),
        "pente_moyenne_en_montee_pct": round(mean_climb, 1),
        "points_hauts_franchis": int(len(peaks)),
        "km_effort": int(round(total / 1000 + up / 100)),
        "duree_marche_estimee_h": int(round(hours)),
        "emprise_enveloppe_convexe_km2": int(round(hull)),
        "sinuosite": round(total / 1000 / extent, 2),
        "poi": len(pois),
        # contrôle de sensibilité de la méthode
        "dplus_brut_m": int(round(raw_up, -1)),
        "dplus_lisse_sans_seuil_m": int(round(up0, -1)),
        "longueur_brute_km": round(raw_len / 1000, 1),
    }
    return res, dict(d=d, lat=la, lon=lo, z=zs, slope=slope), bands, slopes, pois, color


# ---------------------------------------------------------------- figures
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#5b686e",
        "axes.labelcolor": "#25363e",
        "xtick.color": "#5b686e",
        "ytick.color": "#5b686e",
        "figure.facecolor": "#fbfaf6",
        "axes.facecolor": "#fbfaf6",
    }
)


def fig_profiles(tracks, results, colors):
    n = len(tracks)
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.0 * n + 0.6), sharey=True)
    for ax, key in zip(np.atleast_1d(axes), tracks):
        t, r = tracks[key], results[key]
        for (name, lo_, hi_), c in zip(BANDS, BAND_COLORS):
            ax.axhspan(max(lo_, 0), min(hi_, 3300), color=c, alpha=0.10, lw=0)
        ax.fill_between(t["d"] / 1000, t["z"], 0, color=colors[key], alpha=0.25)
        ax.plot(t["d"] / 1000, t["z"], color=colors[key], lw=1.6)
        ax.set_ylim(0, 3300)
        ax.set_xlim(0, t["d"][-1] / 1000)
        ax.set_ylabel("Altitude (m)")
        ax.set_title(
            f"{r['itineraire']}  ·  {r['distance_km']} km  ·  +{r['denivele_positif_m']} m / -{r['denivele_negatif_m']} m",
            loc="left", fontsize=10.5, color="#0d1a22", fontweight="bold",
        )
    np.atleast_1d(axes)[-1].set_xlabel("Distance parcourue (km)")
    fig.tight_layout()
    fig.savefig(FIG / "profils_altitude.png", dpi=150)
    plt.close(fig)


def fig_bands(df_bands, labels):
    fig, ax = plt.subplots(figsize=(10, 3.6))
    left = np.zeros(len(df_bands))
    for (name, *_), c in zip(BANDS, BAND_COLORS):
        v = df_bands[name].values / df_bands.sum(axis=1).values * 100
        ax.barh(labels, v, left=left, color=c, label=name, height=0.62)
        for i, (l, w) in enumerate(zip(left, v)):
            if w > 7:
                ax.text(l + w / 2, i, f"{w:.0f} %", ha="center", va="center", color="white", fontsize=9, fontweight="bold")
        left += v
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Part de la distance (%)")
    ax.set_title("Où passe-t-on ? Répartition de la distance par étage altitudinal", loc="left", fontweight="bold", color="#0d1a22")
    ax.legend(ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIG / "etages_altitudinaux.png", dpi=150)
    plt.close(fig)


def fig_slopes(df_slopes, labels):
    cols = ["#2f6fa3", "#7fb0d4", "#d9d4c4", "#e8a283", "#c9532a"]
    fig, ax = plt.subplots(figsize=(10, 3.6))
    left = np.zeros(len(df_slopes))
    for (name, *_), c in zip(SLOPE_CLASSES, cols):
        v = df_slopes[name].values / df_slopes.sum(axis=1).values * 100
        ax.barh(labels, v, left=left, color=c, label=name, height=0.62)
        for i, (l, w) in enumerate(zip(left, v)):
            if w > 7:
                ax.text(l + w / 2, i, f"{w:.0f} %", ha="center", va="center", color="#0d1a22" if c == "#d9d4c4" else "white", fontsize=9, fontweight="bold")
        left += v
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Part de la distance (%)")
    ax.set_title("Quel terrain ? Répartition de la distance par classe de pente", loc="left", fontweight="bold", color="#0d1a22")
    ax.legend(ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "classes_pente.png", dpi=150)
    plt.close(fig)


def fig_overview(tracks, results, colors, pois):
    fig, ax = plt.subplots(figsize=(8, 8.6))
    lat_all = np.concatenate([t["lat"] for t in tracks.values()])
    ax.set_aspect(1 / math.cos(math.radians(lat_all.mean())))
    for key, t in tracks.items():
        ax.plot(t["lon"], t["lat"], color=colors[key], lw=2.2, label=f"{results[key]['itineraire']} ({results[key]['distance_km']} km)")
    for key, plist in pois.items():
        ax.scatter([p["lon"] for p in plist], [p["lat"] for p in plist], s=14, color="#0d1a22", alpha=0.55, zorder=3)
    ax.grid(color="#ddd7c9", lw=0.6)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("Les cinq itinéraires et leurs points d'intérêt", loc="left", fontweight="bold", color="#0d1a22")
    ax.legend(frameon=False, fontsize=9, loc="best")
    fig.tight_layout()
    fig.savefig(FIG / "vue_ensemble.png", dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------- main
def main(folder):
    files = {}
    for p in sorted(Path(folder).glob("*.gpx")):
        for key in META:
            if key in p.stem.upper().replace("_", " "):
                files[key] = p
    missing = [k for k in META if k not in files]
    if missing:
        print("Fichiers GPX introuvables pour :", missing)
    results, tracks, bands, slopes, pois, colors = {}, {}, {}, {}, {}, {}
    for key in ORDER:
        if key not in files:
            continue
        r, t, b, s, p, c = analyse(key, files[key])
        results[key], tracks[key], bands[key], slopes[key], pois[key], colors[key] = r, t, b, s, p, c
        print(f"{r['itineraire']:<22} {r['distance_km']:>6} km  +{r['denivele_positif_m']:>6} m  max {r['altitude_max_m']} m")

    labels = [results[k]["itineraire"] for k in tracks]
    df = pd.DataFrame(results.values())
    tot = {
        "itineraire": "Total",
        "distance_km": float(round(df.distance_km.sum(), 1)),
        "denivele_positif_m": int(df.denivele_positif_m.sum()),
        "denivele_negatif_m": int(df.denivele_negatif_m.sum()),
        "altitude_max_m": int(df.altitude_max_m.max()),
        "points_hauts_franchis": int(df.points_hauts_franchis.sum()),
        "km_effort": int(df.km_effort.sum()),
        "duree_marche_estimee_h": int(df.duree_marche_estimee_h.sum()),
        "poi": int(df.poi.sum()),
    }
    pd.concat([df.drop(columns=["id"]), pd.DataFrame([tot])]).to_csv(DATA / "resume_itineraires.csv", index=False, encoding="utf-8-sig")
    db = pd.DataFrame(bands).T.round(1)
    db.index = labels
    db.to_csv(DATA / "etages_altitude.csv", encoding="utf-8-sig", index_label="itineraire")
    ds = pd.DataFrame(slopes).T.round(1)
    ds.index = labels
    ds.to_csv(DATA / "classes_pente.csv", encoding="utf-8-sig", index_label="itineraire")
    rows = [dict(itineraire=results[k]["itineraire"], **p) for k, pl in pois.items() for p in pl]
    pd.DataFrame(rows).to_csv(DATA / "points_interet.csv", index=False, encoding="utf-8-sig")

    # données allégées pour la carte
    out = {"treks": [], "bands": [dict(nom=n, a=a, b=min(b, 3300), color=c) for (n, a, b), c in zip(BANDS, BAND_COLORS)]}
    step = max(1, EXPORT_STEP_M // STEP_M)
    for key, t in tracks.items():
        idx = np.arange(0, len(t["d"]), step)
        if idx[-1] != len(t["d"]) - 1:
            idx = np.r_[idx, len(t["d"]) - 1]
        out["treks"].append(
            {
                "id": key,
                "nom": results[key]["itineraire"],
                "color": colors[key],
                "stats": results[key],
                "bands": {k: round(v, 1) for k, v in bands[key].items()},
                "slopes": {k: round(v, 1) for k, v in slopes[key].items()},
                "pts": [[round(float(t["lat"][i]), 5), round(float(t["lon"][i]), 5), int(round(t["z"][i])), round(float(t["d"][i]) / 1000, 2)] for i in idx],
                "poi": pois[key],
            }
        )
    out["total"] = tot
    (DATA / "itineraires.js").write_text("window.ITINERAIRES = " + json.dumps(out, ensure_ascii=False, separators=(",", ":")) + ";\n", encoding="utf-8")

    fig_profiles(tracks, results, colors)
    fig_bands(db, labels)
    fig_slopes(ds, labels)
    fig_overview(tracks, results, colors, pois)
    print("Total :", tot)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1])
