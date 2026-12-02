"""Shared paths, style and loaders for the AGU 2026 methods figures (LFDP, EV1 2017 -> 2018).

Figures are written to $PR_GAPS_DATA/figures/agu2026/ as PNG (300 dpi) and PDF.
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("PR_GAPS_DATA") or REPO.parent / "data")
GLIHT = Path(os.environ.get("PR_GAPS_GLIHT") or DATA / "raw" / "gliht")
SITE_DIR = DATA / "runs" / "canopy" / "lfdp"
CACHE = SITE_DIR / "cache"
OUT = DATA / "figures" / "agu2026"
FIGCACHE = OUT / "_cache"
OUT.mkdir(parents=True, exist_ok=True)
FIGCACHE.mkdir(parents=True, exist_ok=True)

# Sweep runs (1, 1.5, 2, 3, 4, 5, 8 m) from sweeps/thr-1-1.5-2-3-4-5-8_conn-26-6/runs.json
RUNS = {26: SITE_DIR / "gaps" / "6dc2499bff8f73cf", 6: SITE_DIR / "gaps" / "fc2811e5f3ddf6bd"}
SWEEP = SITE_DIR / "sweeps" / "thr-1-1.5-2-3-4-5-8_conn-26-6"
STUDY_AREA = DATA / "interim" / "sites" / "lfdp" / "lfdp_buf50.gpkg"
PLOT_SHP = DATA / "raw" / "shapefiles" / "LFDP" / "LFDP.shp"
EXCLUDE_CLASSES = (2, 7, 18)
T_OBJ = 3.0   # gap-object threshold (ADR 009)
T_EXT = 2.0   # damage-extent threshold (ADR 009)

# --- colours (dataviz reference palette, light mode) ---
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e4e3df"
SURFACE = "#ffffff"
BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
YELLOW = "#eda100"
MAGENTA = "#e87ba4"
GREEN = "#008300"
VIOLET = "#6250d6"
RED = "#e34948"
CATEGORICAL = [BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED]
UNCHANGED = "#b9b8b2"     # 2017 returns below threshold
POST_GREY = "#6f6e69"     # 2018 returns
# Sequential orange ramp for "how far the nearest 2018 return is"
CHANGE_CMAP = mpl.colors.LinearSegmentedColormap.from_list(
    "change", ["#fbd9c6", "#f5a47d", ORANGE, "#c4481a", "#7a2a0b"])


def style():
    mpl.rcParams.update({
        # transparent so figures sit on the slide background (titles live in the deck as text)
        "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
        "savefig.transparent": True,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 14, "axes.titlesize": 16, "axes.labelsize": 14,
        "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12,
        "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.8,
        "axes.titleweight": "bold", "axes.titlelocation": "left",
        "legend.frameon": False, "lines.linewidth": 2,
        "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}")
    plt.close(fig)
    print("wrote", OUT / f"{name}.png")


def load_pre():
    """2017 returns: xyz, c2c, hag, classification, valid (memory-mapped)."""
    a = {k: np.load(CACHE / f"{k}.npy", mmap_mode="r")
         for k in ("xyz", "c2c", "hag", "classification", "valid")}
    return a


def eligible(a, rows=slice(None)):
    """Rows that enter gap detection: inside both-flight coverage, not ground/noise."""
    cls = np.asarray(a["classification"][rows])
    return np.asarray(a["valid"][rows]) & ~np.isin(cls, EXCLUDE_CLASSES)


def labels(threshold, conn=26):
    return np.load(RUNS[conn] / f"threshold_{threshold:.1f}m" / "point_labels.npy", mmap_mode="r")


def voxels(threshold, conn=26):
    return pd.read_parquet(RUNS[conn] / f"threshold_{threshold:.1f}m" / "voxels.parquet")


def gaps_table(threshold, conn=26):
    return pd.read_csv(RUNS[conn] / f"threshold_{threshold:.1f}m" / "gaps.csv")


def footprints(threshold, conn=26):
    import geopandas as gpd
    return gpd.read_file(RUNS[conn] / f"threshold_{threshold:.1f}m" / "gaps.gpkg", layer="footprints")


def load_post():
    p = FIGCACHE / "post_lfdp.npz"
    if not p.exists():
        raise SystemExit("Run extract_post.py first")
    d = np.load(p)
    return d["x"], d["y"], d["z"], d["cls"]


def in_box(x, y, box):
    x0, x1, y0, y1 = box
    return (x >= x0) & (x < x1) & (y >= y0) & (y < y1)


def gap_colors(ids, seed=7):
    """Stable per-gap colour from the 8 categorical hues (identity only, never rank)."""
    ids = np.asarray(ids)
    rng = np.random.default_rng(seed)
    perm = rng.integers(0, len(CATEGORICAL), size=int(ids.max()) + 1 if ids.size else 1)
    pal = np.array([mpl.colors.to_rgb(c) for c in CATEGORICAL])
    return pal[perm[ids]]


def scale_bar(ax, length, label=None, loc=(0.05, 0.06), color=INK, lw=3):
    """Horizontal scale bar in data units, placed in axes fraction coords."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    xs = x0 + loc[0] * (x1 - x0)
    ys = y0 + loc[1] * (y1 - y0)
    ax.plot([xs, xs + length], [ys, ys], color=color, lw=lw, solid_capstyle="butt")
    ax.text(xs + length / 2, ys + 0.02 * (y1 - y0), label or f"{length:g} m",
            ha="center", va="bottom", fontsize=12, color=color)
