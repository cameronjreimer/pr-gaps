"""Gap fraction along environmental gradients: forest and gap columns per bin (AGU, 2026-12-01).

    python python/forest_bins.py tile --tile E0188_N1997    # one tile's counts
    python python/forest_bins.py combine                    # analysis/forest_bins.csv, unit_env.csv

Gap fraction by gradient needs the forest denominator in each bin, not only the gaps: a
gap-weighted mean of a covariate says where gaps are, not how often forest there became gap.
So every 1 m column that a pair owns (ownership raster), that both flights cover (the island
run's coverage.parquet) and that is C-CAP 2010 forest (area.py's codes) is sampled at its
centre, as area.py and gap_covariates.py do, for

- elevation, slope and pre-storm canopy height from its pair's 2017 campaign (DTM, slope,
  CHM; gap_covariates.gliht_mosaic);
- PRISM mean annual rainfall and max temperature (x 0.01, as gap_covariates.py);
- Hurricane Maria peak gust (NIST, mph -> m/s);
- Holdridge stratum (10 m zones, grouped as agu_table.STRATA) and Helmer formation code;

and flagged as gap at 2 m and 3 m (and 3 m gaps >= 10 m2 only) when it lies in a gap object's footprint (the gap columns
of island_gaps.py, as gap_covariates.tile_columns). A column in two gaps counts once.

tile writes runs/canopy/island/<run>/forest_bins/tiles/<tile>.parquet (stratum x variable x
bin: forest, gap_2m, gap_3m column counts) and <tile>_units.parquet (stratum: the same counts
and the forest sums of each variable). combine adds them up into analysis/:

    forest_bins.csv   stratum x variable x bin: forest_ha, gap_2m_ha, gap_3m_ha
    unit_env.csv      1 km tile x stratum: forest_ha, gap fractions, forest means of each variable

Bins are fixed (BINS), so tiles add up exactly; helmer bins are class codes.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import canopy  # noqa: E402  (first: it loads CloudComPy before conflicting libraries)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import area  # noqa: E402
import gap_covariates as gc  # noqa: E402
import island_gaps  # noqa: E402
import units as plan_units  # noqa: E402

VERSION = 2
THRESHOLDS = (2.0, 3.0)
# Column flags: name -> (threshold, smallest gap footprint kept, m2). gap_3m_ge10 (v2, 2026-12-01)
# keeps only 3 m gaps of >= 10 m2, the minimum size of the AGU size-distribution fits.
FLAGS = {"gap_2m": (2.0, 0.0), "gap_3m": (3.0, 0.0), "gap_3m_ge10": (3.0, 10.0)}
STRATA = {"Subtropical Dry Forest": "dry", "Subtropical Moist Forest": "moist",
          "Subtropical Wet Forest": "wet", "Subtropical Rain Forest": "wet",
          "Lower Montane Wet Forest": "montane", "Lower Montane Rain Forest": "montane"}
# (lower edge, upper edge, width); values outside go to the end bins.
BINS = {"elev_m": (0, 1400, 25), "slope_deg": (0, 80, 1), "chm_m": (0, 50, 0.5),
        "ppt_mm": (600, 5000, 50), "tmax_c": (18, 34, 0.2), "gust_ms": (20, 100, 0.5)}
VARIABLES = list(BINS) + ["helmer"]


def out_dir(root=None):
    return (root or island_gaps.run_dir()) / "forest_bins"


def large_gap_ids(root, name, min_area):
    """Object ids of the gaps whose footprint is >= min_area m2 (cached per process)."""
    key = (str(root), name, min_area)
    if key not in _LARGE:
        g = pd.read_parquet(root / "gaps" / name / "gaps.parquet", columns=["object_id", "footprint_area_m2"])
        _LARGE[key] = np.sort(g.object_id.to_numpy(np.int64)[g.footprint_area_m2.to_numpy() >= min_area])
    return _LARGE[key]


_LARGE = {}


def gap_keys(root, tile, threshold, min_area=0.0):
    """Sorted keys (ix * 2**32 + iy) of the gap columns in one tile (gap_covariates.tile_columns),
    of gaps with a footprint of at least min_area m2."""
    name = island_gaps.label(threshold)
    path = root / "tiles" / tile / name / "voxels.parquet"
    if not path.is_file():
        return np.zeros(0, np.int64)
    cols = pd.read_parquet(path, columns=["label", "ix", "iy"]).astype(np.int64).drop_duplicates()
    offset = pd.read_csv(root / "gaps" / name / "nodes.csv").set_index("tile").at[tile, "offset"]
    node_gap = np.load(root / "gaps" / name / "node_gap.npy", mmap_mode="r")
    gap = np.asarray(node_gap[offset + cols.label.to_numpy(np.int64) - 1], np.int64)
    keep = gap > 0
    if min_area > 0:
        keep &= np.isin(gap, large_gap_ids(root, name, min_area))
    cols = cols[keep]
    return np.unique(cols.ix.to_numpy(np.int64) * 2**32 + cols.iy.to_numpy(np.int64))


def bin_index(name, v):
    lo, hi, width = BINS[name]
    n = int(round((hi - lo) / width))
    return np.clip(np.floor((v - lo) / width), 0, n - 1).astype(np.int64)


def bin_lower(name, index):
    lo, _, width = BINS[name]
    return lo + index * width


def write_empty(out, tile):
    """A tile with no covered C-CAP forest: empty tables, so combine and status still count it."""
    gaps = list(FLAGS)
    pd.DataFrame({c: pd.Series(dtype="int64") for c in ["forest", *gaps, "bin_lower"]}).assign(
        stratum=pd.Series(dtype="object"), variable=pd.Series(dtype="object")
    ).to_parquet(out / f"{tile}.parquet", index=False)
    sums = [f"{n}_{k}" for n in BINS for k in ("sum", "n")]
    pd.DataFrame({c: pd.Series(dtype="float64") for c in ["forest", *gaps, *sums]}).assign(
        tile=pd.Series(dtype="object"), stratum=pd.Series(dtype="object")
    ).to_parquet(out / f"{tile}_units.parquet", index=False)
    canopy.write_json(out / f"{tile}.json", {"tile": tile, "forest_columns": 0,
                                             "gap_columns": {g: 0 for g in gaps},
                                             "commit": gc.commit(), "version": VERSION})
    canopy.stamp(f"{tile}: no covered C-CAP forest")


def tile_counts(tile):
    import rasterio
    from pyproj import Transformer

    root = island_gaps.run_dir()
    plan = plan_units.load_units()
    out = out_dir(root) / "tiles"
    out.mkdir(parents=True, exist_ok=True)
    x0, y0 = plan_units.tile_corner(tile)
    with rasterio.open(canopy.PLAN / "ownership" / f"{tile}.tif") as src:
        owner = src.read(1)
    rows, cols = np.nonzero(owner > 0)
    ix, iy = x0 + cols.astype(np.int64), y0 + plan_units.TILE_M - 1 - rows.astype(np.int64)
    rank = owner[rows, cols]
    keys = ix * 2**32 + iy
    covered = np.isin(keys, island_gaps.covered_keys(root, tile, plan))
    ix, iy, rank, keys = ix[covered], iy[covered], rank[covered], keys[covered]
    if not len(ix):
        return write_empty(out, tile)

    to_area = Transformer.from_crs(plan_units.UNIT_CRS, area.CRS_AREA, always_xy=True)
    ax, ay = to_area.transform(ix + 0.5, iy + 0.5)
    ax, ay = np.asarray(ax), np.asarray(ay)
    forest = np.isin(gc.sample_window(area.one("ccap", "*_32161.tif"), ax, ay), area.CCAP_FOREST)
    ix, iy, rank, keys, ax, ay = (a[forest] for a in (ix, iy, rank, keys, ax, ay))
    if not len(ix):
        return write_empty(out, tile)

    zones, zone_names = area.zone_grid()
    stratum = np.array([STRATA.get(zone_names[z], "other") for z in range(len(zone_names))])[zones.sample(ax, ay)]
    values = {"ppt_mm": gc.sample_window(area.one("prism", "*_ppt_*_32161.tif"), ax, ay) * 0.01,
              "tmax_c": gc.sample_window(area.one("prism", "*_tmax_*_32161.tif"), ax, ay) * 0.01,
              "gust_ms": gc.sample_window(area.one("maria_gust_topo", "*_32161.tif"), ax, ay) * gc.MPH_TO_MS,
              "helmer": gc.sample_window(area.one("helmer_formations", "*_32161.tif"), ax, ay)}
    campaign_of = pd.read_csv(canopy.PLAN / "pairs.csv").set_index("rank")["campaign_a"]
    r = plan_units.TILE_M + gc.BUFFER_M - 1 - (iy - y0)
    c = gc.BUFFER_M + (ix - x0)
    for key in ("elev_m", "slope_deg", "chm_m"):
        values[key] = np.full(len(ix), np.nan)
    for rk in np.unique(rank):
        here = rank == rk
        for product, key in (("DTM", "elev_m"), ("slope", "slope_deg"), ("CHM", "chm_m")):
            try:
                mosaic = gc.gliht_mosaic(campaign_of.get(int(rk)), product, x0, y0)
            except Exception as error:  # noqa: BLE001  (a missing product leaves NaN)
                canopy.stamp(f"{tile}: no {product} for rank {rk}: {error}")
                continue
            values[key][here] = mosaic[r[here], c[here]]

    flags = {k: np.isin(keys, gap_keys(root, tile, t, m)) for k, (t, m) in FLAGS.items()}
    frame = pd.DataFrame({"stratum": stratum, "forest": 1, **{k: v.astype(np.int64) for k, v in flags.items()}})
    parts = []
    for name in VARIABLES:
        v = values[name].astype(np.float64)
        ok = np.isfinite(v)
        b = v[ok].astype(np.int64) if name == "helmer" else bin_index(name, v[ok])
        counts = frame[ok].assign(bin=b).groupby(["stratum", "bin"], as_index=False).sum()
        counts["variable"] = name
        counts["bin_lower"] = counts.bin if name == "helmer" else bin_lower(name, counts.bin)
        parts.append(counts.drop(columns="bin"))
    pd.concat(parts, ignore_index=True).to_parquet(out / f"{tile}.parquet", index=False)

    unit = frame.copy()
    for name in BINS:
        v = values[name].astype(np.float64)
        unit[f"{name}_sum"] = np.where(np.isfinite(v), v, 0.0)
        unit[f"{name}_n"] = np.isfinite(v).astype(np.int64)
    unit = unit.groupby("stratum", as_index=False).sum()
    unit.insert(0, "tile", tile)
    unit.to_parquet(out / f"{tile}_units.parquet", index=False)
    canopy.write_json(out / f"{tile}.json", {"tile": tile, "forest_columns": int(len(ix)),
                                             "gap_columns": {k: int(v.sum()) for k, v in flags.items()},
                                             "commit": gc.commit(), "version": VERSION})
    canopy.stamp(f"{tile}: {len(ix):,} covered forest columns; " +
                 ", ".join(f"{k} {int(v.sum()):,}" for k, v in flags.items()))


def current(marker):
    return marker.is_file() and json.loads(marker.read_text()).get("version", 0) >= VERSION


def tile_done(tile, root=None):
    return current(out_dir(root) / "tiles" / f"{tile}.json")


def combine():
    root = island_gaps.run_dir()
    tiles = out_dir(root) / "tiles"
    markers = sorted(tiles.glob("E*_N*.json"))
    missing = [m.stem for m in markers if not current(m)]
    if missing:
        raise SystemExit(f"{len(missing)} tiles from an older version, e.g. {missing[:3]}")
    gaps = list(FLAGS)
    bins = pd.concat([pd.read_parquet(tiles / f"{m.stem}.parquet") for m in markers], ignore_index=True)
    bins = bins.groupby(["variable", "stratum", "bin_lower"], as_index=False)[["forest"] + gaps].sum()
    bins = bins.rename(columns={"forest": "forest_ha", **{g: f"{g}_ha" for g in gaps}})
    for col in [c for c in bins if c.endswith("_ha")]:
        bins[col] = bins[col] / 1e4
    units = pd.concat([pd.read_parquet(tiles / f"{m.stem}_units.parquet") for m in markers], ignore_index=True)
    env = units[["tile", "stratum"]].copy()
    env["forest_ha"] = units.forest / 1e4
    for g in gaps:
        env[f"gap_fraction_{g[4:]}"] = units[g] / units.forest
    for name in BINS:
        env[name] = units[f"{name}_sum"] / units[f"{name}_n"].where(units[f"{name}_n"] > 0)
    analysis = root / "analysis"
    analysis.mkdir(parents=True, exist_ok=True)
    bins.to_csv(analysis / "forest_bins.csv", index=False)
    env.to_csv(analysis / "unit_env.csv", index=False)
    canopy.write_json(out_dir(root) / "forest_bins.json", {"tiles": len(markers), "version": VERSION,
                                                           "commit": gc.commit(), "bins": BINS})
    total = units.groupby("stratum")[["forest"] + gaps].sum()
    total.loc["all"] = total.sum()
    for g in gaps:
        total[f"{g[4:]}_fraction"] = total[g] / total.forest
    total[["forest"] + gaps] = total[["forest"] + gaps] / 1e4  # columns -> ha
    print(f"{len(markers)} tiles\n{total.round(3).to_string()}")


def combine_done(root=None):
    return current(out_dir(root) / "forest_bins.json")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="command", required=True)
    t = sub.add_parser("tile")
    t.add_argument("--tile", required=True)
    sub.add_parser("combine")
    a = p.parse_args()
    if a.command == "tile":
        tile_counts(a.tile)
    else:
        combine()


if __name__ == "__main__":
    main()
