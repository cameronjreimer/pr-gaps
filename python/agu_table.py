"""AGU draft, steps 0 and 1 (docs/agu-analysis-plan.md): the analysis table and gap area.

    python python/agu_table.py table --threshold 3    # analysis/gaps_3m.csv
    python python/agu_table.py area --threshold 2 3   # analysis/gap_area.csv
    python python/agu_table.py tiles --threshold 3    # analysis/tile_gapfrac_3m.csv
    python python/agu_table.py helmer --threshold 2 3 # analysis/gap_area_helmer.csv
    python python/agu_table.py gust --threshold 2 3   # analysis/tile_gust.csv (needs tiles at each T)

Reads the island run (island_gaps.run_dir()), its covariates/<T>/gaps_covariates.parquet
(gap_covariates.py) and the plan's area accounting (runs/canopy/area/<id>/areas.csv).
Light on purpose: no CloudComPy import, runs on a login node in seconds.

table: gaps with forest_ccap_frac >= 0.5 (ADR 007), with stratum (Holdridge grouped as in
ADR 009's windows), the 1 km tile of the volume centroid (bootstrap blocks), is_largest
(footprint >= 25 ha) and the QC / edge flags.

area: gap area = sum over all gaps of footprint x C-CAP forest fraction (the column-level
mask, the same rule as the denominator), over the C-CAP forest covered by both flights
(forest_ccap_ha). Island-wide and per stratum. Columns holding two gaps at different
heights count twice, so the area is a slight overestimate; the kept-gap area (objects
passing the 0.5 rule) is given alongside.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

DATA = Path(os.environ.get("PR_GAPS_DATA") or "/ibstorage/cam/G-LiHT/data")
PLAN = Path(os.environ.get("PR_GAPS_PLAN") or DATA / "interim" / "work_units")
RUN = os.environ.get("PR_GAPS_ISLAND_RUN") or "df81889aa38eecef"
ROOT = DATA / "runs" / "canopy" / "island" / RUN
OUT = ROOT / "analysis"
KEEP_FOREST = 0.5
LARGEST_M2 = 25 * 10_000
STRATA = {
    "Subtropical Dry Forest": "dry",
    "Subtropical Moist Forest": "moist",
    "Subtropical Wet Forest": "wet",
    "Subtropical Rain Forest": "wet",
    "Lower Montane Wet Forest": "montane",
    "Lower Montane Rain Forest": "montane",
}
GAP_COLUMNS = ["object_id", "footprint_area_m2", "voxel_volume_m3", "n_points", "mean_c2c_m",
               "mean_hag_m", "max_hag_m", "volume_centroid_x", "volume_centroid_y", "main_pair_rank",
               "main_pair_flagged", "touches_coverage_edge", "crosses_pair_border"]
COV_COLUMNS = ["object_id", "forest_ccap_frac", "holdridge", "elev_m", "ppt_mm", "tmax_c", "slope_deg",
               "chm_mean_m", "helmer_code", "helmer", "maria_gust_mean_ms", "maria_gust_max_ms"]


def label(t):
    return f"{t:g}m"


def joined(threshold):
    name = label(threshold)
    cov = ROOT / "covariates" / name / "gaps_covariates.parquet"
    if not cov.is_file():
        raise SystemExit(f"No {cov}: run gap_covariates.py with PR_GAPS_COV_THRESHOLD={threshold:g} first")
    gaps = pd.read_parquet(ROOT / "gaps" / name / "gaps.parquet", columns=GAP_COLUMNS)
    # Covariate tables written before COV_VERSION 2 lack the gust (and maybe helmer) columns.
    have = set(pq.read_schema(cov).names)
    gaps = gaps.merge(pd.read_parquet(cov, columns=[c for c in COV_COLUMNS if c in have]),
                      on="object_id", how="left", validate="1:1")
    gaps["stratum"] = gaps.holdridge.map(STRATA).fillna("other")
    if "helmer_code" in gaps and "helmer" not in gaps:  # covariates combined without the class list
        gaps["helmer"] = gaps.helmer_code.map(helmer_names())
    return gaps


def helmer_names():
    """Helmer class number -> name (the class list in interim/covariates/helmer_formations/)."""
    lists = sorted((DATA / "interim" / "covariates" / "helmer_formations").glob("*class_list*.txt"))
    if not lists:
        return {}
    classes = pd.read_csv(lists[0], sep="\t", quoting=3)
    return dict(zip(classes.Class_number.astype(float), classes.Class_name.astype(str)))


def table(threshold):
    gaps = joined(threshold)
    kept = gaps[gaps.forest_ccap_frac >= KEEP_FOREST].copy()
    kept["tile"] = ["E%04d_N%04d" % (x, y) for x, y in
                    zip(np.floor(kept.volume_centroid_x / 1000).astype(int),
                        np.floor(kept.volume_centroid_y / 1000).astype(int))]
    kept["is_largest"] = kept.footprint_area_m2 >= LARGEST_M2
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"gaps_{label(threshold)}.csv"
    kept.drop(columns=["volume_centroid_x", "volume_centroid_y"]).to_csv(path, index=False)
    counts = kept.stratum.value_counts().to_dict()
    record = {"threshold_m": threshold, "run": RUN, "gaps_all": int(len(gaps)), "gaps_kept": int(len(kept)),
              "keep_rule": f"forest_ccap_frac >= {KEEP_FOREST}", "largest_m2": LARGEST_M2,
              "n_largest": int(kept.is_largest.sum()), "by_stratum": counts}
    (OUT / f"gaps_{label(threshold)}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


def area_table():
    plan_sha = hashlib.sha256((PLAN / "plan.json").read_bytes()).hexdigest()
    for marker in (DATA / "runs" / "canopy" / "area").glob("*/area.json"):
        if json.loads(marker.read_text()).get("plan_sha256") == plan_sha:
            return pd.read_csv(marker.parent / "areas.csv")
    raise SystemExit("No area accounting for this plan")


def area(thresholds):
    areas = area_table()
    areas["stratum"] = areas.forest_type.map(STRATA).fillna("other")
    denom = areas.groupby("stratum")[["covered_ha", "forest_ccap_ha"]].sum()
    denom.loc["all"] = denom.sum()
    rows = []
    for t in thresholds:
        gaps = joined(t)
        gaps["forest_m2"] = gaps.footprint_area_m2 * gaps.forest_ccap_frac
        kept = gaps.forest_ccap_frac >= KEEP_FOREST
        for stratum, g in [("all", gaps)] + list(gaps.groupby("stratum")):
            k = kept[g.index]
            gap_ha = g.forest_m2.sum() / 1e4
            forest_ha = denom.forest_ccap_ha.get(stratum, np.nan)
            rows.append({"threshold_m": t, "stratum": stratum, "gaps": len(g), "gaps_kept": int(k.sum()),
                         "gap_footprint_ha": g.footprint_area_m2.sum() / 1e4,
                         "gap_area_in_forest_ha": gap_ha,
                         "kept_gap_area_ha": g.footprint_area_m2[k].sum() / 1e4,
                         "forest_ccap_covered_ha": forest_ha,
                         "gap_fraction_of_forest": gap_ha / forest_ha if forest_ha else np.nan})
    out = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "gap_area.csv", index=False)
    show = out.copy()
    for c in ("gap_footprint_ha", "gap_area_in_forest_ha", "kept_gap_area_ha", "forest_ccap_covered_ha"):
        show[c] = show[c].round(0)
    show["gap_fraction_of_forest"] = (show.gap_fraction_of_forest * 100).round(2)
    print(show.to_string(index=False))


def tiles(threshold):
    """Gap fraction per 1 km tile x stratum (the units of scripts/09_alpha_vs_gapfrac.R).

    Same rule as area(): gap area = footprint x C-CAP forest fraction over all gaps, each
    gap assigned to the tile of its volume centroid and to its own stratum (Holdridge mode),
    over the C-CAP forest covered by both flights in that tile and stratum (areas_by_unit.csv,
    units summed per tile). A gap crossing a tile border counts wholly in its centroid tile.
    """
    plan_sha = hashlib.sha256((PLAN / "plan.json").read_bytes()).hexdigest()
    by_unit = None
    for marker in (DATA / "runs" / "canopy" / "area").glob("*/area.json"):
        if json.loads(marker.read_text()).get("plan_sha256") == plan_sha:
            by_unit = pd.read_csv(marker.parent / "areas_by_unit.csv")
    if by_unit is None:
        raise SystemExit("No area accounting for this plan")
    by_unit["tile"] = by_unit.unit.str.slice(0, 11)
    by_unit["stratum"] = by_unit.forest_type.map(STRATA).fillna("other")
    forest = by_unit.groupby(["tile", "stratum"]).forest_ccap_ha.sum().rename("forest_ccap_ha")
    gaps = joined(threshold)
    gaps["tile"] = ["E%04d_N%04d" % (x, y) for x, y in
                    zip(np.floor(gaps.volume_centroid_x / 1000).astype(int),
                        np.floor(gaps.volume_centroid_y / 1000).astype(int))]
    gaps["gap_ha"] = gaps.footprint_area_m2 * gaps.forest_ccap_frac / 1e4
    gap = gaps.groupby(["tile", "stratum"]).gap_ha.sum()
    out = pd.concat([forest, gap], axis=1).fillna({"gap_ha": 0.0}).reset_index()
    out["gap_fraction"] = out.gap_ha / out.forest_ccap_ha
    out = out[out.forest_ccap_ha > 0]
    path = OUT / f"tile_gapfrac_{label(threshold)}.csv"
    out.to_csv(path, index=False)
    print(f"{path}: {len(out)} tile x stratum units")
    print(out.groupby("stratum").gap_fraction.describe().round(3).to_string())


def helmer(thresholds):
    """Gap area and gap fraction per Helmer formation, over the C-CAP forest covered by both
    flights in that formation (areas_by_helmer.csv from area.py). Same rule as area()."""
    plan_sha = hashlib.sha256((PLAN / "plan.json").read_bytes()).hexdigest()
    path = None
    for marker in (DATA / "runs" / "canopy" / "area").glob("*/area.json"):
        if json.loads(marker.read_text()).get("plan_sha256") == plan_sha:
            path = marker.parent / "areas_by_helmer.csv"
    if path is None or not path.is_file():
        raise SystemExit("No areas_by_helmer.csv: rerun python/area.py")
    names = helmer_names()
    forest = pd.read_csv(path).groupby("helmer_code")[["covered_ha", "forest_ccap_ha"]].sum()
    out = forest.copy()
    for t in thresholds:
        gaps = joined(t)
        gaps["gap_ha"] = gaps.footprint_area_m2 * gaps.forest_ccap_frac / 1e4
        out[f"gap_ha_{label(t)}"] = gaps.groupby("helmer_code").gap_ha.sum()
        out[f"gap_fraction_{label(t)}"] = out[f"gap_ha_{label(t)}"] / out.forest_ccap_ha
    out.index = out.index.astype(float)
    out.insert(0, "helmer", out.index.map(names))
    out = out.sort_values("forest_ccap_ha", ascending=False).reset_index()
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT / "gap_area_helmer.csv", index=False)
    print(out.round(3).to_string(index=False))


def tile_gust(thresholds):
    """Maria peak gust over the C-CAP forest of each 1 km tile, beside the tile's gap fraction.

    Unit = tile (all strata pooled; stratum = the one with most forest). Gust is averaged over
    C-CAP forest cells on a 10 m grid of the tile, so every forest cell counts, not only gap
    columns (a gap-weighted mean would favour the damaged ground). Coverage within the tile
    is not applied; gap fraction comes from tiles() (forest covered by both flights).
    """
    import rasterio
    from pyproj import Transformer

    frac = None
    for t in thresholds:
        path = OUT / f"tile_gapfrac_{label(t)}.csv"
        if not path.is_file():
            raise SystemExit(f"No {path}: run `agu_table.py tiles --threshold {t:g}` first")
        f = pd.read_csv(path)
        by_tile = f.groupby("tile")[["forest_ccap_ha", "gap_ha"]].sum()
        by_tile[f"gap_fraction_{label(t)}"] = by_tile.gap_ha / by_tile.forest_ccap_ha
        if frac is None:
            dom = f.sort_values("forest_ccap_ha").drop_duplicates("tile", keep="last").set_index("tile").stratum
            frac = by_tile[["forest_ccap_ha"]].assign(stratum=dom)
        frac[f"gap_fraction_{label(t)}"] = by_tile[f"gap_fraction_{label(t)}"]
    covariates = DATA / "interim" / "covariates"
    grids = {}
    for key, folder in (("ccap", "ccap"), ("gust", "maria_gust_topo")):
        with rasterio.open(sorted((covariates / folder).glob("*_32161.tif"))[0]) as src:
            values = src.read(1).astype(np.float64)
            if src.nodata is not None:
                values[values == src.nodata] = np.nan
            grids[key] = (values, ~src.transform)
    to_area = Transformer.from_crs("EPSG:32620", "EPSG:32161", always_xy=True)
    offsets = np.arange(5, 1000, 10.0)
    gx, gy = np.meshgrid(offsets, offsets)
    rows = []
    for tile in frac.index:
        east, north = tile.split("_")
        x, y = to_area.transform(int(east[1:]) * 1000 + gx.ravel(), int(north[1:]) * 1000 + gy.ravel())
        sampled = {}
        for key, (values, inverse) in grids.items():
            col, row = inverse * (np.asarray(x), np.asarray(y))
            col, row = np.floor(col).astype(np.int64), np.floor(row).astype(np.int64)
            ok = (row >= 0) & (row < values.shape[0]) & (col >= 0) & (col < values.shape[1])
            v = np.full(len(col), np.nan)
            v[ok] = values[row[ok], col[ok]]
            sampled[key] = v
        forest = np.isin(sampled["ccap"], (9, 10, 11, 13, 16)) & np.isfinite(sampled["gust"])
        g = sampled["gust"][forest] * 0.44704  # mph -> m/s
        rows.append({"tile": tile, "gust_mean_ms": g.mean() if len(g) else np.nan,
                     "gust_max_ms": g.max() if len(g) else np.nan, "gust_forest_cells": int(forest.sum())})
    out = frac.join(pd.DataFrame(rows).set_index("tile")).reset_index()
    out.to_csv(OUT / "tile_gust.csv", index=False)
    print(f"{OUT / 'tile_gust.csv'}: {len(out)} tiles")
    print(out.describe().round(3).to_string())


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="command", required=True)
    t = sub.add_parser("table")
    t.add_argument("--threshold", type=float, default=3.0)
    a = sub.add_parser("area")
    a.add_argument("--threshold", type=float, nargs="+", default=[3.0])
    u = sub.add_parser("tiles")
    u.add_argument("--threshold", type=float, default=3.0)
    w = sub.add_parser("gust")
    w.add_argument("--threshold", type=float, nargs="+", default=[2.0, 3.0])
    h = sub.add_parser("helmer")
    h.add_argument("--threshold", type=float, nargs="+", default=[2.0, 3.0])
    args = p.parse_args()
    if args.command == "table":
        table(args.threshold)
    elif args.command == "tiles":
        tiles(args.threshold)
    elif args.command == "helmer":
        helmer(args.threshold)
    elif args.command == "gust":
        tile_gust(args.threshold)
    else:
        area(args.threshold)


if __name__ == "__main__":
    main()
