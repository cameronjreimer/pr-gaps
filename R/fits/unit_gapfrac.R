## ---------------------------------------------------------------------------
## Unit gap fraction (1 km tile x stratum), optionally counting only gaps with a footprint
## >= min_m2 (AGU, 2026-12-01: the talk uses 3 m gaps >= 10 m2 everywhere).
##
## min_m2 = 0: analysis/tile_gapfrac_3m.csv as before (agu_table.py tiles: each whole gap
##   in the tile of its volume centroid; 34 of 762 units differ from per-pixel counts by
##   > 10 points and 5 exceed 100%).
## min_m2 > 0: the per-pixel 3 m gap fraction of analysis/unit_env.csv (python/forest_bins.py)
##   times the share of the unit's in-forest gap area (footprint x forest_ccap_frac,
##   gaps_3m.csv, centroid tiles) in gaps >= min_m2. The share is about 0.93-0.96, so the
##   centroid assignment barely matters there. Units missing from unit_env keep NA.
## ---------------------------------------------------------------------------
read_unit_gapfrac <- function(dir_in, min_m2 = 0) {
  u <- fread(file.path(dir_in, "tile_gapfrac_3m.csv"))
  if (min_m2 <= 0) return(u)
  g <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2", "forest_ccap_frac"))
  s <- g[, .(keep = sum((footprint_area_m2 * forest_ccap_frac)[footprint_area_m2 >= min_m2]) /
                    sum(footprint_area_m2 * forest_ccap_frac)), by = .(tile, stratum)]
  px <- fread(file.path(dir_in, "unit_env.csv"), select = c("tile", "stratum", "gap_fraction_3m"))
  u <- px[s[u, on = .(tile, stratum)], on = .(tile, stratum)]
  u[is.na(keep) | !is.finite(keep), keep := 1]
  u[, gap_fraction := gap_fraction_3m * keep][, gap_ha := gap_fraction * forest_ccap_ha]
  u[, c("keep", "gap_fraction_3m") := NULL][!is.na(gap_fraction)]
}
