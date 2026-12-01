## ---------------------------------------------------------------------------
## Unit gap fraction (1 km tile x stratum) from analysis/tile_gapfrac_3m.csv, optionally
## counting only gaps with a footprint >= min_m2 (AGU, 2026-12-01: the talk uses 3 m gaps
## >= 10 m2 everywhere). Each unit's fraction is scaled by the share of its in-forest gap
## area (footprint x forest_ccap_frac, gaps_3m.csv) that sits in gaps >= min_m2, so the
## tile and stratum assignment of agu_table.py tiles is kept.
## ---------------------------------------------------------------------------
read_unit_gapfrac <- function(dir_in, min_m2 = 0) {
  u <- fread(file.path(dir_in, "tile_gapfrac_3m.csv"))
  if (min_m2 <= 0) return(u)
  g <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2", "forest_ccap_frac"))
  s <- g[, .(keep = sum((footprint_area_m2 * forest_ccap_frac)[footprint_area_m2 >= min_m2]) /
                    sum(footprint_area_m2 * forest_ccap_frac)), by = .(tile, stratum)]
  u <- s[u, on = .(tile, stratum)]
  u[is.na(keep) | !is.finite(keep), keep := 0]
  u[, `:=`(gap_ha = gap_ha * keep, gap_fraction = gap_fraction * keep)][, keep := NULL][]
}
