## ---------------------------------------------------------------------------
## AGU 2026 talk: the small data bundle behind scripts/14_agu_talk_figures.R (2026-12-01).
## Run on the server, where the island run lives; copy the bundle to a laptop and run 14 there.
##
##   module load R/4.5.2
##   Rscript scripts/14a_agu_figure_data.R      # from the repo root; about a minute
##
## Writes $PR_GAPS_DATA/figures/agu2026_results/data/ (a few MB) and, beside it,
## agu2026_figure_data.zip holding that folder. Every table is already summarised: no gap
## lists, rasters or point clouds. Definitions as in 14's header: 3 m gaps, xmin 10 m2.
##
##   meta.csv              run, commit, date, xmin, which matched folders were used
##   island_forest.csv     island C-CAP 2010 forest per stratum (python/island_forest.py)
##   covered.csv           covered C-CAP forest per stratum (gap_area.csv, 3 m rows)
##   strata_gaps.csv       per stratum: gaps >= 10 m2 and their in-forest area
##   units.csv             1 km tile x stratum: forest, gap area and fraction of gaps >= 10 m2
##                         (R/fits/unit_gapfrac.R)
##   tiles.csv             per tile: covered forest and its main stratum (unit_env.csv)
##   helmer.csv            per Helmer code: name, covered forest, gap area of gaps >= 10 m2
##   forest_bins.csv       per variable x stratum x bin: forest and gap area (forest_bins.py)
##   alpha_stratum.csv, compare_all.csv           fits/xmin_10 (07)
##   matched_type.csv, matched_gradient.csv       09 and 11 (the _gf10 versions if present)
##   alpha_units.csv       per unit alpha (>= 100 gaps) and the gap fraction 09 bins it by
##   alpha_gradient_stratum.csv                   15: alpha per gradient quintile per stratum
##   ccdf.csv              empirical CCDF of gap sizes >= 10 m2, thinned to ~0.01 log10 steps
##   ccdf_1m.csv           the same for every 3 m gap (>= 1 m2), thinned (S4)
##   gsfd_scales.csv       power-law alpha at the branch, crown and stand xmins of
##                         Fischer et al. 2026 (Nat. Ecol. Evol., Fig. 3b): 1 m2, 20 m2 and the
##                         midpoint of the median and 95th percentile of gap sizes; plus
##                         "large stand" = 311 m2, the KS-selected xmin (fits/xmin.txt) (S4)
##   ccdf_stratum20.csv    per forest type and all forest: CCDF of gaps >= 20 m2, conditional
##                         on >= 20 m2, thinned (S5)
##   alpha_stratum20.csv   power-law alpha per forest type at the crown xmin 20 m2, 95% tile
##                         bootstrap (S5)
##   alpha_units_scales.csv  per unit (1 km tile x forest type, >= 20 ha forest): power-law
##                         alpha at each S4 xmin (branch, crown, stand, large stand), units with
##                         >= 50 gaps at that xmin (S6)
##   gap_counts_units.csv, gap_counts_strata.csv  number (n_) and area in m2 (a_) of gaps >= 1,
##                         20, 88 and 311 m2 per unit (units of alpha_units.csv) and per forest
##                         type (all its gaps) (S7, S7b)
##   alpha_stratum100.csv  power-law alpha per forest type and all forest from xmin 100 m2,
##                         with each type's largest gap and the share of all gaps >= 100 m2 (S5c)
##   size_class_fits.csv   discrete power law bounded to each S4a size class (lo..hi m2), fitted
##                         to that class's gaps only; p_lo, p_hi = share of all gaps >= lo, > hi (S4e)
##   freq_1m.csv           probability per m2 of every 3 m gap size, 0.1-log10 bins (S4f)
##   alpha_units100.csv    per unit power-law alpha from xmin 100 m2, units with >= 50 such gaps (S6b)
##   size_class_open_fits.csv  power law fitted to all gaps >= each S4a class's lower edge (S4h)
##   gap_area_classes.csv  number and total area (ha) of gaps per size class: branch 1-20 m2,
##                         crown 20-100 m2, stand 100-900 m2, large stand >= 900 m2; per
##                         forest type and all (S4c)
##   lfdp_quadrat_fit_stats.csv                   derived/validation/lfdp
##   boundary.gpkg, zones.gpkg                    island outline, Holdridge strata (simplified 20 m)
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(sf) })
sf_use_s2(FALSE)
source(file.path("R", "fits", "size_models.R"))
source(file.path("R", "fits", "unit_gapfrac.R"))

RUN  <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
XMIN <- 10
ZONES <- c("Subtropical Dry Forest" = "dry", "Subtropical Moist Forest" = "moist",
           "Subtropical Wet Forest" = "wet", "Subtropical Rain Forest" = "wet",
           "Lower Montane Wet Forest" = "montane", "Lower Montane Rain Forest" = "montane")
dir_in <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
fits   <- file.path(dir_in, "fits")
out    <- file.path(DATA, "figures", "agu2026_results", "data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
put <- function(d, name) { fwrite(d, file.path(out, name)); cat(sprintf("%-28s %7d rows\n", name, nrow(d))) }
pick <- function(base) {
  gf <- file.path(fits, paste0(base, "_gf10"))
  if (file.exists(file.path(gf, "matched.csv"))) list(dir = gf, gf10 = TRUE) else list(dir = file.path(fits, base), gf10 = FALSE)
}

g <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("stratum", "helmer_code", "footprint_area_m2", "forest_ccap_frac"))
g <- g[footprint_area_m2 >= XMIN][, a_ha := footprint_area_m2 * forest_ccap_frac / 1e4]

put(fread(file.path(dir_in, "island_forest.csv")), "island_forest.csv")
put(fread(file.path(dir_in, "gap_area.csv"))[threshold_m == 3, .(stratum, covered_ha = forest_ccap_covered_ha)], "covered.csv")
put(g[, .(gaps = .N, gap_ha = sum(a_ha)), by = stratum], "strata_gaps.csv")
put(read_unit_gapfrac(dir_in, XMIN)[, .(tile, stratum, forest_ccap_ha, gap_ha, gap_fraction)], "units.csv")
put(fread(file.path(dir_in, "unit_env.csv"))[, .(forest_ha = sum(forest_ha), stratum = stratum[which.max(forest_ha)]), by = tile],
    "tiles.csv")

fb <- fread(file.path(dir_in, "forest_bins.csv"))
nm <- local({
  f <- Sys.glob(file.path(DATA, "interim", "covariates", "helmer_formations", "*class_list*.txt"))
  if (!length(f)) NULL else { x <- fread(f[1], sep = "\t", quote = ""); setNames(as.character(x$Class_name), x$Class_number) }
})
helm <- g[, .(gap_ha = sum(a_ha)), by = .(code = helmer_code)][fb[variable == "helmer", .(forest_ha = sum(forest_ha)), by = .(code = bin_lower)], on = "code"]
helm[is.na(gap_ha), gap_ha := 0][, name := if (is.null(nm)) as.character(code) else nm[as.character(code)]]
put(helm, "helmer.csv")
put(fb[variable != "helmer"], "forest_bins.csv")

put(fread(file.path(fits, "xmin_10", "alpha_stratum.csv")), "alpha_stratum.csv")
put(fread(file.path(fits, "xmin_10", "compare_all.csv")), "compare_all.csv")
typ <- pick("gapfrac_xmin_10"); grad <- pick("gradient_gapfrac_xmin_10")
put(fread(file.path(typ$dir, "matched.csv")), "matched_type.csv")
put(fread(file.path(grad$dir, "matched.csv")), "matched_gradient.csv")
put(fread(file.path(typ$dir, "units.csv")), "alpha_units.csv")
put(fread(file.path(fits, "gradient_stratum_xmin_10", "alpha.csv")), "alpha_gradient_stratum.csv")

t <- make_tail(round(g$footprint_area_m2), XMIN, TRUE)
cc <- data.table(x = t$x, p = rev(cumsum(rev(t$w))) / t$n)
put(cc[unique(c(which(!duplicated(round(log10(x), 2))), .N))], "ccdf.csv")
## S4: all 3 m gaps (>= 1 m2); xmin per scale, as the user defined them (2026-12-04)
s_all <- round(fread(file.path(dir_in, "gaps_3m.csv"), select = "footprint_area_m2")$footprint_area_m2)
t1 <- make_tail(s_all, 1, TRUE)
c1 <- data.table(x = t1$x, p = rev(cumsum(rev(t1$w))) / t1$n)
put(c1[unique(c(which(!duplicated(round(log10(x), 2))), .N))], "ccdf_1m.csv")
stand <- (median(s_all) + quantile(s_all, 0.95, names = FALSE)) / 2
put(rbindlist(lapply(list(c("branch", 1), c("crown", 20), c("stand", ceiling(stand)), c("large stand", 311)), function(v) {
  xm <- as.numeric(v[2]); t <- make_tail(s_all, xm, TRUE)
  data.table(scale = v[1], xmin = xm, alpha = fit_model(models$power_law, t)$par[["alpha"]], n_tail = t$n,
             p_xmin = t$n / length(s_all), median = median(s_all), p95 = quantile(s_all, 0.95, names = FALSE))
})), "gsfd_scales.csv")
## S4e: power law fitted within each S4a size class (user, 2026-12-05): a discrete power law
## bounded to the class, p(k) = k^-alpha / sum_{j=lo..hi} j^-alpha for lo <= k <= hi, fitted by
## exact maximum likelihood to that class's gaps only.
## p_lo / p_hi = share of all gaps >= lo / > hi, so the plotted line meets S4a's points at both ends.
fit_bounded <- function(x, lo, hi) {
  tb <- tabulate(x - lo + 1L, hi - lo + 1L); k <- lo:hi; lk <- log(k); slk <- sum(tb * lk); n <- sum(tb)
  nll <- function(a) a * slk + n * log(sum(exp(-a * lk)))
  optimize(nll, c(0.01, 6), tol = 1e-8)$minimum
}
CL <- data.table(class = c("branch", "crown", "stand", "large stand"), lo = c(1L, 20L, 100L, 900L),
                 hi = c(19L, 99L, 899L, as.integer(max(s_all))))
## Large stand is open-ended: no upper bound (hi = NA), the usual power law from 900 m2
## (make_tail / fit_model as S4). Capping it at the largest gap bends the fitted line down there.
put(CL[, { x <- as.integer(s_all[s_all >= lo & s_all <= hi])
  .(alpha = if (class == "large stand") fit_model(models$power_law, make_tail(x, lo, TRUE))$par[["alpha"]] else fit_bounded(x, lo, hi),
    n = length(x), p_lo = mean(s_all >= lo), p_hi = mean(s_all > hi)) }, by = .(class, lo, hi)][class == "large stand", hi := NA],
  "size_class_fits.csv")
## S4f: gap size frequency of every 3 m gap (user, 2026-12-05): probability per m2 in log bins
## of 0.1 log10 on integer edges (single sizes at the small end), = count / (N x bin width).
ed <- unique(round(10^seq(0, log10(max(s_all)) + 0.1, by = 0.1))); ed[length(ed)] <- max(s_all) + 1L
put(data.table(lo = head(ed, -1), hi = tail(ed, -1) - 1L)[, n := tabulate(findInterval(s_all, ed), length(ed) - 1L)][
  n > 0][, `:=`(x = sqrt(lo * hi), dens = n / (length(s_all) * (hi - lo + 1)))], "freq_1m.csv")
## S4h: open-ended power law from each S4a class's lower edge, fitted to every gap >= it
## (user, 2026-12-05); as S4's fits. p_lo = share of all gaps >= lo.
put(CL[, .(alpha = fit_model(models$power_law, make_tail(s_all, lo, TRUE))$par[["alpha"]],
           n = sum(s_all >= lo), p_lo = mean(s_all >= lo)), by = .(class, lo)], "size_class_open_fits.csv")
## S5: per forest type at the crown xmin (user, 2026-12-04); all gaps of each stratum, as 07
X20 <- 20; N_BOOT <- 200; set.seed(20170920)
g20 <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2"))[, size := round(footprint_area_m2)][size >= X20]
g20 <- rbind(g20[stratum %in% names(table(ZONES))], copy(g20)[, stratum := "all"])
a20 <- function(x) fit_model(models$power_law, make_tail(x, X20, TRUE))$par[["alpha"]]
put(g20[, {
  bt <- split(size, tile); tl <- names(bt)
  reps <- vapply(seq_len(N_BOOT), function(i) a20(unlist(bt[sample(tl, length(tl), replace = TRUE)], use.names = FALSE)), numeric(1))
  .(xmin = X20, alpha = a20(size), lo = quantile(reps, 0.025, names = FALSE), hi = quantile(reps, 0.975, names = FALSE),
    n_tail = .N, n_tiles = length(tl))
}, by = stratum], "alpha_stratum20.csv")
put(g20[, {
  t <- make_tail(size, X20, TRUE); d <- data.table(x = t$x, p = rev(cumsum(rev(t$w))) / t$n)
  d[unique(c(which(!duplicated(round(log10(x), 2))), .N))]
}, by = stratum], "ccdf_stratum20.csv")
## S5c: power law per forest type from xmin 100 m2 (user, 2026-12-05); all gaps of each
## stratum, as S5; no bootstrap (no CIs on the figure). p_xmin_all = share of all gaps >= 100 m2,
## where every line is anchored on S4's points; xmax = the type's largest gap.
X100 <- 100
put(g20[size >= X100, .(xmin = X100, alpha = fit_model(models$power_law, make_tail(size, X100, TRUE))$par[["alpha"]],
                        n_tail = .N, xmax = max(size), p_xmin_all = mean(s_all >= X100)), by = stratum], "alpha_stratum100.csv")
## S6: per-unit alpha at the four S4 xmins (user, 2026-12-04); island-wide xmins, as S4
scales <- fread(file.path(out, "gsfd_scales.csv"))
gu <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2"))[, size := round(footprint_area_m2)]
uu <- read_unit_gapfrac(dir_in, 0)[stratum %in% names(table(ZONES)) & forest_ccap_ha >= 20, .(tile, stratum)]
gu <- gu[uu, on = .(tile, stratum), nomatch = 0]
put(rbindlist(lapply(seq_len(nrow(scales)), function(i) {
  xm <- scales$xmin[i]
  gu[size >= xm, if (.N >= 50) .(n_tail = .N, alpha = fit_model(models$power_law, make_tail(size, xm, TRUE))$par[["alpha"]]),
     by = .(tile, stratum)][, `:=`(scale = scales$scale[i], xmin = xm)]
})), "alpha_units_scales.csv")
## S6b: per-unit alpha from xmin 100 m2 (user, 2026-12-05); same units and >= 50 gaps rule as S6
put(gu[size >= 100, if (.N >= 50) .(n_tail = .N, alpha = fit_model(models$power_law, make_tail(size, 100, TRUE))$par[["alpha"]]),
       by = .(tile, stratum)], "alpha_units100.csv")
## S7: share of gaps >= the crown, stand and large-stand xmins (user, 2026-12-04)
cnt <- function(d, by) d[, c(list(n_1 = .N, a_1 = sum(footprint_area_m2)),
                             setNames(lapply(scales$xmin[-1], function(x) sum(size >= x)), paste0("n_", scales$xmin[-1])),
                             setNames(lapply(scales$xmin[-1], function(x) sum(footprint_area_m2[size >= x])), paste0("a_", scales$xmin[-1]))),
                         by = by]
ga <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2"))[, size := round(footprint_area_m2)]
put(cnt(ga[fread(file.path(out, "alpha_units.csv"))[, .(tile, stratum)], on = .(tile, stratum), nomatch = 0], c("tile", "stratum")),
    "gap_counts_units.csv")
put(cnt(rbind(ga[stratum %in% names(table(ZONES))], copy(ga)[, stratum := "all"]), "stratum"), "gap_counts_strata.csv")
## S4c: total gap area in the branch (1-20 m2), crown (20-100 m2), stand (100-900 m2) and
## large stand (>= 900 m2, user 2026-12-05) classes
## of S4a, every 3 m gap (as S4a); per forest type and all forest (user, 2026-12-05)
gc <- rbind(ga[stratum %in% names(table(ZONES))], copy(ga)[, stratum := "all"])
gc[, class := fifelse(size < 20, "branch", fifelse(size < 100, "crown", fifelse(size < 900, "stand", "large stand")))]
put(gc[, .(n = .N, area_ha = sum(footprint_area_m2) / 1e4), by = .(stratum, class)][order(stratum, class)], "gap_area_classes.csv")
put(fread(file.path("derived", "validation", "lfdp", "quadrat_fit_stats.csv")), "lfdp_quadrat_fit_stats.csv")

commit <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA_character_)
put(data.table(name = c("run", "commit", "made", "xmin", "n_tail", "tail_lo", "gf10_type", "gf10_gradient"),
               value = c(RUN, commit, format(Sys.time(), "%Y-%m-%d %H:%M"), XMIN, t$n, t$lo, typ$gf10, grad$gf10)), "meta.csv")

boundary <- st_read(file.path(DATA, "interim", "boundary", "pr_main_island.gpkg"), quiet = TRUE) |> st_union() |>
  st_simplify(dTolerance = 20)
zones <- st_read(Sys.glob(file.path(DATA, "interim", "covariates", "holdridge", "*.gpkg"))[1], quiet = TRUE)
zones$stratum <- ZONES[zones$LifeZonesDesc]
zones <- zones[!is.na(zones$stratum), ] |> st_make_valid()
zones <- aggregate(zones["stratum"], by = list(s = zones$stratum), FUN = function(x) x[1])
zones <- suppressWarnings(st_intersection(zones, boundary)) |> st_simplify(dTolerance = 20)
st_write(st_sf(geometry = boundary), file.path(out, "boundary.gpkg"), delete_dsn = TRUE, quiet = TRUE)
st_write(zones[, "s"], file.path(out, "zones.gpkg"), delete_dsn = TRUE, quiet = TRUE)

zip_path <- file.path(dirname(out), "agu2026_figure_data.zip")
unlink(zip_path)
old <- setwd(dirname(out)); utils::zip(zip_path, "data", flags = "-rq9X"); setwd(old)
cat(sprintf("bundle: %s (%.1f MB zipped)\n", out, file.size(zip_path) / 1e6))
