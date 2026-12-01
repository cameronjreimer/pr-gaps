## ---------------------------------------------------------------------------
## AGU draft: alpha along gradients at matched gap fraction (user, 2026-11-30).
## 07 step 4 bins gaps by gradient; 09 showed alpha falls as gap fraction rises.
## This asks whether the gradient patterns survive at equal amounts of damage.
##
##   module load R/4.5.2
##   AGU_XMIN=10 Rscript scripts/11_alpha_gradient_gapfrac.R   # from the repo root
##
## Reads  analysis/gaps_3m.csv and analysis/tile_gapfrac_3m.csv (as 09)
## Writes analysis/fits/gradient_gapfrac_xmin_<v>/:
##   matched.csv/.png   alpha per gradient quintile within gap-fraction bins, pooled gaps,
##                      95% tile bootstrap (cells need >= 5 tiles and >= 500 gaps);
##                      frac_bin "all" = every unit, the unmatched baseline
##   units.csv          per unit: alpha, gap fraction, median of each gradient
##   model.txt/.png     unit alpha ~ ns(gap fraction) + ns(gradient), weighted by n;
##                      the gradient's partial effect at the median gap fraction
##
## Units, gap fraction and MIN_* are as in 09: a 1 km tile x stratum with >= 20 ha of
## C-CAP forest covered. Gradient quintile breaks are those of 07 (all gaps >= xmin), so
## bins mean the same places as in alpha_gradient.png.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(expint); library(splines) })
source(file.path("R", "fits", "size_models.R"))
source(file.path("R", "fits", "unit_gapfrac.R"))

RUN    <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA   <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
XMIN   <- as.numeric(Sys.getenv("AGU_XMIN", "10"))
N_BOOT <- as.integer(Sys.getenv("AGU_N_BOOT", "200"))
## AGU_GAPFRAC_MIN_M2: unit gap fraction counts only gaps >= this footprint (default 0 = all);
## > 0 adds "_gf<v>" to the output folder (R/fits/unit_gapfrac.R).
GF_MIN <- as.numeric(Sys.getenv("AGU_GAPFRAC_MIN_M2", "0"))
MIN_FOREST_HA <- 20
MIN_TAIL      <- 100
FRAC_BREAKS   <- c(0, 0.1, 0.2, 0.3, 0.4, Inf)
FRAC_LABELS   <- c("0-10%", "10-20%", "20-30%", "30-40%", ">=40%")
STRATA    <- c("dry", "moist", "wet", "montane")
GRADIENTS <- c(elev_m = "Elevation (m)", ppt_mm = "Mean annual rainfall (mm)",
               slope_deg = "Slope (degrees)", chm_mean_m = "Pre-storm canopy height (m)",
               maria_gust_mean_ms = "Maria peak gust (m/s)")
set.seed(20170920)

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", paste0("gradient_gapfrac_xmin_", XMIN, if (GF_MIN > 0) paste0("_gf", GF_MIN) else ""))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

g <- fread(file.path(dir_in, "gaps_3m.csv"))
g[, size := round(footprint_area_m2)]
tail_all <- g[size >= XMIN]
u <- read_unit_gapfrac(dir_in, GF_MIN)[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA]
u[, frac_bin := cut(gap_fraction, FRAC_BREAKS, right = FALSE, labels = FRAC_LABELS)]
tail_g <- tail_all[u[, .(tile, stratum, gap_fraction, frac_bin)], on = .(tile, stratum), nomatch = 0]

alpha_of <- function(sizes, min_n = MIN_TAIL) {
  t <- make_tail(sizes, XMIN, TRUE)
  if (t$n < min_n) return(NA_real_)
  fit_model(models$power_law, t)$par[["alpha"]]
}
boot <- function(d) {
  by_tile <- split(d$size, d$tile); tiles <- names(by_tile)
  reps <- vapply(seq_len(N_BOOT), function(i)
    alpha_of(unlist(by_tile[sample(tiles, length(tiles), replace = TRUE)], use.names = FALSE)), numeric(1))
  data.table(alpha = alpha_of(d$size), lo = quantile(reps, 0.025, na.rm = TRUE),
             hi = quantile(reps, 0.975, na.rm = TRUE), n_tail = nrow(d), n_tiles = length(tiles))
}

## --- Matched: gradient quintile x gap-fraction bin ----------------------------
matched <- rbindlist(lapply(names(GRADIENTS), function(v) {
  breaks <- unique(quantile(tail_all[is.finite(get(v))][[v]], seq(0, 1, 0.2)))
  d <- tail_g[is.finite(get(v))]
  d[, grad_bin := cut(get(v), breaks, include.lowest = TRUE)]
  d[, q := as.integer(grad_bin)]
  med <- d[, .(grad_median = median(get(v))), by = .(q)]
  cells <- d[, if (uniqueN(tile) >= 5 && .N >= 500) boot(.SD), by = .(frac_bin, q)]
  cells <- rbind(cells[, frac_bin := as.character(frac_bin)], d[, boot(.SD), by = .(q)][, frac_bin := "all"], use.names = TRUE)
  cells[med, on = "q", nomatch = 0][, gradient := v]
}))
matched[, frac_bin := factor(frac_bin, levels = c(FRAC_LABELS, "all"))]
setorder(matched, gradient, frac_bin, q)
fwrite(matched, file.path(dir_out, "matched.csv"))

pm <- copy(matched)
pm[, gradient := factor(gradient, levels = names(GRADIENTS), labels = GRADIENTS)]
p <- ggplot(pm, aes(grad_median, alpha, colour = frac_bin, group = frac_bin)) +
  geom_line(aes(linetype = frac_bin == "all"), linewidth = 0.6, show.legend = FALSE) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25) +
  facet_wrap(~gradient, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = c(setNames(rev(viridisLite::viridis(5, end = 0.9)), FRAC_LABELS), all = "grey35"),
                      labels = c(FRAC_LABELS, "all units")) +
  labs(x = "Gradient quintile (median of gaps in the cell)", y = expression(alpha ~ "(95% tile bootstrap)"),
       colour = "Gap fraction\nof the unit",
       title = "Gap size exponent along gradients at similar gap fraction",
       subtitle = sprintf("3 m gaps >= %g m2 in tile x forest-type units (>= %d ha forest); cells >= 5 tiles, >= 500 gaps",
                          XMIN, MIN_FOREST_HA)) + theme_bw(12)
ggsave(file.path(dir_out, "matched.png"), p, width = 12, height = 7, dpi = 200)

## --- Units: alpha ~ gap fraction + gradient ----------------------------------
units <- tail_g[, c(list(n_tail = .N, alpha = alpha_of(size)),
                    lapply(.SD, median, na.rm = TRUE)),
                by = .(tile, stratum, gap_fraction), .SDcols = names(GRADIENTS)][!is.na(alpha)]
fwrite(units, file.path(dir_out, "units.csv"))

sink(file.path(dir_out, "model.txt"))
cat(sprintf("units: %d; xmin = %g m2; weights = gaps >= xmin\n", nrow(units), XMIN))
m0 <- lm(alpha ~ ns(gap_fraction, 3), units, weights = n_tail)
cat(sprintf("R2 gap fraction only = %.3f\n\n", summary(m0)$r.squared))
pred <- rbindlist(lapply(names(GRADIENTS), function(v) {
  x <- units[is.finite(get(v))]
  f_g <- as.formula(sprintf("alpha ~ ns(%s, 3)", v))
  f_b <- as.formula(sprintf("alpha ~ ns(gap_fraction, 3) + ns(%s, 3)", v))
  mg <- lm(f_g, x, weights = n_tail); mb <- lm(f_b, x, weights = n_tail)
  m0x <- lm(alpha ~ ns(gap_fraction, 3), x, weights = n_tail)
  cat(sprintf("%-11s R2 gradient only %.3f | gap fraction only %.3f | both %.3f | gradient adds %.3f\n",
              v, summary(mg)$r.squared, summary(m0x)$r.squared, summary(mb)$r.squared,
              summary(mb)$r.squared - summary(m0x)$r.squared))
  grid <- quantile(x[[v]], seq(0.05, 0.95, length.out = 30))
  nd <- data.table(gap_fraction = median(x$gap_fraction)); nd <- nd[rep(1, length(grid))]
  nd[, (v) := grid]
  pr <- predict(mb, nd, se.fit = TRUE)
  raw <- predict(mg, nd)
  data.table(gradient = v, x = grid, adjusted = pr$fit, lo = pr$fit - 1.96 * pr$se.fit,
             hi = pr$fit + 1.96 * pr$se.fit, unadjusted = raw)
}))
cat("\nPartial effect of each gradient at the median unit gap fraction",
    sprintf("(%.1f%%), 5th to 95th percentile of units:\n", 100 * median(units$gap_fraction)))
print(pred[, .(adjusted_min = min(adjusted), adjusted_max = max(adjusted), adjusted_range = diff(range(adjusted)),
               unadjusted_range = diff(range(unadjusted))), by = gradient], digits = 3)
cat("\nNOTE: units are spatially autocorrelated and the gradients are correlated with each other;",
    "read effect sizes, not p-values. Confidence bands are model-based and too narrow.\n")
sink()
fwrite(pred, file.path(dir_out, "model_partial.csv"))
cat(readLines(file.path(dir_out, "model.txt")), sep = "\n")

pred[, gradient := factor(gradient, levels = names(GRADIENTS), labels = GRADIENTS)]
p <- ggplot(pred, aes(x)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(aes(y = adjusted, linetype = "at median gap fraction")) +
  geom_line(aes(y = unadjusted, linetype = "gradient only")) +
  facet_wrap(~gradient, scales = "free_x", ncol = 3) +
  scale_linetype_manual(values = c("at median gap fraction" = "solid", "gradient only" = "dashed")) +
  labs(x = "Unit median of the gradient (5th-95th percentile of units)", y = expression(alpha),
       linetype = NULL, title = "Gradient effect on alpha with and without gap fraction",
       subtitle = "Unit alpha ~ ns(gap fraction, 3) + ns(gradient, 3), weighted by gaps >= xmin") +
  theme_bw(12) + theme(legend.position = "bottom")
ggsave(file.path(dir_out, "model.png"), p, width = 11, height = 6.5, dpi = 200)
print(matched, digits = 3)
cat("done:", dir_out, "\n")
