## ---------------------------------------------------------------------------
## AGU draft: is the power-law alpha just a function of gap fraction?
## (user question, 2026-11-24). Compares forest types at similar gap fractions.
##
##   module load R/4.5.2
##   AGU_XMIN=10 Rscript scripts/09_alpha_vs_gapfrac.R   # from the repo root
##
## Reads  analysis/gaps_3m.csv and analysis/tile_gapfrac_3m.csv
##        (python/agu_table.py table / tiles)
## Writes analysis/fits/gapfrac_xmin_<v>/:
##   units.csv                 alpha and gap fraction per 1 km tile x stratum
##   alpha_vs_gapfrac.png      one point per unit, coloured by stratum, loess per stratum
##   model.txt                 alpha ~ spline(gap fraction) [+ stratum], weighted by n
##   matched.csv/.png          alpha per stratum within gap-fraction bins, pooled
##                             gaps, 95% tile bootstrap (the like-for-like comparison)
##
## A unit is the part of a 1 km tile in one stratum, with >= MIN_FOREST_HA of
## C-CAP forest covered by both flights. Gaps belong to the tile of their volume
## centroid and to their own stratum. Per-unit alpha needs >= MIN_TAIL gaps
## >= xmin, so the KS xmin (311 m2, about 20 gaps per tile) is too high for this.
## WHY the matched comparison pools gaps across units in a bin: per-unit alphas
## are noisy, and pooling uses the same estimator and bootstrap as 07's step 3.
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
STRATA <- c("dry", "moist", "wet", "montane")
COLS   <- c(dry = "#eda100", moist = "#1baf7a", wet = "#2a78d6", montane = "#8a5cc2")
set.seed(20170920)

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", paste0("gapfrac_xmin_", XMIN, if (GF_MIN > 0) paste0("_gf", GF_MIN) else ""))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

g <- fread(file.path(dir_in, "gaps_3m.csv"))[stratum %in% STRATA]
g[, size := round(footprint_area_m2)]
u <- read_unit_gapfrac(dir_in, GF_MIN)[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA]

alpha_of <- function(sizes) {
  t <- make_tail(sizes, XMIN, TRUE)
  if (t$n < MIN_TAIL) return(NA_real_)
  fit_model(models$power_law, t)$par[["alpha"]]
}

## --- Per unit ---------------------------------------------------------------
per <- g[size >= XMIN, .(n_tail = .N, alpha = alpha_of(size)), by = .(tile, stratum)]
units <- per[u, on = .(tile, stratum)][!is.na(alpha)]
units[, stratum := factor(stratum, levels = STRATA)]
fwrite(units, file.path(dir_out, "units.csv"))

p <- ggplot(units, aes(gap_fraction, alpha, colour = stratum)) +
  geom_point(aes(size = n_tail), alpha = 0.35) +
  geom_smooth(aes(weight = n_tail), method = "loess", se = FALSE, linewidth = 1) +
  scale_colour_manual(values = COLS) + scale_size_area(max_size = 3, guide = "none") +
  scale_x_continuous(labels = scales::percent) +
  coord_cartesian(xlim = c(0, quantile(units$gap_fraction, 0.99))) +
  labs(x = "Gap fraction of C-CAP forest in the unit (3 m gaps)", y = expression(alpha),
       colour = NULL, title = "Gap size exponent against gap fraction",
       subtitle = sprintf("1 km tile x forest type units (>= %d ha forest, >= %d gaps >= %g m2)",
                          MIN_FOREST_HA, MIN_TAIL, XMIN)) + theme_bw(12)
ggsave(file.path(dir_out, "alpha_vs_gapfrac.png"), p, width = 7.5, height = 5, dpi = 200)

## --- Regression: how much does stratum add once gap fraction is known? ------
m0 <- lm(alpha ~ ns(gap_fraction, 3), units, weights = n_tail)
m1 <- lm(alpha ~ ns(gap_fraction, 3) + stratum, units, weights = n_tail)
m2 <- lm(alpha ~ stratum, units, weights = n_tail)
sink(file.path(dir_out, "model.txt"))
cat(sprintf("units: %d; xmin = %g m2; weights = gaps >= xmin\n", nrow(units), XMIN))
print(units[, .N, by = stratum])
cat(sprintf("\nR2 stratum only        = %.3f\nR2 gap fraction only   = %.3f\nR2 gap fraction + strat= %.3f\n",
            summary(m2)$r.squared, summary(m0)$r.squared, summary(m1)$r.squared))
cat("\nStratum effects at equal gap fraction (reference = dry):\n")
print(round(coef(summary(m1))[grep("stratum", names(coef(m1))), , drop = FALSE], 4))
cat("\nF test, stratum added to gap fraction:\n"); print(anova(m0, m1))
cat("\nNOTE: units are spatially autocorrelated, so the p-values are too small;",
    "read the effect sizes and the matched bootstrap intervals instead.\n")
sink()
cat(readLines(file.path(dir_out, "model.txt")), sep = "\n")

## --- Matched: alpha per stratum within gap-fraction bins ---------------------
units[, frac_bin := cut(gap_fraction, FRAC_BREAKS, right = FALSE,
                        labels = c("0-10%", "10-20%", "20-30%", "30-40%", ">=40%"))]
tail_g <- g[size >= XMIN][units[, .(tile, stratum = as.character(stratum), frac_bin)], on = .(tile, stratum), nomatch = 0]
boot <- function(d) {
  by_tile <- split(d$size, d$tile); tiles <- names(by_tile)
  reps <- vapply(seq_len(N_BOOT), function(i)
    alpha_of(unlist(by_tile[sample(tiles, length(tiles), replace = TRUE)], use.names = FALSE)), numeric(1))
  data.table(alpha = alpha_of(d$size), lo = quantile(reps, 0.025, na.rm = TRUE),
             hi = quantile(reps, 0.975, na.rm = TRUE), n_tail = nrow(d), n_tiles = length(tiles))
}
matched <- tail_g[, if (uniqueN(tile) >= 5 && .N >= 500) boot(.SD), by = .(frac_bin, stratum)]
matched[, stratum := factor(stratum, levels = STRATA)]
setorder(matched, frac_bin, stratum)
fwrite(matched, file.path(dir_out, "matched.csv"))
print(matched, digits = 3)

p <- ggplot(matched, aes(frac_bin, alpha, colour = stratum)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = COLS) +
  labs(x = "Gap fraction of the units (3 m gaps)", y = expression(alpha ~ "(95% tile bootstrap)"),
       colour = NULL, title = "Gap size exponent by forest type at similar gap fraction",
       subtitle = sprintf("Gaps >= %g m2 pooled over units in each bin (>= 5 tiles, >= 500 gaps)", XMIN)) +
  theme_bw(12)
ggsave(file.path(dir_out, "matched.png"), p, width = 7.5, height = 4.5, dpi = 200)
cat("done:", dir_out, "\n")
