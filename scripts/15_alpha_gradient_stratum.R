## ---------------------------------------------------------------------------
## AGU 2026: alpha along each gradient, per forest type (user, 2026-12-02).
## The stratified version of 11's "all" rows, for scripts/14_agu_talk_figures.R (08).
##
##   module load R/4.5.2
##   Rscript scripts/15_alpha_gradient_stratum.R      # from the repo root; a few minutes
##
## Reads  analysis/gaps_3m.csv and analysis/tile_gapfrac_3m.csv (unit forest; R/fits/unit_gapfrac.R)
## Writes analysis/fits/gradient_stratum_xmin_<v>/alpha.csv:
##   gradient, stratum, q, grad_median, alpha, lo, hi, n_tail, n_tiles
##   Gaps >= xmin in 1 km tile x stratum units with >= 20 ha of covered forest (as 09 and 11).
##   Each stratum is cut into quintiles of its own gaps along the gradient, so every forest
##   type gets five points over the range it spans; stratum "all" uses quintiles of all gaps
##   (the breaks of 07 and 11). alpha: discrete power-law MLE; 95% interval from a tile
##   bootstrap. Cells need >= 5 tiles and >= 500 gaps.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(expint) })
source(file.path("R", "fits", "size_models.R"))
source(file.path("R", "fits", "unit_gapfrac.R"))

RUN    <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA   <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
XMIN   <- as.numeric(Sys.getenv("AGU_XMIN", "10"))
N_BOOT <- as.integer(Sys.getenv("AGU_N_BOOT", "200"))
MIN_FOREST_HA <- 20
STRATA    <- c("dry", "moist", "wet", "montane")
GRADIENTS <- c("elev_m", "ppt_mm", "slope_deg", "chm_mean_m", "maria_gust_mean_ms")
set.seed(20170920)

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", paste0("gradient_stratum_xmin_", XMIN))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

g <- fread(file.path(dir_in, "gaps_3m.csv"), select = c("tile", "stratum", "footprint_area_m2", GRADIENTS))
g[, size := round(footprint_area_m2)]
tail_all <- g[size >= XMIN]
u <- read_unit_gapfrac(dir_in, 0)[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA, .(tile, stratum)]
tail_g <- tail_all[u, on = .(tile, stratum), nomatch = 0]

alpha_of <- function(sizes) fit_model(models$power_law, make_tail(sizes, XMIN, TRUE))$par[["alpha"]]
boot <- function(d) {
  by_tile <- split(d$size, d$tile); tiles <- names(by_tile)
  reps <- vapply(seq_len(N_BOOT), function(i)
    alpha_of(unlist(by_tile[sample(tiles, length(tiles), replace = TRUE)], use.names = FALSE)), numeric(1))
  data.table(alpha = alpha_of(d$size), lo = quantile(reps, 0.025), hi = quantile(reps, 0.975),
             n_tail = nrow(d), n_tiles = length(tiles))
}
cells <- function(d, breaks, v) {
  d <- d[is.finite(get(v))]
  d[, q := as.integer(cut(get(v), breaks, include.lowest = TRUE))]
  d[, if (uniqueN(tile) >= 5 && .N >= 500) cbind(grad_median = median(get(v)), boot(.SD)), by = q]
}

out <- rbindlist(lapply(GRADIENTS, function(v) {
  br_all <- unique(quantile(tail_all[is.finite(get(v))][[v]], seq(0, 1, 0.2)))
  res <- rbind(cells(tail_g, br_all, v)[, stratum := "all"],
               rbindlist(lapply(STRATA, function(s) {
                 d <- tail_g[stratum == s & is.finite(get(v))]
                 cells(d, unique(quantile(d[[v]], seq(0, 1, 0.2))), v)[, stratum := s]
               })))
  cat(v, "done\n")
  res[, gradient := v]
}))
setcolorder(out, c("gradient", "stratum", "q", "grad_median"))
setorder(out, gradient, stratum, q)
fwrite(out, file.path(dir_out, "alpha.csv"))
print(out, digits = 3)
cat("done:", dir_out, "\n")
