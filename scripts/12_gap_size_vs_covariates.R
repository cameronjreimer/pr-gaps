## ---------------------------------------------------------------------------
## AGU draft: size of each gap against its own environmental values (user, 2026-11-30).
## 07/08/11 summarise the distribution per bin with alpha; this works gap by gap.
##
##   module load R/4.5.2
##   AGU_XMIN=10 Rscript scripts/12_gap_size_vs_covariates.R   # from the repo root
##
## Reads  analysis/gaps_3m.csv, analysis/tile_gapfrac_3m.csv (gap fraction of the gap's unit)
## Writes analysis/fits/gap_level_xmin_<v>/:
##   correlations.csv     Spearman rho (size, covariate), all gaps and by stratum
##   binned.csv           per covariate, 20 equal-count bins: median, 90th and 99th
##                        percentile of size, share of gaps >= 100 and >= 1,000 m2
##   size_vs_cov.png      2-D density of log10 size against each covariate + quantile lines
##   share_large.png      share of gaps >= 100 and >= 1,000 m2 along each covariate
##   model.txt            log10(size) ~ ns(covariate, 3) for each; all together (+ stratum);
##                        drop-one loss in R2 for each covariate in the joint model
##
## Gaps: 3 m gaps >= XMIN in the four strata. Covariates are the gap's footprint means.
## WHY: a large gap averages its covariates over more ground, so its values sit nearer
## the local mean; extremes (steepest slopes, shortest canopy) are dominated by small gaps
## partly for that reason alone. The binned tails are the safer read than rho.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(splines) })

RUN    <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA   <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
XMIN   <- as.numeric(Sys.getenv("AGU_XMIN", "10"))
N_BINS <- 20
MIN_FOREST_HA <- 20
STRATA <- c("dry", "moist", "wet", "montane")
COVS   <- c(elev_m = "Elevation (m)", ppt_mm = "Mean annual rainfall (mm)", tmax_c = "Max temperature (C)",
            slope_deg = "Slope (degrees)", chm_mean_m = "Pre-storm canopy height (m)",
            maria_gust_mean_ms = "Maria peak gust (m/s)", gap_fraction = "Gap fraction of the unit")

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", paste0("gap_level_xmin_", XMIN))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

g <- fread(file.path(dir_in, "gaps_3m.csv"))[stratum %in% STRATA & footprint_area_m2 >= XMIN]
u <- fread(file.path(dir_in, "tile_gapfrac_3m.csv"))[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA,
                                                     .(tile, stratum, gap_fraction)]
g <- u[g, on = .(tile, stratum)]            # gap_fraction NA where the unit is under 20 ha
g[, log_size := log10(footprint_area_m2)]
g[, stratum := factor(stratum, levels = STRATA)]
cat(sprintf("gaps >= %g m2: %d (with unit gap fraction: %d)\n", XMIN, nrow(g), sum(!is.na(g$gap_fraction))))

## --- Correlations -----------------------------------------------------------
rho <- rbindlist(lapply(names(COVS), function(v) {
  d <- g[is.finite(get(v))]
  rbind(data.table(covariate = v, stratum = "all", n = nrow(d),
                   rho = cor(d$log_size, d[[v]], method = "spearman")),
        d[, .(covariate = v, n = .N, rho = cor(log_size, get(v), method = "spearman")), by = stratum])
}))
fwrite(rho, file.path(dir_out, "correlations.csv"))
print(dcast(rho, covariate ~ stratum, value.var = "rho")[, c("covariate", "all", STRATA), with = FALSE], digits = 2)

## --- Binned size quantiles and share of large gaps ----------------------------
binned <- rbindlist(lapply(names(COVS), function(v) {
  d <- g[is.finite(get(v))]
  d[, bin := cut(get(v), unique(quantile(d[[v]], seq(0, 1, length.out = N_BINS + 1))), include.lowest = TRUE)]
  d[, .(covariate = v, x = median(get(v)), n = .N,
        q50 = median(footprint_area_m2), q90 = quantile(footprint_area_m2, 0.9),
        q99 = quantile(footprint_area_m2, 0.99),
        share_100 = mean(footprint_area_m2 >= 100), share_1000 = mean(footprint_area_m2 >= 1000)), by = bin][order(x)]
}))
fwrite(binned, file.path(dir_out, "binned.csv"))

lab <- labeller(covariate = COVS)
pts <- rbindlist(lapply(names(COVS), function(v) g[is.finite(get(v)), .(covariate = v, x = get(v), log_size)]))
pts[, covariate := factor(covariate, levels = names(COVS))]
ql <- melt(binned[, .(covariate, x, `50th` = q50, `90th` = q90, `99th` = q99)], id.vars = c("covariate", "x"),
           variable.name = "percentile", value.name = "size")
ql[, covariate := factor(covariate, levels = names(COVS))]
p <- ggplot(pts, aes(x, log_size)) +
  geom_bin2d(bins = 60) + scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1) +
  geom_line(data = ql, aes(x, log10(size), linetype = percentile), colour = "#d6452a", linewidth = 0.7) +
  facet_wrap(~covariate, scales = "free_x", labeller = lab, ncol = 4) +
  labs(x = NULL, y = expression(log[10] ~ "gap area (m"^2*")"), fill = "Gaps", linetype = "Size percentile\n(20 equal-count bins)",
       title = "Size of each gap against its environment",
       subtitle = sprintf("%s 3 m gaps >= %g m2 in C-CAP forest", format(nrow(g), big.mark = ","), XMIN)) +
  theme_bw(11)
ggsave(file.path(dir_out, "size_vs_cov.png"), p, width = 13, height = 6.5, dpi = 200)

sl <- melt(binned[, .(covariate, x, `>= 100 m2` = share_100, `>= 1,000 m2` = share_1000)],
           id.vars = c("covariate", "x"), variable.name = "size", value.name = "share")
sl[, covariate := factor(covariate, levels = names(COVS))]
p <- ggplot(sl, aes(x, share)) + geom_line() + geom_point(size = 1) +
  facet_grid(size ~ covariate, scales = "free", labeller = labeller(covariate = COVS)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bin median", y = sprintf("Share of gaps >= %g m2 that are this large", XMIN),
       title = "Share of large gaps along each covariate") + theme_bw(10)
ggsave(file.path(dir_out, "share_large.png"), p, width = 15, height = 5, dpi = 200)

## --- Models -----------------------------------------------------------------
sink(file.path(dir_out, "model.txt"))
cat(sprintf("log10(size) of gaps >= %g m2; spline df 3. R2 is per gap, so small values are expected\n", XMIN))
cat("(most variation in single gap sizes is not explained by place).\n\n")
for (v in names(COVS)) {
  d <- g[is.finite(get(v))]
  cat(sprintf("%-19s n = %7d  R2 = %.4f\n", v, nrow(d),
              summary(lm(as.formula(sprintf("log_size ~ ns(%s, 3)", v)), d))$r.squared))
}
env <- setdiff(names(COVS), "gap_fraction")
for (with_gf in c(FALSE, TRUE)) {
  vars <- if (with_gf) names(COVS) else env
  d <- na.omit(g[, c("log_size", "stratum", vars), with = FALSE])
  rhs <- c(sprintf("ns(%s, 3)", vars), "stratum")
  full <- lm(reformulate(rhs, "log_size"), d)
  r2 <- summary(full)$r.squared
  cat(sprintf("\nJoint model%s, n = %d: R2 = %.4f. Loss in R2 when each term is dropped:\n",
              if (with_gf) " with unit gap fraction" else "", nrow(d), r2))
  for (t in rhs) cat(sprintf("  %-24s %.4f\n", t, r2 - summary(lm(reformulate(setdiff(rhs, t), "log_size"), d))$r.squared))
}
cat("\nNOTE: gaps are spatially autocorrelated and covariates correlated; read effect sizes.\n")
sink()
cat(readLines(file.path(dir_out, "model.txt")), sep = "\n")
print(binned[, .(covariate, x = signif(x, 3), q50, q90 = round(q90), q99 = round(q99),
                 share_100 = round(share_100, 3), share_1000 = round(share_1000, 4))], nrows = 200)
cat("done:", dir_out, "\n")
