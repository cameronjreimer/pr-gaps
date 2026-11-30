## ---------------------------------------------------------------------------
## AGU draft: gap fraction against Hurricane Maria peak gust (user, 2026-11-30).
##
##   module load R/4.5.2
##   Rscript scripts/10_gapfrac_vs_gust.R      # from the repo root
##
## Reads  analysis/tile_gust.csv (python/agu_table.py gust): per 1 km tile, gap fraction
##        of the C-CAP forest covered by both flights at 2 and 3 m, the forest-weighted
##        mean and max NIST modelled 3-s gust (m/s), and the stratum with most forest.
## Writes analysis/fits/gust/:
##   gapfrac_vs_gust.png   tiles, coloured by stratum, loess overall and per stratum
##   gust_bins.csv/.png    median and quartiles of gap fraction per gust decile
##   stats.txt             Spearman rho overall and per stratum; gust added to stratum
## Tiles need >= MIN_FOREST_HA of C-CAP forest covered (as 09).
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(splines) })

RUN  <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
MIN_FOREST_HA <- 20
STRATA <- c("dry", "moist", "wet", "montane")
COLS   <- c(dry = "#eda100", moist = "#1baf7a", wet = "#2a78d6", montane = "#8a5cc2")

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", "gust")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

d <- fread(file.path(dir_in, "tile_gust.csv"))[forest_ccap_ha >= MIN_FOREST_HA & stratum %in% STRATA]
long <- melt(d, id.vars = c("tile", "stratum", "forest_ccap_ha", "gust_mean_ms", "gust_max_ms"),
             measure.vars = c("gap_fraction_2m", "gap_fraction_3m"),
             variable.name = "threshold", value.name = "gap_fraction")
long[, threshold := sub("gap_fraction_", "", threshold)]
long[, stratum := factor(stratum, levels = STRATA)]

p <- ggplot(long, aes(gust_mean_ms, gap_fraction)) +
  geom_point(aes(colour = stratum, size = forest_ccap_ha), alpha = 0.35) +
  geom_smooth(aes(colour = stratum, weight = forest_ccap_ha), method = "loess", se = FALSE, linewidth = 0.8) +
  geom_smooth(aes(weight = forest_ccap_ha), method = "loess", colour = "black", linewidth = 1.1, se = TRUE) +
  facet_wrap(~threshold, labeller = labeller(threshold = c("2m" = "2 m (damage extent)", "3m" = "3 m (gap objects)"))) +
  scale_colour_manual(values = COLS) + scale_size_area(max_size = 2.5, guide = "none") +
  scale_y_continuous(labels = scales::percent) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Hurricane Maria peak gust over forest, tile mean (m/s, NIST 3-s gust with topography)",
       y = "Gap fraction of C-CAP forest", colour = NULL,
       title = "Canopy gap fraction against modelled peak gust",
       subtitle = sprintf("%d 1 km tiles with >= %d ha of forest covered; black = all tiles", nrow(d), MIN_FOREST_HA)) +
  theme_bw(12)
ggsave(file.path(dir_out, "gapfrac_vs_gust.png"), p, width = 10, height = 5, dpi = 200)

long[, gust_bin := cut(gust_mean_ms, unique(quantile(d$gust_mean_ms, seq(0, 1, 0.1))), include.lowest = TRUE)]
bins <- long[, .(gust_median = median(gust_mean_ms), q25 = quantile(gap_fraction, 0.25),
                 median = median(gap_fraction), q75 = quantile(gap_fraction, 0.75),
                 forest_weighted = sum(gap_fraction * forest_ccap_ha) / sum(forest_ccap_ha), tiles = .N),
             by = .(threshold, gust_bin)][order(threshold, gust_median)]
fwrite(bins, file.path(dir_out, "gust_bins.csv"))
p <- ggplot(bins, aes(gust_median, median, colour = threshold)) +
  geom_pointrange(aes(ymin = q25, ymax = q75)) + geom_line() +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Peak gust, decile median (m/s)", y = "Gap fraction (median, IQR over tiles)", colour = "Threshold",
       title = "Gap fraction by gust decile") + theme_bw(12)
ggsave(file.path(dir_out, "gust_bins.png"), p, width = 6.5, height = 4.5, dpi = 200)

sink(file.path(dir_out, "stats.txt"))
for (th in c("2m", "3m")) {
  x <- long[threshold == th]
  cat(sprintf("\n== %s: %d tiles\n", th, nrow(x)))
  cat(sprintf("Spearman rho (gap fraction, mean gust): all = %.3f; vs max gust = %.3f\n",
              cor(x$gap_fraction, x$gust_mean_ms, method = "spearman"),
              cor(x$gap_fraction, x$gust_max_ms, method = "spearman")))
  print(x[, .(tiles = .N, rho = cor(gap_fraction, gust_mean_ms, method = "spearman"),
              gust_range = sprintf("%.0f-%.0f", min(gust_mean_ms), max(gust_mean_ms))), by = stratum])
  m0 <- lm(gap_fraction ~ stratum, x, weights = forest_ccap_ha)
  m1 <- lm(gap_fraction ~ stratum + ns(gust_mean_ms, 3), x, weights = forest_ccap_ha)
  m2 <- lm(gap_fraction ~ ns(gust_mean_ms, 3), x, weights = forest_ccap_ha)
  cat(sprintf("R2 (forest-weighted): gust only %.3f; stratum only %.3f; both %.3f\n",
              summary(m2)$r.squared, summary(m0)$r.squared, summary(m1)$r.squared))
}
cat("\nNOTE: tiles are spatially autocorrelated; read effect sizes, not p-values.\n")
sink()
cat(readLines(file.path(dir_out, "stats.txt")), sep = "\n")
print(bins, digits = 3)
