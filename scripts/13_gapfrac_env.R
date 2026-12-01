## ---------------------------------------------------------------------------
## AGU draft: gap fraction by forest type and along environmental gradients, gust included
## (user, 2026-12-01).
##
##   module load R/4.5.2
##   Rscript scripts/13_gapfrac_env.R      # from the repo root
##
## Reads  analysis/forest_bins.csv and analysis/unit_env.csv (python/forest_bins.py: every
##        covered C-CAP forest 1 m column, flagged gap or not at 2 and 3 m, so a bin's gap
##        fraction is gap columns / forest columns in that bin, not a gap-weighted mean).
## Writes analysis/fits/gapfrac_env/:
##   by_type.csv/.png    gap fraction per stratum (island) with the spread over tile x stratum
##                       units, and per Helmer formation (>= MIN_TYPE_HA of forest)
##   by_env.csv/.png     gap fraction along each variable, 20 bins of equal forest area,
##                       per stratum and all forest
##   models.txt          per unit: forest-weighted R2 of gap fraction ~ ns(variable, 3),
##                       a joint model with stratum, and each term's drop-one loss in R2;
##                       Spearman rho per stratum
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(splines) })

RUN  <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
MIN_FOREST_HA <- 20     # units, as 09-11
MIN_CELL_HA   <- as.numeric(Sys.getenv("AGU_MIN_CELL_HA", "20"))   # a stratum x bin point needs this much forest
MIN_TYPE_HA   <- 100    # Helmer formations shown
N_BINS <- 20
STRATA <- c("dry", "moist", "wet", "montane")
COLS   <- c(dry = "#eda100", moist = "#1baf7a", wet = "#2a78d6", montane = "#8a5cc2", all = "black")
VARS   <- c(elev_m = "Elevation (m)", slope_deg = "Slope (degrees)", chm_m = "Pre-storm canopy height (m)",
            ppt_mm = "Mean annual rainfall (mm)", tmax_c = "Max temperature (C)", gust_ms = "Maria peak gust (m/s)")
TH     <- c("2m" = "2 m (damage extent)", "3m" = "3 m (gap objects)")

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
dir_out <- file.path(dir_in, "fits", "gapfrac_env")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
b <- fread(file.path(dir_in, "forest_bins.csv"))
u <- fread(file.path(dir_in, "unit_env.csv"))

helmer_names <- function() {
  f <- Sys.glob(file.path(DATA, "interim", "covariates", "helmer_formations", "*class_list*.txt"))
  if (!length(f)) return(NULL)
  x <- fread(f[1], sep = "\t", quote = "")
  setNames(as.character(x$Class_name), x$Class_number)
}
long_frac <- function(d, by) {
  d <- d[, .(forest_ha = sum(forest_ha), `2m` = sum(gap_2m_ha), `3m` = sum(gap_3m_ha)), by = by]
  d <- melt(d, measure.vars = c("2m", "3m"), variable.name = "threshold", value.name = "gap_ha")
  d[, gap_fraction := gap_ha / forest_ha][]
}

## --- By forest type ---------------------------------------------------------
h <- b[variable == "helmer"]                            # every forest column has a Helmer code
strat <- long_frac(rbind(h[stratum %in% STRATA], copy(h[stratum %in% STRATA])[, stratum := "all"]), "stratum")
nm <- helmer_names()
helm <- long_frac(h, "bin_lower")
helm[, helmer := if (is.null(nm)) as.character(bin_lower) else nm[as.character(bin_lower)]]
helm <- helm[forest_ha >= MIN_TYPE_HA]
fwrite(rbind(strat[, .(type = "stratum", name = stratum, threshold, forest_ha, gap_ha, gap_fraction)],
             helm[, .(type = "helmer", name = helmer, threshold, forest_ha, gap_ha, gap_fraction)]),
       file.path(dir_out, "by_type.csv"))

uu <- u[stratum %in% STRATA & forest_ha >= MIN_FOREST_HA]
ul <- melt(uu, id.vars = c("tile", "stratum", "forest_ha"), measure.vars = c("gap_fraction_2m", "gap_fraction_3m"),
           variable.name = "threshold", value.name = "gap_fraction")
ul[, threshold := sub("gap_fraction_", "", threshold)]
strat[, stratum := factor(stratum, levels = c(STRATA, "all"))]
ul[, stratum := factor(stratum, levels = c(STRATA, "all"))]
p1 <- ggplot(ul, aes(stratum, gap_fraction)) +
  geom_boxplot(aes(fill = stratum), alpha = 0.3, outlier.size = 0.4, width = 0.6) +
  geom_point(data = strat, aes(colour = stratum), shape = 18, size = 4) +
  facet_wrap(~threshold, labeller = labeller(threshold = TH)) +
  scale_fill_manual(values = COLS, guide = "none") + scale_colour_manual(values = COLS, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Gap fraction of covered C-CAP forest",
       title = "Gap fraction by forest type (Holdridge)",
       subtitle = sprintf("Diamond = island total; boxes = 1 km tile x stratum units (>= %d ha), unweighted",
                          MIN_FOREST_HA)) + theme_bw(12)
ggsave(file.path(dir_out, "by_type_holdridge.png"), p1, width = 9, height = 4.5, dpi = 200)
helm[, helmer := factor(helmer, levels = helm[threshold == "3m"][order(gap_fraction), helmer])]
p2 <- ggplot(helm, aes(gap_fraction, helmer, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(data = helm[threshold == "3m"], aes(x = 0, label = sprintf("%s ha  ", format(round(forest_ha), big.mark = ","))),
            hjust = 1, size = 2.8, colour = "grey30") +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0.25, 0.05))) +
  scale_fill_manual(values = c("2m" = "grey70", "3m" = "grey25"), labels = TH) +
  labs(x = "Gap fraction of covered C-CAP forest", y = NULL, fill = NULL,
       title = "Gap fraction by Helmer formation",
       subtitle = sprintf("Per 1 m column (each column takes its own class); formations with >= %d ha of forest", MIN_TYPE_HA)) +
  theme_bw(11) + theme(legend.position = "bottom")
ggsave(file.path(dir_out, "by_type_helmer.png"), p2, width = 9, height = 0.35 * uniqueN(helm$helmer) + 2, dpi = 200)

## --- Along each variable ----------------------------------------------------
env <- rbindlist(lapply(names(VARS), function(v) {
  d <- b[variable == v & stratum %in% STRATA]
  w <- d[, .(f = sum(forest_ha)), by = bin_lower][order(bin_lower)]
  w[, cum := cumsum(f) / sum(f)]
  edges <- unique(c(-Inf, w$bin_lower[findInterval(seq(1, N_BINS - 1) / N_BINS, w$cum) + 1], Inf))
  d[, group := findInterval(bin_lower, edges[-c(1, length(edges))])]
  width <- d[, min(diff(sort(unique(bin_lower))))]
  d[, x := bin_lower + width / 2]
  both <- rbind(d, copy(d)[, stratum := "all"])
  out <- both[, .(x = sum(x * forest_ha) / sum(forest_ha), forest_ha = sum(forest_ha),
                  `2m` = sum(gap_2m_ha), `3m` = sum(gap_3m_ha)), by = .(stratum, group)]
  out <- melt(out, measure.vars = c("2m", "3m"), variable.name = "threshold", value.name = "gap_ha")
  out[, `:=`(variable = v, gap_fraction = gap_ha / forest_ha)][]
}))
fwrite(env, file.path(dir_out, "by_env.csv"))
pe <- env[forest_ha >= MIN_CELL_HA]
pe[, variable := factor(variable, levels = names(VARS), labels = VARS)]
pe[, stratum := factor(stratum, levels = c(STRATA, "all"))]
p <- ggplot(pe, aes(x, gap_fraction, colour = stratum)) +
  geom_line(aes(linewidth = stratum == "all")) + geom_point(aes(size = forest_ha), alpha = 0.6) +
  facet_grid(threshold ~ variable, scales = "free", labeller = labeller(threshold = TH)) +
  scale_colour_manual(values = COLS, labels = c(setNames(STRATA, STRATA), all = "all forest")) +
  scale_linewidth_manual(values = c(`FALSE` = 0.5, `TRUE` = 1.1), guide = "none") +
  scale_size_area(max_size = 2.5, name = "Forest (ha)") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Bin (forest-weighted mean)", y = "Gap fraction of covered C-CAP forest", colour = NULL,
       title = "Gap fraction along environmental gradients",
       subtitle = sprintf("Every covered C-CAP forest column; %d bins of equal forest area per variable; points with >= %g ha",
                          N_BINS, MIN_CELL_HA)) +
  theme_bw(11) + theme(legend.position = "bottom")
ggsave(file.path(dir_out, "by_env.png"), p, width = 16, height = 7, dpi = 200)

## --- Unit models ------------------------------------------------------------
uu[, stratum := factor(stratum, levels = STRATA)]
sink(file.path(dir_out, "models.txt"))
cat(sprintf("Units: 1 km tile x stratum with >= %d ha covered C-CAP forest: %d. Forest-weighted.\n", MIN_FOREST_HA, nrow(uu)))
print(uu[, .N, by = stratum])
for (th in c("2m", "3m")) {
  y <- paste0("gap_fraction_", th)
  d <- droplevels(na.omit(uu[, c(y, "forest_ha", "stratum", names(VARS)), with = FALSE]))
  cat(sprintf("\n== %s: %d units\nSingle-variable R2 (ns df 3); Spearman rho overall and by stratum:\n", th, nrow(d)))
  r2 <- function(f) summary(lm(f, d, weights = forest_ha))$r.squared
  cat(sprintf("  %-10s R2 %.3f\n", "stratum", r2(reformulate("stratum", y))))
  for (v in names(VARS)) {
    rho <- d[, .(rho = cor(get(y), get(v), method = "spearman")), by = stratum]
    cat(sprintf("  %-10s R2 %.3f | rho all %+.2f | %s\n", v, r2(reformulate(sprintf("ns(%s, 3)", v), y)),
                cor(d[[y]], d[[v]], method = "spearman"),
                paste(sprintf("%s %+.2f", rho$stratum, rho$rho), collapse = ", ")))
  }
  rhs <- c("stratum", sprintf("ns(%s, 3)", names(VARS)))
  full <- r2(reformulate(rhs, y))
  cat(sprintf("Joint model: R2 %.3f. Drop-one loss in R2:\n", full))
  for (t in rhs) cat(sprintf("  %-22s %.3f\n", t, full - r2(reformulate(setdiff(rhs, t), y))))
}
cat("\nNOTE: units are spatially autocorrelated and the variables correlated; read effect sizes.\n")
sink()
cat(readLines(file.path(dir_out, "models.txt")), sep = "\n")
print(dcast(strat, stratum ~ threshold, value.var = "gap_fraction"), digits = 3)
if (nrow(helm)) print(dcast(helm, helmer ~ threshold, value.var = "gap_fraction")[order(-`3m`)], digits = 3)
cat("done:", dir_out, "\n")
