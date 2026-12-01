## ---------------------------------------------------------------------------
## AGU 2026 talk: results figures and tables (user, 2026-12-01).
## 3 m gaps and a 10 m2 minimum gap size everywhere, unless a figure says otherwise.
##
##   module load R/4.5.2
##   Rscript scripts/14_agu_talk_figures.R      # from the repo root; about a minute, no fitting
##
## Reads existing outputs only (no new fits or bootstraps):
##   analysis/gaps_3m.csv, tile_gapfrac_3m.csv, gap_area.csv, forest_bins.csv, unit_env.csv
##   fits/xmin_10/                          alpha per stratum, model comparison (07, AGU_XMIN=10)
##   fits/gapfrac_xmin_10[_gf10]/           alpha per stratum x unit gap-fraction bin (09)
##   fits/gradient_gapfrac_xmin_10[_gf10]/  alpha per gradient quintile x gap-fraction bin (11)
##     The _gf10 folders (units binned by the gap fraction of gaps >= 10 m2) are used when
##     present; make them with AGU_XMIN=10 AGU_GAPFRAC_MIN_M2=10 Rscript scripts/09_... / 11_...
##   derived/validation/lfdp/quadrat_fit_stats.csv   LFDP field validation (06_lfdp_...)
##   analysis/island_forest.csv (python/island_forest.py: island C-CAP 2010 forest per stratum)
##   Holdridge zones and the island boundary (maps)
## Writes $PR_GAPS_DATA/figures/agu2026_results/: main/ and supplement/ PNGs (250 dpi),
## the tables as CSV and PNG, and README.md (what each file shows and its definitions).
##
## Gap fraction here = in-forest area of 3 m gaps >= 10 m2 (footprint x forest_ccap_frac)
## / C-CAP 2010 forest covered by both flights; per tile, the per-pixel fraction scaled to
## gaps >= 10 m2 (R/fits/unit_gapfrac.R). The one exception is gap fraction along the
## gradients, which needs per-pixel counts (python/forest_bins.py): those still count every
## 3 m gap, because the v2 counts with the 10 m2 rule have not been run.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(sf); library(patchwork); library(gridExtra); library(grid)
})
sf_use_s2(FALSE)
source(file.path("R", "fits", "size_models.R"))
source(file.path("R", "fits", "unit_gapfrac.R"))

RUN  <- Sys.getenv("PR_GAPS_ISLAND_RUN", "df81889aa38eecef")
DATA <- Sys.getenv("PR_GAPS_DATA", "/ibstorage/cam/G-LiHT/data")
XMIN <- 10
MIN_FOREST_HA <- 20
MIN_TYPE_HA   <- 100
STRATA <- c("dry", "moist", "wet", "montane")
SLAB   <- c(dry = "Dry", moist = "Moist", wet = "Wet", montane = "Montane", all = "All forest")
COLS   <- c(dry = "#eda100", moist = "#1baf7a", wet = "#2a78d6", montane = "#8a5cc2", all = "#0b0b0b")
ZONES  <- c("Subtropical Dry Forest" = "dry", "Subtropical Moist Forest" = "moist",
            "Subtropical Wet Forest" = "wet", "Subtropical Rain Forest" = "wet",
            "Lower Montane Wet Forest" = "montane", "Lower Montane Rain Forest" = "montane")
GRADS  <- c(chm_mean_m = "Pre-storm canopy height (m)", elev_m = "Elevation (m)",
            ppt_mm = "Mean annual rainfall (mm)", slope_deg = "Slope (degrees)",
            maria_gust_mean_ms = "Maria peak gust (m/s)")
ENV    <- c(chm_m = "Pre-storm canopy height (m)", elev_m = "Elevation (m)", ppt_mm = "Mean annual rainfall (mm)",
            slope_deg = "Slope (degrees)", gust_ms = "Maria peak gust (m/s)", tmax_c = "Max temperature (C)")
FRAC_LABELS <- c("0-10%", "10-20%", "20-30%", "30-40%", ">=40%")
FRAC_COLS   <- setNames(rev(viridisLite::viridis(5, end = 0.9)), FRAC_LABELS)

dir_in  <- file.path(DATA, "runs", "canopy", "island", RUN, "analysis")
fits    <- file.path(dir_in, "fits")
out     <- file.path(DATA, "figures", "agu2026_results")
for (d in c("main", "supplement")) dir.create(file.path(out, d), showWarnings = FALSE, recursive = TRUE)
theme_talk <- function(base = 14) theme_bw(base) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold"), plot.title.position = "plot", plot.caption.position = "plot",
  plot.caption = element_text(colour = "grey40", hjust = 0), plot.subtitle = element_text(colour = "grey30"),
  strip.background = element_rect(fill = "grey95", colour = NA), strip.text = element_text(face = "bold"))
save <- function(p, name, w, h, sub = "main") {
  ggsave(file.path(out, sub, paste0(name, ".png")), p, width = w, height = h, dpi = 250, bg = "white")
  cat("wrote", file.path(sub, paste0(name, ".png")), "\n")
}
save_table <- function(d, name, title, sub = "main", w = 11, h = NULL) {
  fwrite(d, file.path(out, sub, paste0(name, ".csv")))
  tg <- tableGrob(d, rows = NULL, theme = ttheme_minimal(base_size = 13,
         core = list(fg_params = list(hjust = 1, x = 0.95)), colhead = list(fg_params = list(fontface = "bold"))))
  tg <- gtable::gtable_add_grob(tg, segmentsGrob(y0 = 0, y1 = 0, gp = gpar(lwd = 1.5)), t = 1, l = 1, r = ncol(tg))
  h <- h %||% (0.42 * (nrow(d) + 1) + 1)
  png(file.path(out, sub, paste0(name, ".png")), width = w, height = h, units = "in", res = 250)
  grid.draw(arrangeGrob(tg, top = textGrob(title, gp = gpar(fontsize = 15, fontface = "bold"))))
  invisible(dev.off()); cat("wrote", file.path(sub, paste0(name, "{.png,.csv}")), "\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a
pick <- function(base) {   # the _gf10 version of an output folder when it exists
  gf <- file.path(fits, paste0(base, "_gf10"))
  if (file.exists(file.path(gf, "matched.csv"))) list(dir = gf, gf10 = TRUE) else list(dir = file.path(fits, base), gf10 = FALSE)
}

## --- Data -------------------------------------------------------------------
g <- fread(file.path(dir_in, "gaps_3m.csv"))
g[, a_ha := footprint_area_m2 * forest_ccap_frac / 1e4]
g10 <- g[footprint_area_m2 >= XMIN]
cov_area <- fread(file.path(dir_in, "gap_area.csv"))[threshold_m == 3]
u10 <- read_unit_gapfrac(dir_in, XMIN)
units <- u10[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA]

island <- fread(file.path(dir_in, "island_forest.csv"))
isl <- setNames(island$forest_ha, island$stratum)

## --- 1. Coverage and gap-fraction maps -------------------------------------------
boundary <- st_read(file.path(DATA, "interim", "boundary", "pr_main_island.gpkg"), quiet = TRUE) |> st_union()
zones <- st_read(Sys.glob(file.path(DATA, "interim", "covariates", "holdridge", "*.gpkg"))[1], quiet = TRUE)
zones$stratum <- ZONES[zones$LifeZonesDesc]
zones <- zones[!is.na(zones$stratum), ] |> st_make_valid()
zones <- aggregate(zones["stratum"], by = list(s = zones$stratum), FUN = function(x) x[1]) |>
  st_intersection(boundary)
env <- fread(file.path(dir_in, "unit_env.csv"))
tiles <- env[, .(forest_ha = sum(forest_ha), stratum = stratum[which.max(forest_ha)]), by = tile]
tf <- u10[, .(gap_ha = sum(gap_ha), forest = sum(forest_ccap_ha)), by = tile]
tiles <- tf[tiles, on = "tile"][, gap_fraction := gap_ha / forest]
square <- function(t) { e <- as.numeric(sub("E", "", sub("_.*", "", t))) * 1000; n <- as.numeric(sub(".*_N", "", t)) * 1000
  st_polygon(list(matrix(c(e, n, e + 1000, n, e + 1000, n + 1000, e, n + 1000, e, n), ncol = 2, byrow = TRUE))) }
tiles_sf <- st_sf(tiles, geometry = st_sfc(lapply(tiles$tile, square), crs = 32620)) |> st_transform(32161)
km <- function(b) b / 1000
map_base <- list(geom_sf(data = boundary, fill = "grey97", colour = "grey55", linewidth = 0.3),
                 coord_sf(datum = NA, expand = FALSE), theme_void(14),
                 theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey30"),
                       legend.position = "bottom"))
p <- ggplot() + map_base[1:1] +
  geom_sf(data = zones, aes(fill = s), colour = NA, alpha = 0.22) +
  geom_sf(data = boundary, fill = NA, colour = "grey55", linewidth = 0.3) +
  geom_sf(data = tiles_sf, aes(fill = stratum), colour = NA) +
  scale_fill_manual(values = c(COLS[STRATA], other = "grey55"), labels = c(SLAB[STRATA], other = "Other"),
                    breaks = c(STRATA, "other"), name = NULL) +
  map_base[-1] +
  labs(title = "Repeat G-LiHT lidar across Hurricane Maria: March 2017 → April–May 2018",
       subtitle = sprintf("%s 1 km tiles with C-CAP forest covered by both flights: %s ha (%.1f%% of the island's %s ha of forest).\nPale fill = Holdridge forest type; solid = analysed tiles, coloured by their main forest type.",
                          format(nrow(tiles), big.mark = ","), format(round(sum(tiles$forest_ha)), big.mark = ","),
                          100 * sum(tiles$forest_ha) / isl[["all"]], format(round(isl[["all"]]), big.mark = ",")))
save(p, "01_coverage_map", 13, 6.2)

tmap <- tiles_sf[tiles_sf$forest >= MIN_FOREST_HA, ]
p <- ggplot() + map_base[1] + geom_sf(data = tmap, aes(fill = gap_fraction), colour = NA) +
  scale_fill_viridis_c(option = "inferno", direction = -1, labels = scales::percent, limits = c(0, NA),
                       name = "Gap fraction", guide = guide_colourbar(barwidth = 15)) + map_base[-1] +
  labs(title = "Canopy gap fraction after Hurricane Maria",
       subtitle = sprintf("3 m gaps ≥ %g m² as a share of covered C-CAP forest; %s tiles with ≥ %d ha of forest",
                          XMIN, format(nrow(tmap), big.mark = ","), MIN_FOREST_HA))
save(p, "02_gap_fraction_map", 13, 6.2)

## --- 2. Gap fraction table and plots ----------------------------------------------
st <- g10[stratum %in% STRATA, .(gaps = .N, gap_ha = sum(a_ha)), by = stratum]
st <- cov_area[stratum %in% STRATA, .(stratum, covered_ha = forest_ccap_covered_ha)][st, on = "stratum"]
st <- rbind(st, st[, .(stratum = "all", covered_ha = sum(covered_ha), gaps = sum(gaps), gap_ha = sum(gap_ha))])
st[, `:=`(island_ha = isl[stratum], frac = gap_ha / covered_ha)]
st[stratum == "all", island_ha := sum(isl[STRATA])]
uq <- rbind(units[, .(stratum, gap_fraction)], units[, .(stratum = "all", gap_fraction)])[,
  .(n_units = .N, med = median(gap_fraction), q1 = quantile(gap_fraction, 0.25), q3 = quantile(gap_fraction, 0.75)), by = stratum]
st <- uq[st, on = "stratum"]
st[, island_gap_ha := ifelse(stratum == "all", NA_real_, frac * island_ha)]
st[stratum == "all", island_gap_ha := sum(st[stratum != "all", island_gap_ha])]
st <- st[match(c(STRATA, "all"), stratum)]
fmt <- function(x) format(round(x), big.mark = ",", trim = TRUE)
tab <- st[, .(`Forest type` = SLAB[stratum], `Island forest (ha)` = fmt(island_ha),
              `Covered (ha)` = fmt(covered_ha), `Covered (%)` = sprintf("%.1f", 100 * covered_ha / island_ha),
              `Gaps ≥ 10 m²` = fmt(gaps), `Gap area (ha)` = fmt(gap_ha),
              `Gap fraction` = sprintf("%.1f%%", 100 * frac),
              `Tile median [IQR]` = sprintf("%.0f%% [%.0f–%.0f]", 100 * med, 100 * q1, 100 * q3),
              `Tiles` = n_units, `Island gap area (ha)` = fmt(island_gap_ha))]
save_table(tab, "03_gap_fraction_table", "Gap fraction by forest type (3 m gaps ≥ 10 m²)", w = 15)
cat("Island gap area = gap fraction x island C-CAP 2010 forest, per stratum (stratified ratio).\n")

ul <- rbind(units[, .(stratum, gap_fraction)], units[, .(stratum = "all", gap_fraction)])
ul[, stratum := factor(stratum, levels = c(STRATA, "all"))]
sd <- st[, .(stratum = factor(stratum, levels = c(STRATA, "all")), frac)]
p <- ggplot(ul, aes(stratum, gap_fraction)) +
  geom_boxplot(aes(fill = stratum), alpha = 0.3, outlier.size = 0.5, width = 0.6) +
  geom_point(data = sd, aes(y = frac, colour = stratum), shape = 18, size = 5) +
  scale_fill_manual(values = COLS, guide = "none") + scale_colour_manual(values = COLS, guide = "none") +
  scale_x_discrete(labels = SLAB) + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Gap fraction of covered forest", title = "Gap fraction by forest type",
       subtitle = sprintf("3 m gaps ≥ %g m²\nDiamond = all covered forest; boxes = 1 km tiles (≥ %d ha of forest)",
                          XMIN, MIN_FOREST_HA)) + theme_talk()
save(p, "04_gap_fraction_forest_type", 8.5, 5.5)

helmer_names <- local({
  f <- Sys.glob(file.path(DATA, "interim", "covariates", "helmer_formations", "*class_list*.txt"))
  if (!length(f)) NULL else { x <- fread(f[1], sep = "\t", quote = ""); setNames(as.character(x$Class_name), x$Class_number) }
})
fb <- fread(file.path(dir_in, "forest_bins.csv"))
hf <- fb[variable == "helmer", .(forest_ha = sum(forest_ha)), by = .(code = bin_lower)]
hg <- g10[, .(gap_ha = sum(a_ha)), by = .(code = helmer_code)]
helm <- hg[hf, on = "code"][is.na(gap_ha), gap_ha := 0][forest_ha >= MIN_TYPE_HA]
helm[, `:=`(frac = gap_ha / forest_ha, name = if (is.null(helmer_names)) as.character(code) else helmer_names[as.character(code)])]
fwrite(helm, file.path(out, "main", "05_gap_fraction_helmer.csv"))
## Helmer forest formations only; the other classes are C-CAP forest that Helmer maps as
## urban, pasture, water etc. (named in the caption).
FORMATION <- "Forest|Woodland|Mangrove"
dropped <- helm[!grepl(FORMATION, name)]
helm <- helm[grepl(FORMATION, name)]
helm[, label := sprintf("%s (%s ha)", stringr::str_wrap(name, 48), format(round(forest_ha), big.mark = ",", trim = TRUE))]
helm[, label := factor(label, levels = label[order(frac)])]
p <- ggplot(helm, aes(frac, label)) + geom_col(fill = "grey30", width = 0.7) +
  geom_text(aes(label = sprintf(" %.0f%%", 100 * frac)), hjust = 0, size = 4) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Gap fraction of covered forest", y = NULL, title = "Gap fraction by Helmer forest formation",
       subtitle = sprintf("3 m gaps ≥ %g m²; formations with ≥ %d ha of covered C-CAP forest", XMIN, MIN_TYPE_HA),
       caption = stringr::str_wrap(sprintf("Not shown: C-CAP forest that Helmer maps as other classes (%s ha; gap fraction %.0f%%): %s.",
                   format(round(sum(dropped$forest_ha)), big.mark = ","), 100 * sum(dropped$gap_ha) / sum(dropped$forest_ha),
                   paste(dropped[order(-forest_ha), name], collapse = "; ")), 140)) + theme_talk(13)
save(p, "05_gap_fraction_helmer", 12, 0.55 * nrow(helm) + 2.8)

N_BINS <- 20
envb <- rbindlist(lapply(names(ENV), function(v) {
  d <- fb[variable == v & stratum %in% STRATA]
  w <- d[, .(f = sum(forest_ha)), by = bin_lower][order(bin_lower)][, cum := cumsum(f) / sum(f)]
  edges <- unique(w$bin_lower[findInterval(seq(1, N_BINS - 1) / N_BINS, w$cum) + 1])
  d[, group := findInterval(bin_lower, edges)]
  width <- d[, min(diff(sort(unique(bin_lower))))]
  d[, x := bin_lower + width / 2]
  both <- rbind(d, copy(d)[, stratum := "all"])
  both[, .(x = sum(x * forest_ha) / sum(forest_ha), forest_ha = sum(forest_ha), frac = sum(gap_3m_ha) / sum(forest_ha)),
       by = .(stratum, group)][, variable := v]
}))
fwrite(envb, file.path(out, "main", "06_gap_fraction_gradients.csv"))
pe <- envb[forest_ha >= 20]
pe[, `:=`(variable = factor(variable, levels = names(ENV), labels = ENV), stratum = factor(stratum, levels = c(STRATA, "all")))]
p <- ggplot(pe, aes(x, frac, colour = stratum)) +
  geom_line(aes(linewidth = stratum == "all")) + geom_point(aes(size = forest_ha), alpha = 0.6) +
  facet_wrap(~variable, scales = "free_x", nrow = 2) +
  scale_colour_manual(values = COLS, labels = SLAB, name = NULL) +
  scale_linewidth_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.3), guide = "none") +
  scale_size_area(max_size = 2.5, guide = "none") + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Gap fraction of covered forest", title = "Gap fraction along environmental gradients",
       subtitle = "Every covered C-CAP forest pixel, 20 bins of equal forest area per variable. Counts all 3 m gaps (gaps < 10 m² are 4–7% of gap area).") +
  theme_talk() + theme(legend.position = "bottom")
save(p, "06_gap_fraction_gradients", 14, 8)

## --- 3. Alpha by forest type and along gradients --------------------------------
as <- fread(file.path(fits, "xmin_10", "alpha_stratum.csv"))
as[, stratum := factor(stratum, levels = rev(c("all", STRATA)))]
a_all <- as[stratum == "all", alpha]
p <- ggplot(as, aes(alpha, stratum, colour = stratum)) +
  geom_vline(xintercept = a_all, linetype = 3, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8, linewidth = 1) +
  geom_text(aes(label = sprintf("%s gaps", format(n_tail, big.mark = ","))), vjust = -1.3, size = 3.6, colour = "grey30") +
  scale_colour_manual(values = COLS, guide = "none") + scale_y_discrete(labels = SLAB) +
  labs(x = expression("Power-law exponent " * alpha * " (95% tile bootstrap)"), y = NULL,
       title = "Gap size-frequency exponent by forest type",
       subtitle = sprintf("3 m gaps ≥ %g m²; larger α = relatively more small gaps", XMIN)) + theme_talk()
save(p, "07_alpha_forest_type", 8.5, 5)

grad <- pick("gradient_gapfrac_xmin_10"); gm <- fread(file.path(grad$dir, "matched.csv"))
ga <- gm[frac_bin == "all"][, gradient := factor(gradient, levels = names(GRADS), labels = GRADS)]
p <- ggplot(ga, aes(grad_median, alpha)) +
  geom_hline(yintercept = a_all, linetype = 3, colour = "grey50") +
  geom_line(linewidth = 0.8) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.5) +
  facet_wrap(~gradient, scales = "free_x", nrow = 1) +
  labs(x = "Quintile of gaps along the gradient (median)", y = expression(alpha * " (95% tile bootstrap)"),
       title = "Gap size-frequency exponent along environmental gradients",
       subtitle = sprintf("3 m gaps ≥ %g m² in 1 km tile x forest-type units with ≥ %d ha of forest; dotted = island α",
                          XMIN, MIN_FOREST_HA)) + theme_talk(13)
save(p, "08_alpha_gradients", 16, 4.6)

## --- 4. Alpha at similar gap fraction ------------------------------------------------
gfnote <- function(x) if (x$gf10) "units binned by their gap fraction of 3 m gaps ≥ 10 m²" else
  "units binned by their gap fraction of all 3 m gaps (centroid tiles; see README)"
typ <- pick("gapfrac_xmin_10"); tm <- fread(file.path(typ$dir, "matched.csv"))
tm[, `:=`(frac_bin = factor(frac_bin, levels = FRAC_LABELS), stratum = factor(stratum, levels = STRATA))]
p <- ggplot(tm, aes(frac_bin, alpha, colour = stratum)) +
  geom_hline(yintercept = a_all, linetype = 3, colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.6, linewidth = 0.9) +
  scale_colour_manual(values = COLS, labels = SLAB, name = NULL) +
  labs(x = "Gap fraction of the 1 km tile x forest-type unit", y = expression(alpha * " (95% tile bootstrap)"),
       title = "Gap size-frequency exponent by forest type at similar gap fraction",
       subtitle = sprintf("3 m gaps ≥ %g m² pooled over units in each bin (≥ 5 tiles, ≥ 500 gaps)\n%s", XMIN, gfnote(typ))) +
  theme_talk() + theme(legend.position = "right")
save(p, "09_alpha_forest_type_matched", 11, 5.5)

gb <- gm[frac_bin != "all"][, `:=`(frac_bin = factor(frac_bin, levels = FRAC_LABELS),
                                     gradient = factor(gradient, levels = names(GRADS), labels = GRADS))]
p <- ggplot(gb, aes(grad_median, alpha, colour = frac_bin, group = frac_bin)) +
  geom_line(linewidth = 0.7) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35) +
  geom_line(data = ga, aes(group = 1), colour = "grey40", linetype = 2, linewidth = 0.6) +
  facet_wrap(~gradient, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = FRAC_COLS, name = "Unit gap\nfraction") +
  labs(x = "Quintile of gaps along the gradient (median)", y = expression(alpha * " (95% tile bootstrap)"),
       title = "Gap size-frequency exponent along gradients at similar gap fraction",
       subtitle = sprintf("3 m gaps ≥ %g m²; cells need ≥ 5 tiles and ≥ 500 gaps; dashed = all units\n%s", XMIN, gfnote(grad))) +
  theme_talk(13)
save(p, "10_alpha_gradients_matched", 16, 5)

## --- Supplement: model comparison, fitted CCDF, LFDP validation ----------------------
cmp <- fread(file.path(fits, "xmin_10", "compare_all.csv"))
nice <- c(power_law = "Power law", cutoff = "Power law + exponential cutoff", lognormal = "Lognormal",
          weibull = "Weibull", exponential = "Exponential", piecewise = "Piecewise power law (one break)")
aic <- cmp[order(dAIC), .(Model = nice[model], k, Parameters = gsub(";", ",", params),
                          `log-likelihood` = fmt(logL), `ΔAIC` = fmt(dAIC),
                          `Test vs power law` = test, p = ifelse(is.na(p), "", format.pval(p, digits = 2, eps = 1e-16)))]
save_table(aic, "S1_model_comparison_aic", sprintf("Gap size-distribution fits: %s 3 m gaps ≥ %g m² (maximum likelihood, discrete)",
                                                   format(cmp$n_tail[1], big.mark = ","), XMIN), sub = "supplement", w = 15)

x <- round(g10$footprint_area_m2); t <- make_tail(x, XMIN, TRUE)
cc <- data.table(x = t$x, p = rev(cumsum(rev(t$w))) / t$n)
cc <- cc[unique(c(which(!duplicated(round(log10(x), 2))), .N))]
par_of <- function(m) { v <- strsplit(cmp[model == m, params], "; ")[[1]]; setNames(as.numeric(sub(".*=", "", v)), sub("=.*", "", v)) }
ln <- par_of("lognormal"); al <- as[stratum == "all"]
xs <- exp(seq(log(XMIN), log(max(x)), length.out = 300))
pl <- function(a) ((xs - 0.5) / t$lo)^(1 - a)
fit <- data.table(x = xs, pl = pl(al$alpha), lo = pl(al$hi), hi = pl(al$lo),
                  ln = plnorm(xs - 0.5, ln[["meanlog"]], ln[["sdlog"]], lower.tail = FALSE) /
                       plnorm(t$lo, ln[["meanlog"]], ln[["sdlog"]], lower.tail = FALSE))
p <- ggplot(cc, aes(x, p)) +
  geom_ribbon(data = fit, aes(x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "#2a78d6", alpha = 0.3) +
  geom_point(size = 0.9, colour = "grey30") +
  geom_line(data = fit, aes(x, pl, colour = "power"), linewidth = 1) +
  geom_line(data = fit, aes(x, ln, colour = "lnorm"), linewidth = 0.9, linetype = 2) +
  scale_x_log10(labels = scales::label_number(big.mark = ","), name = expression("Gap area (m"^2 * ")")) +
  scale_y_log10(labels = scales::label_log(), name = expression(P(X >= x))) +
  scale_colour_manual(values = c(power = "#2a78d6", lnorm = "#1baf7a"), name = NULL,
    labels = c(power = sprintf("Power law, α = %.3f [%.3f–%.3f]", al$alpha, al$lo, al$hi),
               lnorm = sprintf("Lognormal (best AIC), μ = %.2f, σ = %.2f", ln[["meanlog"]], ln[["sdlog"]]))) +
  labs(title = "Gap size distribution with power-law fit",
       subtitle = sprintf("%s 3 m gaps ≥ %g m²; band = 95%% tile-bootstrap interval of α (1,656 tiles)",
                          format(t$n, big.mark = ","), XMIN)) +
  theme_talk() + theme(legend.position = c(0.02, 0.04), legend.justification = c(0, 0),
                       legend.background = element_rect(fill = alpha("white", 0.8)))
save(p, "S2_ccdf_power_law", 8.5, 6.5, "supplement")

lf <- fread(file.path("derived", "validation", "lfdp", "quadrat_fit_stats.csv"))
lf <- lf[connectivity == 26 & gap_metric == "gap_area_pct"]
lf[, `:=`(layer = factor(layer, levels = c("q20", "q40"), labels = c("20 m quadrats (n = 400)", "40 m quadrats (n = 96)")),
          damage = factor(damage_metric, levels = c("pct_loss", "balr"), labels = c("Stem loss", "Basal-area loss")))]
p <- ggplot(lf, aes(threshold_m, r2, colour = damage)) +
  annotate("rect", xmin = 2.8, xmax = 3.2, ymin = -Inf, ymax = Inf, fill = "#eda100", alpha = 0.2) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) + facet_wrap(~layer) +
  scale_colour_manual(values = c("Stem loss" = "#2a78d6", "Basal-area loss" = "#eb6834"), name = NULL) +
  scale_x_continuous(breaks = c(1, 1.5, 2, 3, 4, 5, 8)) +
  labs(x = "Gap height threshold (m)", y = expression(R^2 * " of census damage ~ gap area"),
       title = "C2C gaps against the post-Maria census at LFDP",
       subtitle = "Luquillo Forest Dynamics Plot + 50 m (25 ha), EV1 5 Mar 2017 → 25 Apr 2018\n4,019 stems ≥ 20 cm DBH; 26-connected gaps of every size; shaded = 3 m") +
  theme_talk() + theme(legend.position = "bottom")
save(p, "S3_lfdp_validation_r2", 11, 5.5, "supplement")
v3 <- lf[threshold_m == 3][order(layer, damage), .(Quadrats = as.character(layer), Damage = as.character(damage), n,
          R2 = sprintf("%.2f", r2), Slope = sprintf("%.2f", slope), Intercept = sprintf("%.1f", intercept),
          `Pearson r` = sprintf("%.2f", pearson_r), `Spearman ρ` = sprintf("%.2f", spearman_rho),
          `Mean gap area (%)` = sprintf("%.1f", mean_gap), `Mean damage (%)` = sprintf("%.1f", mean_damage))]
save_table(v3, "S3_lfdp_validation_3m", "LFDP: census damage ~ 3 m gap area (26-connected), per quadrat", sub = "supplement", w = 15)
cat("done:", out, "\n")
