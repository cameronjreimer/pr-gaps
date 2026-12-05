## ---------------------------------------------------------------------------
## AGU 2026 talk: results figures and tables (user, 2026-12-01).
## 3 m gaps and a 10 m2 minimum gap size everywhere, unless a figure says otherwise.
##
##   Rscript scripts/14_agu_talk_figures.R      # from the repo root; seconds, server or laptop
##
## Reads only the small bundle made on the server by scripts/14a_agu_figure_data.R:
##   <figures>/data/  with <figures> = $AGU_FIG_DIR, else $PR_GAPS_DATA/figures/agu2026_results,
##   else ../data/figures/agu2026_results (the repo's sibling data folder, as on the PC).
## On a laptop: unzip agu2026_figure_data.zip into <figures>/ so the tables sit in <figures>/data/.
## R packages: data.table, ggplot2, sf, gridExtra, gtable, stringr, scales, viridisLite.
## Writes <figures>/main/ and <figures>/supplement/ (PNG at 250 dpi; tables also as CSV).
##
## Gap fraction = in-forest area of 3 m gaps >= 10 m2 / C-CAP 2010 forest covered by both
## flights; per tile, the per-pixel fraction scaled to gaps >= 10 m2 (R/fits/unit_gapfrac.R).
## Exception: gap fraction along the gradients (06) counts every 3 m gap (forest_bins.py v1
## counts; README in <figures>/).
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(sf); library(gridExtra); library(grid)
})
sf_use_s2(FALSE)

XMIN <- 10
MIN_FOREST_HA <- 20
MIN_TYPE_HA   <- 100
STRATA <- c("dry", "moist", "wet", "montane")
SLAB   <- c(dry = "Dry", moist = "Moist", wet = "Wet", montane = "Montane", all = "All forest")
COLS   <- c(dry = "#eda100", moist = "#1baf7a", wet = "#2a78d6", montane = "#8a5cc2", all = "#0b0b0b")
GRADS  <- c(chm_mean_m = "Pre-storm canopy height (m)", elev_m = "Elevation (m)",
            ppt_mm = "Mean annual rainfall (mm)", slope_deg = "Slope (degrees)",
            maria_gust_mean_ms = "Maria peak gust (m/s)")
ENV    <- c(chm_m = "Pre-storm canopy height (m)", elev_m = "Elevation (m)", ppt_mm = "Mean annual rainfall (mm)",
            slope_deg = "Slope (degrees)", gust_ms = "Maria peak gust (m/s)", tmax_c = "Max temperature (C)")
FRAC_LABELS <- c("0-10%", "10-20%", "20-30%", "30-40%", ">=40%")
FRAC_COLS   <- setNames(rev(viridisLite::viridis(5, end = 0.9)), FRAC_LABELS)

out <- Sys.getenv("AGU_FIG_DIR", file.path(Sys.getenv("PR_GAPS_DATA", file.path("..", "data")), "figures", "agu2026_results"))
bundle <- file.path(out, "data")
if (!file.exists(file.path(bundle, "meta.csv")))
  stop("No figure data in ", normalizePath(bundle, mustWork = FALSE), ": run scripts/14a_agu_figure_data.R on the server ",
       "and unzip agu2026_figure_data.zip there, or set AGU_FIG_DIR")
rd <- function(name) fread(file.path(bundle, name))
meta <- rd("meta.csv"); meta <- setNames(meta$value, meta$name)
cat("figure data: run", meta[["run"]], "commit", meta[["commit"]], "made", meta[["made"]], "\n")
for (d in c("main", "supplement")) dir.create(file.path(out, d), showWarnings = FALSE, recursive = TRUE)
theme_talk <- function(base = 14) theme_bw(base) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold"), plot.title.position = "plot", plot.caption.position = "plot",
  plot.caption = element_text(colour = "grey40", hjust = 0), plot.subtitle = element_text(colour = "grey30"),
  strip.background = element_rect(fill = "grey95", colour = NA), strip.text = element_text(face = "bold"),
  ## transparent so the figures sit on the slide background (titles live in the deck as text)
  plot.background = element_rect(fill = "transparent", colour = NA),
  panel.background = element_rect(fill = "transparent", colour = NA),
  legend.background = element_rect(fill = "transparent", colour = NA),
  legend.key = element_rect(fill = "transparent", colour = NA))
save <- function(p, name, w, h, sub = "main") {
  ggsave(file.path(out, sub, paste0(name, ".png")), p, width = w, height = h, dpi = 250, bg = "transparent")
  cat("wrote", file.path(sub, paste0(name, ".png")), "\n")
}
save_table <- function(d, name, title, sub = "main", w = 11, h = NULL) {
  fwrite(d, file.path(out, sub, paste0(name, ".csv")))
  tg <- tableGrob(d, rows = NULL, theme = ttheme_minimal(base_size = 13,
         core = list(fg_params = list(hjust = 1, x = 0.95)), colhead = list(fg_params = list(fontface = "bold"))))
  tg <- gtable::gtable_add_grob(tg, segmentsGrob(y0 = 0, y1 = 0, gp = gpar(lwd = 1.5)), t = 1, l = 1, r = ncol(tg))
  h <- h %||% (0.42 * (nrow(d) + 1) + 1)
  png(file.path(out, sub, paste0(name, ".png")), width = w, height = h, units = "in", res = 250, bg = "transparent")
  ## title moved to the slide deck as text:
  # grid.draw(arrangeGrob(tg, top = textGrob(title, gp = gpar(fontsize = 15, fontface = "bold"))))
  grid.draw(tg)
  invisible(dev.off()); cat("wrote", file.path(sub, paste0(name, "{.png,.csv}")), "\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a

## --- Data -------------------------------------------------------------------
u10 <- rd("units.csv")
units <- u10[stratum %in% STRATA & forest_ccap_ha >= MIN_FOREST_HA]
island <- rd("island_forest.csv")
isl <- setNames(island$forest_ha, island$stratum)

## --- 1. Coverage and gap-fraction maps -------------------------------------------
boundary <- st_read(file.path(bundle, "boundary.gpkg"), quiet = TRUE)
zones <- st_read(file.path(bundle, "zones.gpkg"), quiet = TRUE)
tiles <- rd("tiles.csv")
tf <- u10[, .(gap_ha = sum(gap_ha), forest = sum(forest_ccap_ha)), by = tile]
tiles <- tf[tiles, on = "tile"][, gap_fraction := gap_ha / forest]
square <- function(t) { e <- as.numeric(sub("E", "", sub("_.*", "", t))) * 1000; n <- as.numeric(sub(".*_N", "", t)) * 1000
  st_polygon(list(matrix(c(e, n, e + 1000, n, e + 1000, n + 1000, e, n + 1000, e, n), ncol = 2, byrow = TRUE))) }
tiles_sf <- st_sf(tiles, geometry = st_sfc(lapply(tiles$tile, square), crs = 32620)) |> st_transform(32161)
km <- function(b) b / 1000
map_base <- list(geom_sf(data = boundary, fill = "grey97", colour = "grey55", linewidth = 0.3),
                 coord_sf(datum = NA, expand = FALSE), theme_void(14),
                 theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey30"),
                       legend.position = "bottom",
                       plot.background = element_rect(fill = "transparent", colour = NA)))
## 01a: all repeat coverage in one colour (first data slide); 01b: the same tiles by forest type
p <- ggplot() + map_base[1:1] +
  geom_sf(data = tiles_sf, fill = "#1F3F7A", colour = NA) +   # dark blue (user, 2026-12-02)
  map_base[-1]
  # labs(title = "Repeat G-LiHT lidar across Hurricane Maria: March 2017 → April–May 2018",
  #      subtitle = sprintf("%s 1 km tiles with C-CAP forest covered by both flights", format(nrow(tiles), big.mark = ",")))
save(p, "01a_coverage_map", 13, 5.6)

p <- ggplot() + map_base[1:1] +
  geom_sf(data = zones, aes(fill = s), colour = NA, alpha = 0.22) +
  geom_sf(data = boundary, fill = NA, colour = "grey55", linewidth = 0.3) +
  geom_sf(data = tiles_sf, aes(fill = stratum), colour = NA) +
  scale_fill_manual(values = c(COLS[STRATA], other = "grey55"), labels = c(SLAB[STRATA], other = "Other"),
                    breaks = c(STRATA, "other"), name = NULL) +
  map_base[-1]
  # labs(title = "Repeat G-LiHT lidar across Hurricane Maria: March 2017 → April–May 2018",
  #      subtitle = sprintf("%s 1 km tiles with C-CAP forest covered by both flights: %s ha (%.1f%% of the island's %s ha of forest).\nPale fill = Holdridge forest type; solid = analysed tiles, coloured by their main forest type.",
  #                         format(nrow(tiles), big.mark = ","), format(round(sum(tiles$forest_ha)), big.mark = ","),
  #                         100 * sum(tiles$forest_ha) / isl[["all"]], format(round(isl[["all"]]), big.mark = ",")))
save(p, "01b_coverage_forest_type", 13, 6)

tmap <- tiles_sf[tiles_sf$forest >= MIN_FOREST_HA, ]
p <- ggplot() + map_base[1] + geom_sf(data = tmap, aes(fill = gap_fraction), colour = NA) +
  scale_fill_viridis_c(option = "inferno", direction = -1, labels = scales::percent, limits = c(0, NA),
                       name = "Gap fraction", guide = guide_colourbar(barwidth = 15)) + map_base[-1]
  # labs(title = "Canopy gap fraction after Hurricane Maria",
  #      subtitle = sprintf("3 m gaps ≥ %g m² as a share of covered C-CAP forest; %s tiles with ≥ %d ha of forest",
  #                         XMIN, format(nrow(tmap), big.mark = ","), MIN_FOREST_HA))
save(p, "02_gap_fraction_map", 13, 6.2)

## --- 2. Gap fraction table and plots ----------------------------------------------
st <- rd("strata_gaps.csv")[stratum %in% STRATA]
st <- rd("covered.csv")[stratum %in% STRATA][st, on = "stratum"]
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
  labs(x = NULL, y = "Gap fraction of covered forest") + theme_talk()
  # labs(title = "Gap fraction by forest type",
  #      subtitle = sprintf("3 m gaps ≥ %g m²\nDiamond = all covered forest; boxes = 1 km tiles (≥ %d ha of forest)",
  #                         XMIN, MIN_FOREST_HA))
save(p, "04_gap_fraction_forest_type", 8.5, 5.5)

fb <- rd("forest_bins.csv")
helm <- rd("helmer.csv")[forest_ha >= MIN_TYPE_HA][, frac := gap_ha / forest_ha]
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
  labs(x = "Gap fraction of covered forest", y = NULL) + theme_talk(13)
  # labs(title = "Gap fraction by Helmer forest formation",
  #      subtitle = sprintf("3 m gaps ≥ %g m²; formations with ≥ %d ha of covered C-CAP forest", XMIN, MIN_TYPE_HA),
  #      caption = stringr::str_wrap(sprintf("Not shown: C-CAP forest that Helmer maps as other classes (%s ha; gap fraction %.0f%%): %s.",
  #                  format(round(sum(dropped$forest_ha)), big.mark = ","), 100 * sum(dropped$gap_ha) / sum(dropped$forest_ha),
  #                  paste(dropped[order(-forest_ha), name], collapse = "; ")), 140))
save(p, "05_gap_fraction_helmer", 12, 0.55 * nrow(helm) + 1.2)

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
  labs(x = NULL, y = "Gap fraction of covered forest") +
  # labs(title = "Gap fraction along environmental gradients",
  #      subtitle = "Every covered C-CAP forest pixel, 20 bins of equal forest area per variable. Counts all 3 m gaps (gaps < 10 m² are 4–7% of gap area).") +
  theme_talk() + theme(legend.position = "bottom")
save(p, "06_gap_fraction_gradients", 14, 7.4)

## --- 3. Alpha by forest type, overall and at similar gap fraction (07) -------------
## One panel, two halves split by a dashed line. Left: boxes = alpha of each 1 km tile x
## forest-type unit (>= 100 gaps >= 10 m2), diamond = alpha of all gaps of that type pooled.
## Right: the same within unit gap-fraction bins; diamonds = 09's pooled alpha per cell, boxes
## = the units in that cell (cells with >= 5 tiles and >= 500 gaps). Units are binned by the
## gap fraction 09 used, so boxes and diamonds hold the same units.
as <- rd("alpha_stratum.csv")
a_all <- as[stratum == "all", alpha]
typ <- list(gf10 = as.logical(meta[["gf10_type"]])); tm <- rd("matched_type.csv")
au <- rd("alpha_units.csv")[stratum %in% STRATA]
au[, frac_bin := as.character(cut(gap_fraction, c(0, 0.1, 0.2, 0.3, 0.4, Inf), right = FALSE, labels = FRAC_LABELS))]
LEFT  <- c(STRATA, "all")
SLOT  <- setNames(c(-0.3, -0.1, 0.1, 0.3), STRATA)        # fixed place of each type inside a bin
LW    <- 1.4                                            # width of the left half, in gap-fraction bins
LX    <- 0.5 + LW / 2                                   # centre of the left cluster
LSLOT <- setNames(c(-0.52, -0.26, 0, 0.26, 0.52), LEFT)
bin_x <- setNames(0.5 + LW + seq_along(FRAC_LABELS) - 0.5, FRAC_LABELS)
left_u  <- rbind(au[, .(stratum, alpha)], au[, .(stratum = "all", alpha)])[, `:=`(x = LX + LSLOT[stratum], grp = stratum)]
right_u <- au[tm[, .(frac_bin, stratum)], on = .(frac_bin, stratum), nomatch = 0]
right_u[, `:=`(x = bin_x[frac_bin] + SLOT[stratum], grp = paste(frac_bin, stratum))]
pts <- rbind(as[stratum %in% LEFT, .(stratum, alpha, x = LX + LSLOT[stratum])],
             tm[, .(stratum, alpha, x = bin_x[frac_bin] + SLOT[stratum])])
sep <- 0.5 + LW
p <- ggplot(mapping = aes(x, alpha)) +
  geom_hline(yintercept = a_all, linetype = 3, colour = "grey50") +
  geom_vline(xintercept = sep, linetype = 2, colour = "grey35") +
  ## same box width as the right half
  geom_boxplot(data = left_u, aes(group = grp, fill = stratum), width = 0.17, alpha = 0.3, outlier.size = 0.4) +
  geom_boxplot(data = right_u, aes(group = grp, fill = stratum), width = 0.17, alpha = 0.3, outlier.size = 0.4) +
  geom_point(data = pts, aes(colour = stratum), shape = 18, size = 4) +
  annotate("text", x = c(LX, mean(bin_x)), y = Inf, vjust = 1.4, fontface = "bold", size = 4.6,
           label = c("Forest type", "Forest type within unit gap-fraction bins")) +
  scale_x_continuous(breaks = c(LX, bin_x), labels = c("All units", sub(">=", "≥", FRAC_LABELS)),
                     limits = c(0.5, max(bin_x) + 0.5), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.1))) +
  scale_fill_manual(values = COLS, breaks = LEFT, labels = SLAB[LEFT], name = NULL) +
  scale_colour_manual(values = COLS, guide = "none") +
  ## clipped (not dropped) at 2.35: hides 3 outlier units (alpha 2.46, 2.55, 3.15) that squash the boxes
  coord_cartesian(ylim = c(NA, 2.35)) +
  labs(x = NULL, y = expression("Power-law exponent " * alpha)) +
  # labs(title = "Gap size-frequency exponent by forest type, overall and at similar gap fraction",
  #      subtitle = sprintf("3 m gaps ≥ %g m²; boxes = 1 km tile x forest-type units (≥ 100 gaps); diamond = all gaps pooled\n%s",
  #                         XMIN, gfnote(typ))) +
  theme_talk() + theme(legend.position = "bottom", panel.grid.major.x = element_blank())
save(p, "07_alpha_forest_type", 14, 6)

## --- Alpha along gradients: per forest type (08) and at similar gap fraction (10) ----------
## 08 and 10 are stacked on one slide, so they share size, axis ranges per gradient, line and
## point styles and a bottom legend; the thick black line is "all" in both.
## 08: each forest type cut into quintiles of its own gaps along the gradient; "All forest" =
## quintiles of all gaps (as 11). Points at the median of the quintile, 95% tile bootstrap.
## 10: units binned by gap fraction; "All units" = the unmatched baseline (frac_bin "all").
gfnote <- function(x) if (x$gf10) "units binned by their gap fraction of 3 m gaps ≥ 10 m²" else
  "units binned by their gap fraction of all 3 m gaps (centroid tiles; see README)"
grad <- list(gf10 = as.logical(meta[["gf10_gradient"]])); gm <- rd("matched_gradient.csv")
ag <- rd("alpha_gradient_stratum.csv")
ag[, `:=`(gradient = factor(gradient, levels = names(GRADS), labels = GRADS), stratum = factor(stratum, levels = c(STRATA, "all")))]
gm[, `:=`(frac_bin = factor(ifelse(frac_bin == "all", "All units", frac_bin), levels = c(FRAC_LABELS, "All units")),
          gradient = factor(gradient, levels = names(GRADS), labels = GRADS))]
## shared frame: same x range in each gradient panel and the same y range in both figures
frame <- rbind(ag[, .(gradient, grad_median, lo, hi)], gm[, .(gradient, grad_median, lo, hi)])
yr <- range(c(frame$lo, frame$hi), na.rm = TRUE)
grad_fig <- function(d, col, values, labels, title, all_key, name) {
  ggplot(d, aes(grad_median, alpha, colour = .data[[col]], group = .data[[col]])) +
    geom_blank(data = frame, aes(grad_median, lo), inherit.aes = FALSE) +
    geom_hline(yintercept = a_all, linetype = 3, colour = "grey50") +
    geom_line(aes(linewidth = .data[[col]] == all_key)) +
    geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.6) +
    facet_wrap(~gradient, scales = "free_x", nrow = 1) +
    scale_colour_manual(values = values, labels = labels, name = title) +
    scale_linewidth_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.3), guide = "none") +
    scale_y_continuous(limits = yr) +
    labs(x = "Quintile of gaps along the gradient (median)", y = expression(alpha * " (95% tile bootstrap)")) +
    theme_talk(13) + theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
                           legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt")) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8)))
}
p <- grad_fig(ag, "stratum", COLS, SLAB, "Forest type", "all")
  # labs(title = "Gap size-frequency exponent along environmental gradients, by forest type",
  #      subtitle = sprintf("3 m gaps ≥ %g m² in 1 km tile x forest-type units with ≥ %d ha of forest; quintiles within each type; dotted = island α",
  #                         XMIN, MIN_FOREST_HA))
save(p, "08_alpha_gradients", 16, 4.6)

p <- grad_fig(gm, "frac_bin", c(FRAC_COLS, `All units` = "#0b0b0b"), function(x) sub(">=", "≥", x),
              "Unit gap fraction", "All units")
  # labs(title = "Gap size-frequency exponent along gradients at similar gap fraction",
  #      subtitle = sprintf("3 m gaps ≥ %g m²; cells need ≥ 5 tiles and ≥ 500 gaps; thick black = all units\n%s", XMIN, gfnote(grad)))
save(p, "10_alpha_gradients_matched", 16, 4.6)

## --- Supplement: model comparison, fitted CCDF, LFDP validation ----------------------
cmp <- rd("compare_all.csv")
nice <- c(power_law = "Power law", cutoff = "Power law + exponential cutoff", lognormal = "Lognormal",
          weibull = "Weibull", exponential = "Exponential", piecewise = "Piecewise power law (one break)")
aic <- cmp[order(dAIC), .(Model = nice[model], k, Parameters = gsub(";", ",", params),
                          `log-likelihood` = fmt(logL), `ΔAIC` = fmt(dAIC),
                          `Test vs power law` = test, p = ifelse(is.na(p), "", format.pval(p, digits = 2, eps = 1e-16)))]
save_table(aic, "S1_model_comparison_aic", sprintf("Gap size-distribution fits: %s 3 m gaps ≥ %g m² (maximum likelihood, discrete)",
                                                   format(cmp$n_tail[1], big.mark = ","), XMIN), sub = "supplement", w = 15)

cc <- rd("ccdf.csv")
t <- list(n = as.numeric(meta[["n_tail"]]), lo = as.numeric(meta[["tail_lo"]]))
par_of <- function(m) { v <- strsplit(cmp[model == m, params], "; ")[[1]]; setNames(as.numeric(sub(".*=", "", v)), sub("=.*", "", v)) }
ln <- par_of("lognormal"); al <- as[stratum == "all"]
xs <- exp(seq(log(XMIN), log(max(cc$x)), length.out = 300))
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
  # labs(title = "Gap size distribution with power-law fit",
  #      subtitle = sprintf("%s 3 m gaps ≥ %g m²; band = 95%% tile-bootstrap interval of α (1,656 tiles)",
  #                         format(t$n, big.mark = ","), XMIN)) +
  theme_talk() + theme(legend.position = c(0.02, 0.04), legend.justification = c(0, 0))
save(p, "S2_ccdf_power_law", 8.5, 6, "supplement")

## S4a: size distribution of every 3 m gap, points only (no fit), with the branch (1-20 m2),
## crown (20-100 m2), stand (100-900 m2) and large stand (>= 900 m2) size ranges marked along
## the top (user, 2026-12-05). Points = S4's CCDF; dotted lines at the class boundaries;
## brackets and labels in each class's colour (CCOLS, shared with S4c; same hues as S4's SCOLS).
c1 <- rd("ccdf_1m.csv")
CCOLS <- c(branch = "#7a0bb0", crown = "#d4458a", stand = "#f99a1c", "large stand" = "#2f9e8f")
cls <- data.table(cls = c("branch", "crown", "stand", "large stand"), x0 = c(1, 20, 100, 900),
                  x1 = c(20, 100, 900, max(c1$x)))
cls[, xm := sqrt(x0 * x1)]
YB <- 3; YT <- 7                                       # bracket and label heights above P = 1
s4a <- function(classes) {                           # classes = FALSE: points only (user, 2026-12-05)
  p <- ggplot(c1, aes(x, p))
  if (classes) p <- p + geom_vline(xintercept = c(20, 100, 900), linetype = 3, colour = "grey50")
  p <- p + geom_point(size = 1.4, colour = "black")
  if (classes) p <- p +
    geom_segment(data = cls, aes(x = x0 * 1.04, xend = x1 / 1.04, y = YB, yend = YB, colour = cls), inherit.aes = FALSE, linewidth = 1) +
    geom_segment(data = cls, aes(x = x0 * 1.04, xend = x0 * 1.04, y = YB / 1.35, yend = YB, colour = cls), inherit.aes = FALSE, linewidth = 1) +
    geom_segment(data = cls, aes(x = x1 / 1.04, xend = x1 / 1.04, y = YB / 1.35, yend = YB, colour = cls), inherit.aes = FALSE, linewidth = 1) +
    geom_text(data = cls, aes(x = xm, y = YT, label = cls, colour = cls), inherit.aes = FALSE, size = 5) +
    scale_colour_manual(values = CCOLS, guide = "none")
  p +
    scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
    scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
    coord_cartesian(ylim = c(min(c1$p), if (classes) YT * 1.6 else 1)) +
    theme_talk()
}
pa <- s4a(TRUE)
save(pa, "S4a_gap_size_distribution", 8.5, 6.5, "supplement")
save(s4a(FALSE), "S4a_gap_size_distribution_plain", 8.5, 6.5, "supplement")

## S4c: total gap area in each S4a size class, all forest (user, 2026-12-05). Bars in the
## class colours; labels = share of all gap area.
ac <- rd("gap_area_classes.csv")[stratum == "all"][, share := area_ha / sum(area_ha)]
ac[, class := factor(class, levels = names(CCOLS))]
pc <- ggplot(ac, aes(class, area_ha, fill = class)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * share)), vjust = -0.4, size = 4.8) +
  scale_x_discrete(labels = c("Branch\n1–20 m²", "Crown\n20–100 m²", "Stand\n100–900 m²", "Large stand\n≥ 900 m²")) +
  scale_fill_manual(values = CCOLS, guide = "none") +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.08)), name = "Total gap area (ha)") +
  labs(x = NULL) +
  theme_talk() + theme(panel.grid.major.x = element_blank())
save(pc, "S4c_gap_area_classes", 8, 6.5, "supplement")
## S4d: S4a (left) and S4c (right) side by side (user, 2026-12-05)
save(arrangeGrob(pa, pc, ncol = 2, widths = c(1.2, 1)), "S4d_gap_size_classes_combined", 15, 6.5, "supplement")

## S4e: S4d with a power law fitted within each size class, to that class's gaps only
## (user, 2026-12-05; bounded discrete MLE, 14a). Each line spans only its class, drawn as
## P(X >= hi + 1) + P(lo <= X <= hi) x the fit's survival within the class, so it meets the
## points at the class edges; large stand is open-ended (usual power law from 900 m2). alpha values
## top right in the class colours.
cf <- rd("size_class_fits.csv")
## large stand: open-ended, so its line is the usual power-law CCDF from 900 m2 to the largest gap
lcf <- rbind(cf[!is.na(hi), { k <- lo:hi; w <- k^-alpha; S <- rev(cumsum(rev(w))) / sum(w)
  i <- unique(round(exp(seq(0, log(length(k)), length.out = 300))))
  .(x = k[i], p = p_hi + (p_lo - p_hi) * S[i]) }, by = class],
  cf[is.na(hi), { x <- exp(seq(log(lo), log(max(c1$x)), length.out = 300)); .(x = x, p = p_lo * ((x - 0.5) / (lo - 0.5))^(1 - alpha)) }, by = class])
cls_e <- cf[cls, on = .(class = cls)]
lab_e <- cf[, .(class, label = sprintf("α %s : %.2f", class, alpha), x = max(c1$x),   # upper right, clear of the data
                y = 10^(-0.5 - 0.42 * (seq_len(.N) - 1)))]
pe <- ggplot(c1, aes(x, p)) +
  annotate("segment", x = c(20, 100, 900), xend = c(20, 100, 900), y = 0, yend = 1.3, linetype = 3, colour = "grey50") +  # stop below the labels
  geom_point(size = 1.4, colour = "grey55") +
  geom_line(data = lcf, aes(colour = class), linewidth = 1.3) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x1 / 1.04, y = YB, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x0 * 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x1 / 1.04, xend = x1 / 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = cls_e, aes(x = xm, y = YT, label = class, colour = class), inherit.aes = FALSE, size = 5) +
  geom_text(data = lab_e, aes(x, y, label = label, colour = class), inherit.aes = FALSE, hjust = 1, size = 4.8) +
  scale_colour_manual(values = CCOLS, guide = "none") +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), YT * 1.6)) +
  theme_talk()
save(arrangeGrob(pe, pc, ncol = 2, widths = c(1.2, 1)), "S4e_gap_size_classes_fits", 15, 6.5, "supplement")

## S4g: S4e with each class's fit extended over the whole size range (user, 2026-12-05).
## Thick = S4e's line within the class; thin (solid, user 2026-12-05) = the same alpha as an open-ended power law,
## P = p_lo ((x - 0.5) / (lo - 0.5))^(1 - alpha), anchored at the class's lower edge and drawn
## from 1 m2 to the largest gap, kept to P <= 1. Branch (alpha < 1) has no such form: its
## extension rises above 1 and is not drawn.
ext <- cf[, { x <- exp(seq(0, log(max(c1$x)), length.out = 400)); .(x = x, p = p_lo * ((x - 0.5) / (lo - 0.5))^(1 - alpha)) },
          by = class][is.finite(p) & p <= 1 & p >= min(c1$p) / 3]
pg <- ggplot(c1, aes(x, p)) +
  annotate("segment", x = c(20, 100, 900), xend = c(20, 100, 900), y = 0, yend = 1.3, linetype = 3, colour = "grey50") +
  geom_point(size = 1.4, colour = "grey55") +
  geom_line(data = ext, aes(colour = class), linewidth = 0.8) +
  geom_line(data = lcf, aes(colour = class), linewidth = 1.3) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x1 / 1.04, y = YB, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x0 * 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x1 / 1.04, xend = x1 / 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = cls_e, aes(x = xm, y = YT, label = class, colour = class), inherit.aes = FALSE, size = 5) +
  geom_text(data = lab_e, aes(x, y, label = label, colour = class), inherit.aes = FALSE, hjust = 1, size = 4.8) +
  scale_colour_manual(values = CCOLS, guide = "none") +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), YT * 1.6)) +
  theme_talk()
save(arrangeGrob(pg, pc, ncol = 2, widths = c(1.2, 1)), "S4g_gap_size_classes_fits_extended", 15, 6.5, "supplement")

## S4h: S4g remade (user, 2026-12-05): each class's fit uses every gap >= the class's lower
## edge (open-ended power law, as S4), drawn as one solid line from that xmin to the largest gap,
## anchored at the share of all gaps >= xmin.
of <- rd("size_class_open_fits.csv")
loh <- of[, { x <- exp(seq(log(lo), log(max(c1$x)), length.out = 300)); .(x = x, p = p_lo * ((x - 0.5) / (lo - 0.5))^(1 - alpha)) }, by = class]
lab_h <- of[, .(class, label = sprintf("α %s (≥ %s m²) : %.2f", class, format(lo, big.mark = ","), alpha), x = 1,   # bottom left, below the data
                y = 10^(log10(min(c1$p)) + 0.25 + 0.42 * (.N - seq_len(.N))))]
vb <- approx(log(c1$x), c1$p, log(c(20, 100, 900)))$y      # dotted lines start at the points, clear of the labels
ph <- ggplot(c1, aes(x, p)) +
  annotate("segment", x = c(20, 100, 900), xend = c(20, 100, 900), y = vb, yend = 1.3, linetype = 3, colour = "grey50") +
  geom_point(size = 1.4, colour = "black") +             # black, as S4d (user, 2026-12-05)
  geom_line(data = loh, aes(colour = class), linewidth = 1.1) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x1 / 1.04, y = YB, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x0 * 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x1 / 1.04, xend = x1 / 1.04, y = YB / 1.35, yend = YB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = cls_e, aes(x = xm, y = YT, label = class, colour = class), inherit.aes = FALSE, size = 5) +
  geom_text(data = lab_h, aes(x, y, label = label, colour = class), inherit.aes = FALSE, hjust = 0, size = 4.6) +
  scale_colour_manual(values = CCOLS, guide = "none") +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), YT * 1.6)) +
  theme_talk()
save(arrangeGrob(ph, pc, ncol = 2, widths = c(1.2, 1)), "S4h_gap_size_classes_open_fits", 15, 6.5, "supplement")

## S4f: S4e as a frequency plot (user, 2026-12-05): points = probability per m2 of a gap's size
## (0.1-log10 bins); lines = the same within-class fits as S4e, each the fitted pmf times the
## class's share of gaps, so every fit is a straight segment of slope -alpha.
fq <- rd("freq_1m.csv")
lff <- cf[, { hi2 <- if (is.na(hi)) max(c1$x) else hi; k <- unique(round(exp(seq(log(lo), log(hi2), length.out = 200))))
  share <- p_lo - p_hi
  d <- if (is.na(hi)) share * (alpha - 1) / (lo - 0.5) * ((k - 0.5) / (lo - 0.5))^-alpha   # open-ended, as S4
       else share * k^-alpha / sum((lo:hi)^-alpha)
  .(x = k, p = d) }, by = class]
FB <- max(fq$dens) * 4; FT <- max(fq$dens) * 25         # bracket and label heights
lab_f <- cf[, .(class, label = sprintf("α %s : %.2f", class, alpha), x = max(c1$x),
                y = 10^(log10(FB) - 1.2 - 0.75 * (seq_len(.N) - 1)))]
pf <- ggplot(fq, aes(x, dens)) +
  annotate("segment", x = c(20, 100, 900), xend = c(20, 100, 900), y = 0, yend = max(fq$dens) * 1.6, linetype = 3, colour = "grey50") +
  geom_point(size = 1.8, colour = "grey55") +
  geom_line(data = lff, aes(x, p, colour = class), linewidth = 1.3) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x1 / 1.04, y = FB, yend = FB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x0 * 1.04, xend = x0 * 1.04, y = FB / 1.8, yend = FB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = cls_e, aes(x = x1 / 1.04, xend = x1 / 1.04, y = FB / 1.8, yend = FB, colour = class), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = cls_e, aes(x = xm, y = FT, label = class, colour = class), inherit.aes = FALSE, size = 5) +
  geom_text(data = lab_f, aes(x, y, label = label, colour = class), inherit.aes = FALSE, hjust = 1, size = 4.8) +
  scale_colour_manual(values = CCOLS, guide = "none") +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -12, -2), labels = scales::label_log(), name = expression("Probability density (m"^-2 * ")")) +
  coord_cartesian(ylim = c(min(fq$dens), FT * 3)) +
  theme_talk()
save(arrangeGrob(pf, pc, ncol = 2, widths = c(1.2, 1)), "S4f_gap_size_classes_freq", 15, 6.5, "supplement")

## S4: power laws fitted from three minimum gap sizes, after Fischer et al. 2026 Fig. 3b.
## Points = CCDF of every 3 m gap (>= 1 m2); lines = each fit's CCDF, anchored at its xmin
## (P(X >= xmin) x fitted survival) and drawn over the whole size range.
c1 <- rd("ccdf_1m.csv"); sc <- rd("gsfd_scales.csv")
SCOLS <- c(branch = "#7a0bb0", crown = "#d4458a", stand = "#f99a1c", "large stand" = "#2f9e8f")
lines <- sc[, {                                         # each line starts at its own xmin
  x <- exp(seq(log(xmin), log(max(c1$x)), length.out = 300)); .(x = x, p = p_xmin * ((x - 0.5) / (xmin - 0.5))^(1 - alpha))
}, by = scale]
lab <- sc[, sprintf("α %s : %.3f  (≥ %s m²)", scale, alpha, format(xmin, big.mark = ","))]
p <- ggplot(c1, aes(x, p)) +
  geom_point(size = 1.4, colour = "black") +
  geom_line(data = lines, aes(colour = scale), linewidth = 1) +
  ## labels in each line's colour instead of a legend (bottom left, like Fischer et al. Fig. 3b)
  geom_text(data = sc[, .(scale, label = lab, x = 1,
                          y = 10^(log10(min(c1$p)) + 0.25 + 0.42 * (.N - seq_len(.N))))],
            aes(x, y, label = label, colour = scale), hjust = 0, size = 4.8, fontface = "bold") +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), 1)) +
  scale_colour_manual(values = SCOLS, guide = "none") +
  # labs(title = "One gap size distribution, three power-law exponents",
  #      subtitle = sprintf("%s 3 m gaps; xmin = 1 m² (branch), 20 m² (crown), midpoint of median (%g m²) and 95th percentile (%g m²) (stand)",
  #                         format(round(sc$n_tail[1]), big.mark = ","), sc$median[1], sc$p95[1])) +
  theme_talk()
save(p, "S4_power_law_scales", 8.5, 6.5, "supplement")

## S4b: per-unit alpha at each S4 xmin, all forest types together, to sit beside S4 (user,
## 2026-12-04). Units = 1 km tile x forest type (>= 20 ha forest) with >= 50 gaps at that
## xmin (alpha_units_scales.csv, as S6). Each density scaled to a peak of 1 so the narrow
## branch spike does not flatten the others; dots = medians; labels coloured like S4.
a4 <- rd("alpha_units_scales.csv")
a4[, scale := factor(scale, levels = sc$scale)]
m4 <- a4[, .(alpha = median(alpha), n = .N), by = scale]
lab4 <- m4[match(sc$scale, scale), .(scale, label = sprintf("%s: median %.2f (%d units)", scale, alpha, n))]
lab4[, `:=`(x = Inf, y = 1.02 - 0.075 * (seq_len(.N) - 1))]
s4b <- function(scaled, name) {
  dens <- if (scaled) geom_density(aes(y = after_stat(scaled)), alpha = 0.3, linewidth = 0.8) else
    geom_density(alpha = 0.3, linewidth = 0.8)
  p <- ggplot(a4, aes(alpha, colour = scale, fill = scale)) + dens +
    geom_point(data = m4, aes(alpha, 0), shape = 21, size = 3.2, colour = "black", stroke = 0.6) +
    geom_text(data = copy(lab4)[, y := if (scaled) y else y * max(density(a4[scale == "branch", alpha])$y)],
              aes(x, y, label = label, colour = scale), inherit.aes = FALSE, hjust = 1.03, size = 4.8) +
    scale_colour_manual(values = SCOLS, guide = "none") + scale_fill_manual(values = SCOLS, guide = "none") +
    scale_y_continuous(breaks = if (scaled) NULL else waiver(), expand = expansion(mult = c(0.02, 0.05))) +
    labs(x = expression("Power-law exponent " * alpha * " per 1 km tile x forest type"),
         y = if (scaled) "Density (scaled)" else "Density") +
    theme_talk()
  save(p, name, 8.5, 6.5, "supplement")
}
s4b(TRUE, "S4b_alpha_density_xmin")
s4b(FALSE, "S4b_alpha_density_xmin_unscaled")

## S5: power law per forest type from the crown xmin (20 m2). Points = S4's CCDF of every
## 3 m gap (>= 1 m2, all forest types together; user, 2026-12-04); lines = each type's power
## law, anchored like S4's crown line at the share of all gaps >= 20 m2. No CIs or
## all-forest line on the plot (user, 2026-12-04); both stay in alpha_stratum20.csv.
c5 <- rd("ccdf_stratum20.csv")[stratum %in% STRATA]; a5 <- rd("alpha_stratum20.csv")[stratum %in% STRATA]
lv5 <- STRATA
p20 <- sc[scale == "crown", p_xmin]                      # share of all gaps >= 20 m2
l5 <- a5[c5[, .(xmax = max(x)), by = stratum], on = "stratum"][, {      # each line ends at its largest gap
  x <- exp(seq(log(xmin), log(xmax), length.out = 200)); .(x = x, p = p20 * ((x - 0.5) / (xmin - 0.5))^(1 - alpha))
}, by = stratum]
lab5 <- a5[match(lv5, stratum), sprintf("%s: α = %.3f", SLAB[stratum], alpha)]
for (d in list(c5, l5, a5)) d[, stratum := factor(stratum, levels = lv5)]
p <- ggplot(c1, aes(x, p)) +
  geom_point(size = 1.4, colour = "black") +
  geom_line(data = l5, aes(colour = stratum), linewidth = 1) +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), 1)) +
  scale_colour_manual(values = COLS, breaks = lv5, labels = lab5, name = NULL) +
  # labs(title = "Gap size distributions by forest type",
  #      subtitle = "3 m gaps ≥ 20 m² (crown-scale xmin); power-law α with 95% tile-bootstrap interval") +
  theme_talk() + theme(legend.position = c(0.03, 0.04), legend.justification = c(0, 0),
                       legend.text = element_text(size = 13))
save(p, "S5_power_law_forest_type", 8.5, 6.5, "supplement")

## S5b: the same fits over each forest type's own points (CCDF of that type's gaps >= 20 m2,
## so every curve and line starts at 1), points coloured by type (user, 2026-12-04)
l5b <- copy(l5)[, p := p / p20]
p <- ggplot(c5, aes(x, p, colour = stratum)) +
  geom_point(size = 1.5, alpha = 0.55) +
  geom_line(data = l5b, linewidth = 1) +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c5$p), 1)) +
  scale_colour_manual(values = COLS, breaks = lv5, labels = lab5, name = NULL) +
  guides(colour = guide_legend(override.aes = list(alpha = 1))) +
  theme_talk() + theme(legend.position = c(0.03, 0.04), legend.justification = c(0, 0),
                       legend.text = element_text(size = 13))
save(p, "S5b_power_law_forest_type_own_points", 8.5, 6.5, "supplement")

## S5c: as S5 from xmin 100 m2 (user, 2026-12-05). Points = S4a's (every 3 m gap); one
## power law per forest type, each line from 100 m2 to the type's largest gap, anchored at the
## share of all gaps >= 100 m2.
a100 <- rd("alpha_stratum100.csv")[stratum %in% STRATA]
l100 <- a100[, { x <- exp(seq(log(xmin), log(xmax), length.out = 200)); .(x = x, p = p_xmin_all * ((x - 0.5) / (xmin - 0.5))^(1 - alpha)) },
             by = stratum][, stratum := factor(stratum, levels = STRATA)]
lab100 <- a100[match(STRATA, stratum), sprintf("%s: α = %.3f", SLAB[stratum], alpha)]
p <- ggplot(c1, aes(x, p)) +
  geom_point(size = 1.4, colour = "black") +
  geom_line(data = l100, aes(colour = stratum), linewidth = 1) +
  scale_x_log10(labels = scales::label_log(), name = expression("Gap area (A"[gap] * ", m"^2 * ")")) +
  scale_y_log10(breaks = 10^seq(0, -8, -2), labels = scales::label_log(), name = expression("Fraction" >= A[gap])) +
  coord_cartesian(ylim = c(min(c1$p), 1)) +
  scale_colour_manual(values = COLS, breaks = STRATA, labels = lab100, name = NULL) +
  theme_talk() + theme(legend.position = c(0.03, 0.04), legend.justification = c(0, 0),
                       legend.text = element_text(size = 13))
save(p, "S5c_power_law_forest_type_100", 8.5, 6.5, "supplement")

## S6: distribution of per-unit alpha by forest type at each S4 xmin (user, 2026-12-04).
## Units = 1 km tile x forest type (>= 20 ha forest) with >= 50 gaps at that xmin; a type is
## drawn in a panel only with >= 5 units. Dots = medians. Shared x so the panels compare.
au6 <- rd("alpha_units_scales.csv")[stratum %in% STRATA]
au6 <- au6[, if (.N >= 5) .SD, by = .(scale, stratum)]
sc_lab <- sc[, setNames(sprintf("%s (≥ %s m²)", stringr::str_to_sentence(scale), format(xmin, big.mark = ",")), scale)]
au6[, `:=`(scale = factor(scale, levels = sc$scale, labels = sc_lab[sc$scale]), stratum = factor(stratum, levels = STRATA))]
med6 <- au6[, .(alpha = median(alpha), n = .N), by = .(scale, stratum)]
nlab <- med6[order(stratum)][, .(label = paste(sprintf("%s %d", SLAB[as.character(stratum)], n), collapse = "  ")), by = scale]
p <- ggplot(au6, aes(alpha, fill = stratum, colour = stratum)) +
  geom_density(alpha = 0.35, linewidth = 0.6, bw = "SJ", trim = FALSE) +
  geom_point(data = med6, aes(alpha, 0), shape = 21, size = 3, colour = "black", stroke = 0.6, show.legend = FALSE) +
  geom_text(data = nlab, aes(x = Inf, y = Inf, label = paste("units:", label)), inherit.aes = FALSE,
            hjust = 1.02, vjust = 1.5, size = 3.6, colour = "grey30") +
  facet_wrap(~scale, ncol = 1, scales = "free_y", strip.position = "top") +
  scale_fill_manual(values = COLS, labels = SLAB[STRATA], name = NULL) +
  scale_colour_manual(values = COLS, labels = SLAB[STRATA], name = NULL) +
  labs(x = expression("Power-law exponent " * alpha * " per 1 km tile x forest type"), y = "Density") +
  theme_talk() + theme(legend.position = "bottom", axis.text.y = element_blank(), axis.ticks.y = element_blank())
save(p, "S6_alpha_density_scales", 9, 10, "supplement")

## S6b: per-unit alpha from xmin 100 m2 by forest type (user, 2026-12-05). Units as S6 (1 km
## tile x forest type, >= 20 ha forest, >= 50 gaps >= 100 m2). Box = median and quartiles;
## diamond = mean; no labels (user, 2026-12-05; mean, SD, n in the README). "All" pools every unit.
au100 <- rd("alpha_units100.csv")[stratum %in% STRATA]
au100 <- rbind(au100, copy(au100)[, stratum := "all"])[, stratum := factor(stratum, levels = c(STRATA, "all"))]
ms100 <- au100[, .(mean = mean(alpha), sd = sd(alpha), n = .N, top = max(alpha)), by = stratum]
p <- ggplot(au100, aes(stratum, alpha)) +
  geom_hline(yintercept = ms100[stratum == "all", mean], linetype = 3, colour = "grey50") +
  geom_boxplot(aes(fill = stratum), alpha = 0.35, outlier.size = 0.6, width = 0.6) +
  geom_point(data = ms100, aes(y = mean), shape = 23, size = 3.5, fill = "white", colour = "black", stroke = 0.8) +
  scale_fill_manual(values = COLS, guide = "none") +
  scale_x_discrete(labels = SLAB) +
  labs(x = NULL, y = expression("Power-law exponent " * alpha * " (gaps ≥ 100 m"^2 * ")")) +
  theme_talk() + theme(panel.grid.major.x = element_blank())
save(p, "S6b_alpha_units_100_boxplot", 8.5, 6, "supplement")

## S7 / S7b: share of gaps (S7, by count) or of gap area (S7b) that is in gaps >= the crown,
## stand and large-stand xmins, of all gaps >= 1 m2; one panel per xmin (user, 2026-12-04).
## Boxes = units (as 07: 1 km tile x forest type, >= 100 gaps >= 10 m2); diamonds = all gaps of
## the type pooled; dotted = all forest.
cu <- rd("gap_counts_units.csv"); cs <- rd("gap_counts_strata.csv")
XS <- sc[scale != "branch"]
xl <- XS[, setNames(sprintf("≥ %s m² (%s)", format(xmin, big.mark = ","), scale), as.character(xmin))]
share_fig <- function(pre, ylab, name) {
  lg <- function(d, id) {
    m <- melt(d, id.vars = id, measure.vars = paste0(pre, names(xl)), variable.name = "x", value.name = "v")
    m[, `:=`(x = factor(sub(pre, "", x), levels = names(xl), labels = xl), share = v / get(paste0(pre, "1")))][]
  }
  ul <- lg(cu, c("tile", "stratum", paste0(pre, "1")))
  ul <- rbind(ul[, .(stratum, x, share)], ul[, .(stratum = "all", x, share)])
  pl <- lg(cs, c("stratum", paste0(pre, "1")))[stratum %in% LEFT]
  for (d in list(ul, pl)) d[, stratum := factor(stratum, levels = LEFT)]
  p <- ggplot(ul, aes(stratum, share)) +
    geom_hline(data = pl[stratum == "all"], aes(yintercept = share), linetype = 3, colour = "grey50") +
    geom_boxplot(aes(fill = stratum), width = 0.6, alpha = 0.3, outlier.size = 0.5) +
    geom_point(data = pl, aes(colour = stratum), shape = 18, size = 4.5) +
    facet_wrap(~x, nrow = 1, scales = "free_y") +
    scale_x_discrete(labels = SLAB) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0.03, 0.08))) +
    scale_fill_manual(values = COLS, guide = "none") + scale_colour_manual(values = COLS, guide = "none") +
    labs(x = NULL, y = ylab) +
    theme_talk() + theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))
  save(p, name, 14, 5.5, "supplement")
}
share_fig("n_", "Share of gaps (of all gaps ≥ 1 m²)", "S7_gap_share_forest_type")
share_fig("a_", "Share of gap area (of all gaps ≥ 1 m²)", "S7b_gap_area_share_forest_type")

lf <- rd("lfdp_quadrat_fit_stats.csv")
lf <- lf[connectivity == 26 & gap_metric == "gap_area_pct"]
lf[, `:=`(layer = factor(layer, levels = c("q20", "q40"), labels = c("20 m quadrats (n = 400)", "40 m quadrats (n = 96)")),
          damage = factor(damage_metric, levels = c("pct_loss", "balr"), labels = c("Stem loss", "Basal-area loss")))]
p <- ggplot(lf, aes(threshold_m, r2, colour = damage)) +
  annotate("rect", xmin = 2.8, xmax = 3.2, ymin = -Inf, ymax = Inf, fill = "#eda100", alpha = 0.2) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) + facet_wrap(~layer) +
  scale_colour_manual(values = c("Stem loss" = "#2a78d6", "Basal-area loss" = "#eb6834"), name = NULL) +
  scale_x_continuous(breaks = c(1, 1.5, 2, 3, 4, 5, 8)) +
  labs(x = "Gap height threshold (m)", y = expression(R^2 * " of census damage ~ gap area")) +
  # labs(title = "C2C gaps against the post-Maria census at LFDP",
  #      subtitle = "Luquillo Forest Dynamics Plot + 50 m (25 ha), EV1 5 Mar 2017 → 25 Apr 2018\n4,019 stems ≥ 20 cm DBH; 26-connected gaps of every size; shaded = 3 m") +
  theme_talk() + theme(legend.position = "bottom")
save(p, "S3_lfdp_validation_r2", 11, 5, "supplement")
v3 <- lf[threshold_m == 3][order(layer, damage), .(Quadrats = as.character(layer), Damage = as.character(damage), n,
          R2 = sprintf("%.2f", r2), Slope = sprintf("%.2f", slope), Intercept = sprintf("%.1f", intercept),
          `Pearson r` = sprintf("%.2f", pearson_r), `Spearman ρ` = sprintf("%.2f", spearman_rho),
          `Mean gap area (%)` = sprintf("%.1f", mean_gap), `Mean damage (%)` = sprintf("%.1f", mean_damage))]
save_table(v3, "S3_lfdp_validation_3m", "LFDP: census damage ~ 3 m gap area (26-connected), per quadrat", sub = "supplement", w = 15)
cat("done:", out, "\n")
