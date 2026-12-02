## ---------------------------------------------------------------------------
## AGU 2026 talk: power-law fit to the island-wide gap-size CCDF with its 95% band
## (user, 2026-12-02).
##
##   Rscript scripts/14b_ccdf_ci_figure.R      # from the repo root; seconds
##
## Reads the same bundle as 14_agu_talk_figures.R (<figures>/data/: ccdf.csv, meta.csv,
## alpha_stratum.csv) and writes (transparent PNGs; titles live in the slide deck):
##   <figures>/main/11_power_law_fit_ci.png         CCDF + power-law fit + 95% band
##   <figures>/supplement/S2b_power_law_ci_band.png the band zoomed, as % of the fit
##
## The band is the 95% tile-bootstrap interval of alpha (1,656 tiles) propagated to the
## fitted CCDF: P(X >= x) = ((x - 0.5) / tail_lo)^(1 - alpha). With ~850k gaps the
## interval is narrow (about +-0.004), so on log-log axes it is barely wider than the
## line; the supplement figure zooms in on it.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

out <- Sys.getenv("AGU_FIG_DIR", file.path(Sys.getenv("PR_GAPS_DATA", file.path("..", "data")), "figures", "agu2026_results"))
bundle <- file.path(out, "data")
rd <- function(name) fread(file.path(bundle, name))
meta <- rd("meta.csv"); meta <- setNames(meta$value, meta$name)
XMIN <- as.numeric(meta[["xmin"]]); TLO <- as.numeric(meta[["tail_lo"]]); NTAIL <- as.numeric(meta[["n_tail"]])
cc <- rd("ccdf.csv")
al <- rd("alpha_stratum.csv")[stratum == "all"]

BLUE <- "#2a78d6"
ccdf_pl <- function(x, a) ((x - 0.5) / TLO)^(1 - a)
xs  <- pmin(exp(seq(log(XMIN), log(max(cc$x)), length.out = 400)), max(cc$x))
fit <- data.table(x = xs, pl = ccdf_pl(xs, al$alpha),
                  lo = ccdf_pl(xs, al$hi), hi = ccdf_pl(xs, al$lo))     # larger alpha = lower curve
fit[, `:=`(rlo = lo / pl, rhi = hi / pl)]

theme_talk <- function(base = 14) theme_bw(base) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold"), plot.title.position = "plot",
  plot.subtitle = element_text(colour = "grey30"),
  plot.background = element_rect(fill = "transparent", colour = NA),
  panel.background = element_rect(fill = "transparent", colour = NA))
xscale <- scale_x_log10(labels = scales::label_number(big.mark = ","), name = expression("Gap area (m"^2 * ")"),
                        limits = range(c(XMIN, cc$x)), expand = expansion(mult = 0.02))
save <- function(p, sub, name, w, h) {
  dir.create(file.path(out, sub), showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(out, sub, paste0(name, ".png")), p, width = w, height = h, dpi = 250, bg = "transparent")
  cat("wrote", file.path(sub, paste0(name, ".png")), "\n")
}

p1 <- ggplot() +
  geom_ribbon(data = fit, aes(x, ymin = lo, ymax = hi), fill = BLUE, alpha = 0.35) +
  geom_line(data = fit, aes(x, lo), colour = BLUE, linewidth = 0.4, linetype = 2) +
  geom_line(data = fit, aes(x, hi), colour = BLUE, linewidth = 0.4, linetype = 2) +
  geom_line(data = fit, aes(x, pl), colour = BLUE, linewidth = 1) +
  geom_point(data = cc, aes(x, p), size = 0.9, colour = "grey30") +
  annotate("text", x = 2e4, y = 0.25, hjust = 0, size = 4.6, colour = BLUE,
           label = sprintf("Power law\nα = %.3f [%.3f–%.3f]", al$alpha, al$lo, al$hi)) +
  annotate("text", x = 3e3, y = 2e-5, hjust = 0, size = 4.6, colour = "grey30", label = "Observed gaps") +
  xscale + scale_y_log10(labels = scales::label_log(), name = expression(P(X >= x))) +
  # labs(title = "Power-law fit to the gap size distribution",
  #      subtitle = sprintf("%s 3 m gaps ≥ %g m²; band and dashed lines = 95%% tile-bootstrap interval of α (%s tiles)",
  #                         format(NTAIL, big.mark = ","), XMIN, format(al$n_tiles, big.mark = ","))) +
  theme_talk()
save(p1, "main", "11_power_law_fit_ci", 8.5, 6)

## The band itself, as % departure from the central fit. The observed points are
## 0.03-1x the fit (far off this scale), so they are not shown.
p2 <- ggplot() +
  geom_ribbon(data = fit, aes(x, ymin = 100 * (rlo - 1), ymax = 100 * (rhi - 1)), fill = BLUE, alpha = 0.35) +
  geom_line(data = fit, aes(x, 100 * (rlo - 1)), colour = BLUE, linewidth = 0.4, linetype = 2) +
  geom_line(data = fit, aes(x, 100 * (rhi - 1)), colour = BLUE, linewidth = 0.4, linetype = 2) +
  geom_hline(yintercept = 0, colour = BLUE, linewidth = 1) +
  xscale + scale_y_continuous(labels = function(v) paste0(ifelse(v > 0, "+", ""), v, "%"),
                              breaks = c(-6, -3, 0, 3, 6), limits = c(-7, 7), name = "95% band vs. fitted line") +
  # labs(title = "Zoom on the 95% band of the power-law fit",
  #      subtitle = "Fit uncertainty is about ±5% at most; the data depart from the line by up to 30×") +
  theme_talk()
save(p2, "supplement", "S2b_power_law_ci_band", 9, 3.6)

b1 <- 100 * (unlist(fit[which.min(abs(x - 1e4)), .(rlo, rhi)]) - 1); b2 <- 100 * (unlist(fit[.N, .(rlo, rhi)]) - 1)
cat(sprintf("band vs fit at x = 1e4: %+.1f%% to %+.1f%%; at max x: %+.1f%% to %+.1f%%\n", b1[1], b1[2], b2[1], b2[2]))
