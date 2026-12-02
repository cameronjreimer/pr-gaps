## ---------------------------------------------------------------------------
## AGU 2026 talk: Hurricane Maria's track across Puerto Rico over the NIST peak-gust field
## (user, 2026-12-02). Run from the pr-gaps folder:
##   Rscript scripts/14c_maria_track_map.R
## Reads  ../data/raw/covariates/maria_track_hurdat2.csv   (NHC HURDAT2 best track, see README beside it)
##        ../data/interim/covariates/maria_gust_topo/HMaria_Gust_Topo_PR_32161.tif  (NIST, mph)
##        <figures>/data/boundary.gpkg                       (same island outline as 14_agu_talk_figures.R)
## Writes <figures>/main/00_maria_track_map.png (transparent background, no title).
## ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(sf); library(terra) })
sf_use_s2(FALSE)

out <- Sys.getenv("AGU_FIG_DIR", file.path(Sys.getenv("PR_GAPS_DATA", file.path("..", "data")), "figures", "agu2026_results"))
dat <- Sys.getenv("PR_GAPS_DATA", file.path("..", "data"))
boundary <- st_read(file.path(out, "data", "boundary.gpkg"), quiet = TRUE) |> st_transform(32161)

## peak gust, mph -> m/s, coarsened to ~400 m (plenty for a slide map)
g <- rast(file.path(dat, "interim", "covariates", "maria_gust_topo", "HMaria_Gust_Topo_PR_32161.tif"))
g <- aggregate(g, 4, mean, na.rm = TRUE) * 0.44704
gd <- as.data.frame(g, xy = TRUE, na.rm = TRUE); names(gd)[3] <- "gust"

## best track: 6-hourly fixes plus the landfall fix
trk <- fread(file.path(dat, "raw", "covariates", "maria_track_hurdat2.csv"))
trk[, time := as.POSIXct(sprintf("%d %04d", date, time_utc), format = "%Y%m%d %H%M", tz = "UTC")]
trk <- trk[time >= as.POSIXct("2017-09-20 00:00", tz = "UTC") & time <= as.POSIXct("2017-09-21 00:00", tz = "UTC")]
pts <- st_as_sf(trk, coords = c("lon", "lat"), crs = 4326) |> st_transform(32161)
line <- st_sfc(st_linestring(st_coordinates(pts)), crs = 32161)
xy <- cbind(trk, st_coordinates(pts))
xy[, `:=`(nx = ifelse(format(time, "%H") == "06", -30000, 9000), ny = ifelse(format(time, "%H") == "06", 0, -6500))]
xy[, lab := ifelse(record == "L", sprintf("Landfall %s UTC\n%d kt (Cat 4)", format(time, "%H:%M"), wind_kt),
                   sprintf("%s UTC", format(time, "%d Sep %H:%M")))]

## frame: the island plus some sea to the SE and NW so the track reads as a path
bb <- st_bbox(c(xmin = -67.45, xmax = -64.95, ymin = 17.55, ymax = 18.85), crs = 4326) |>
  st_as_sfc() |> st_transform(32161) |> st_bbox()

p <- ggplot() +
  geom_tile(data = gd, aes(x, y, fill = gust), width = 404.15, height = 404.15) +
  scale_fill_gradientn(colours = c("#FFF3D6", "#F6C07A", "#EF8A4C", "#D2482E", "#8E1B2E"),
                       limits = c(30, 90), oob = scales::squish, name = "Peak gust (m/s)",
                       guide = guide_colourbar(barwidth = 16, barheight = 0.8, title.position = "top")) +
  geom_sf(data = boundary, fill = NA, colour = "grey30", linewidth = 0.35) +
  geom_sf(data = line, colour = "white", linewidth = 3.2, lineend = "round") +
  geom_sf(data = line, colour = "#1D3D48", linewidth = 1.6, lineend = "round") +
  geom_point(data = xy, aes(X, Y), shape = 21, size = ifelse(xy$record == "L", 5.5, 4),
             fill = ifelse(xy$record == "L", "#EF5757", "#1D3D48"), colour = "white", stroke = 1.2) +
  geom_label(data = xy[record != "L"], aes(X + nx, Y + ny, label = lab), size = 4.2, linewidth = 0, fill = "white",
             alpha = 0.85, colour = "#1D3D48") +
  geom_label(data = xy[record == "L"], aes(X, Y, label = lab), size = 4.4, fontface = "bold", linewidth = 0,
             fill = "white", alpha = 0.9, colour = "#B8431B", nudge_x = 24000, nudge_y = -15000, lineheight = 0.95) +
  coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], datum = NA, expand = FALSE) +
  theme_void(14) +
  theme(legend.position = "bottom",
        plot.background = element_rect(fill = "transparent", colour = NA))
  # labs(title = "Hurricane Maria, 20 September 2017",
  #      subtitle = "NHC best track (HURDAT2) over NIST modelled peak 3-s gust with topographic speed-up")

dir.create(file.path(out, "main"), showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(out, "main", "00_maria_track_map.png"), p, width = 12, height = 6.6, dpi = 250, bg = "transparent")
cat("wrote main/00_maria_track_map.png\n")
