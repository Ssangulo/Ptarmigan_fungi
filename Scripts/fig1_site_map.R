# Fig. 1A — Lifjellet study site (main) with a Fennoscandia locator inset
# Ptarmigan dung mycobiome paper (FEMS Microbiology Ecology). Unnumbered: not a pipeline step, it
# needs only the sampling coordinates. The finished Figure 1 (this map over the seasonal diet
# schematic, panel B) is Supplementary/figures/main/Fig1_study_site.{png,jpg}; the two panels are
# stacked at 174 mm / 600 dpi outside the repo (~/Ptarmigan/fig1_map/02_fig1_composite.py).
# Runs from the analysis server's ~/Ptarmigan/fig1_map/ (paths below); adjust ROOT to run elsewhere.
#
# Main panel : the 52 analysed droppings on Kartverket's grey topographic map (WMS, rendered at print
#              scale and 600 dpi) multiplied with a multi-directional hillshade from Kartverket's 1 m DTM
#              (fetched at 2 m, smoothed to 4 m). Droppings with their own GPS fix sit at that fix;
#              droppings logged only to a sampling plot are packed in rings around the plot centroid
#              (schematic positions: say so in the caption).
# Inset      : Fennoscandia, Norway shaded, Arctic Circle, site marked.
#
# Input : metadata/sample_GPS_Lifjellet.csv, fig1_map/cache/plot_centroids.csv (fig1_map/01_sample_gps.py)
# Run   : cd ~/Ptarmigan && python fig1_map/00_wms_layers.py   (once; label-free WMS layer lists)
#         conda run -n r_geo Rscript Scripts_server/Scripts/fig1_site_map.R        (colour, used in Fig. 1)
#         conda run -n r_geo Rscript Scripts_server/Scripts/fig1_site_map.R grey   (greyscale alternative)
#         (fig1_map/Fig1a_map.R is a symlink to this file)
#         First run downloads the WMS image (Kartverket topograatone, rendered by the server at print scale and
#         DPI), the DTM (Geonorge WCS) and Natural Earth 10 m into fig1_map/cache/; later runs are offline.
#         Changing W_MM/H_MM/DPI/PAD_N/LEFT_FREE changes the extent -> a new WMS image is fetched.
# Output: fig1_map/out/Fig1a_site_map.{pdf,png,tiff} (colour), Fig1a_site_map_grey.{pdf,png,tiff}
# Credit (caption): "Basemap: Topografisk norgeskart © Kartverket (CC BY 4.0); hillshade from
#                    Kartverket's national 1 m digital terrain model (hoydedata.no)."

suppressPackageStartupMessages({
  library(sf); library(terra); library(ggplot2); library(ggspatial); library(patchwork)
  library(rnaturalearth); library(png)
})
sf_use_s2(FALSE)

# ---- parameters -----------------------------------------------------------------------------------
ROOT   <- "/home/daniel/Ptarmigan"
CACHE  <- file.path(ROOT, "fig1_map/cache"); OUT <- file.path(ROOT, "fig1_map/out")
dir.create(CACHE, FALSE, TRUE); dir.create(OUT, FALSE, TRUE)
W_MM   <- 174          # full page width (FEMS); 84 for a single column
H_MM   <- 120
DPI    <- 600
FONT   <- "Liberation Sans"   # Arial-metric; Arial itself is not installed on this server
CRS    <- 25833               # ETRS89 / UTM 33N
WINTER <- "#0072B2"; SUMMER <- "#D55E00"; INK <- "#262626"
PAD_N  <- 450                 # m of map above/below the outermost droppings
LEFT_FREE <- 0.37             # share of the panel width left of the westernmost dropping (inset room)
PT_SIZE <- 2.3                # dropping symbol size (ggplot units ~ mm)
PLOT_SIZE <- 1.8              # plot-centroid square
HS_ALPHA <- 0.55              # hillshade strength in the multiply blend
BASEMAP <- if ("grey" %in% commandArgs(TRUE)) "topograatone" else "topo"     # colour unless 'grey' given
# Kartverket's own place names are dropped from the WMS request (00_wms_layers.py) and the few worth
# keeping are drawn here, deliberately small: they are basemap context, not figure text.
PLACE_NAMES <- data.frame(
  name  = c("\u00d8ystre Tverrelva", "Storfloen", "Kj\u00f8rskardhaugen"),
  x     = c(413840, 416940, 416810),          # EPSG:25833, where Kartverket's map placed them
  y     = c(7150075, 7151010, 7148890),
  angle = c(80, 0, 0),
  pt    = c(6, 5, 5))                         # river a little larger than the two terrain names

# ---- data -----------------------------------------------------------------------------------------
gps <- read.csv(file.path(ROOT, "metadata/sample_GPS_Lifjellet.csv"))
gps <- gps[gps$in_analysis %in% c(TRUE, "True"), ]
stopifnot(nrow(gps) == 52, all(gps$GPS_source %in% c("individual GPS", "plot centroid")))
plots <- read.csv(file.path(CACHE, "plot_centroids.csv"))
n_season <- table(factor(gps$Season, c("winter", "summer")))

# ---- map extent from the panel aspect ------------------------------------------------------------
# axis labels take ~5 mm bottom/left; the map panel itself is a little smaller than the figure
PANEL_W <- W_MM - 7; PANEL_H <- H_MM - 6
yr  <- range(gps$UTM33N_N) + c(-PAD_N, PAD_N)
m_per_mm <- diff(yr) / PANEL_H
# the droppings start LEFT_FREE of the way across, leaving the left for the locator inset
w_m <- PANEL_W * m_per_mm
xr  <- min(gps$UTM33N_E) - LEFT_FREE * w_m + c(0, w_m)
ext <- c(xmin = round(xr[1]), xmax = round(xr[2]), ymin = round(yr[1]), ymax = round(yr[2]))
message(sprintf("map %.2f x %.2f km, 1:%s", diff(xr) / 1e3, diff(yr) / 1e3,
                format(round(m_per_mm * 1000, -2), big.mark = ",")))

# ---- dropping positions: own fix, or packed rings around the plot centroid ------------------------
d_m <- (PT_SIZE + 0.45) * m_per_mm            # centre-to-centre spacing on the page, in metres
ring_layout <- function(n, d, rot = 0) {      # concentric rings around an empty centre
  out <- NULL; k <- 1
  while (is.null(out) || nrow(out) < n) {
    r <- k * d; cap <- floor(2 * pi * r / d); m <- min(cap, n - NROW(out))
    a <- pi / 2 + rot - 2 * pi * (seq_len(m) - 1 + (k - 1) / 2) / m   # clockwise, even; rings staggered
    out <- rbind(out, cbind(r * cos(a), r * sin(a))); k <- k + 1
  }
  out
}
gps$x <- gps$UTM33N_E; gps$y <- gps$UTM33N_N
cen <- gps$GPS_source == "plot centroid"
for (g in unique(gps$GridNR[cen])) {
  i <- which(cen & gps$GridNR == g)
  i <- i[order(factor(gps$Season[i], c("winter", "summer")), gps$SampleID_lab[i])]
  # rotate the rings so no ring member lands on a real GPS fix nearby
  fx <- cbind(gps$UTM33N_E[!cen], gps$UTM33N_N[!cen])
  c0 <- c(gps$UTM33N_E[i[1]], gps$UTM33N_N[i[1]])
  score <- function(rot) {
    o <- sweep(ring_layout(length(i), d_m, rot), 2, c0, "+")
    if (!nrow(fx)) return(Inf)
    min(sqrt(outer(o[, 1], fx[, 1], "-")^2 + outer(o[, 2], fx[, 2], "-")^2))
  }
  rots <- seq(0, 2 * pi, length.out = 73)[-73]
  off <- ring_layout(length(i), d_m, rots[which.max(sapply(rots, score))])
  gps$x[i] <- gps$x[i] + off[, 1]; gps$y[i] <- gps$y[i] + off[, 2]
}
gps$key <- factor(gps$Season, c("winter", "summer"))
plots$key <- "plot"
used_plots <- plots[plots$plot %in% gps$GridNR[cen], ]

# ---- basemap: Kartverket grey topo via WMS at print scale ----------------------------------------
px_w <- round(PANEL_W / 25.4 * DPI); px_h <- round(PANEL_H / 25.4 * DPI)
lay_f <- file.path(CACHE, sprintf("wms_layers_%s.txt", BASEMAP))
if (!file.exists(lay_f)) stop("run python fig1_map/00_wms_layers.py first (writes ", basename(lay_f), ")")
lay_id <- substr(unname(tools::md5sum(lay_f)), 1, 8)          # cache key changes with the layer list
topo_f <- file.path(CACHE, sprintf("wms_%s_%s_%d_%d_%d_%d_%dx%d.png", BASEMAP, lay_id,
                                   ext["xmin"], ext["ymin"], ext["xmax"], ext["ymax"], px_w, px_h))
if (!file.exists(topo_f)) {
  stopifnot(px_w <= 8192, px_h <= 8192)
  url <- sprintf(paste0("https://wms.geonorge.no/skwms1/wms.%s?service=WMS&version=1.3.0",
                        "&request=GetMap&layers=%s&styles=&crs=EPSG:25833&bbox=%d,%d,%d,%d",
                        "&width=%d&height=%d&format=image/png&map_resolution=%d"),
                 BASEMAP, readLines(lay_f, warn = FALSE),
                 ext["xmin"], ext["ymin"], ext["xmax"], ext["ymax"], px_w, px_h, DPI)
  download.file(url, topo_f, mode = "wb", quiet = TRUE)
}
topo <- readPNG(topo_f)[, , 1:3]

# ---- hillshade from the 1 m DTM (cached at 2 m) ---------------------------------------------------
dtm_f <- file.path(CACHE, "dtm_2m.tif")
if (!file.exists(dtm_f)) {                     # Kartverket 1 m DTM via Geonorge WCS 1.0.0, resampled to 2 m
  wcs <- paste0("https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833?service=WCS&version=1.0.0",
                "&request=GetCoverage&coverage=NHM_DTM_25833&crs=EPSG:25833&bbox=%d,%d,%d,%d",
                "&width=1600&height=1300&format=GeoTIFF&interpolation=bilinear")
  parts <- list()
  for (x0 in c(411800, 415000)) for (y0 in c(7147600, 7150200)) {
    f <- tempfile(fileext = ".tif")
    download.file(sprintf(wcs, x0, y0, x0 + 3200, y0 + 2600), f, mode = "wb", quiet = TRUE)
    parts[[length(parts) + 1]] <- rast(f)
  }
  writeRaster(do.call(merge, parts), dtm_f, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
}
dem <- aggregate(rast(dtm_f), 2, mean)                             # 4 m: smooth, still detailed
dem <- crop(dem, ext(ext["xmin"] - 50, ext["xmax"] + 50, ext["ymin"] - 50, ext["ymax"] + 50))
slp <- terrain(dem, "slope", unit = "radians"); asp <- terrain(dem, "aspect", unit = "radians")
ALT <- 40
hs  <- (shade(slp, asp, ALT, 225) + 2 * shade(slp, asp, ALT, 315) +
        shade(slp, asp, ALT, 0) + shade(slp, asp, ALT, 270)) / 5
hs  <- clamp(hs / sin(ALT * pi / 180), 0, 1)                      # flat ground = 1 -> only shade darkens
tmpl <- rast(nrows = px_h, ncols = px_w, xmin = ext["xmin"], xmax = ext["xmax"],
             ymin = ext["ymin"], ymax = ext["ymax"], crs = paste0("EPSG:", CRS))
hs  <- resample(hs, tmpl, method = "bilinear")
hsm <- matrix(values(hs), nrow = px_h, ncol = px_w, byrow = TRUE)
hsm[is.na(hsm)] <- 1
mult <- 1 - HS_ALPHA * (1 - hsm)
base <- topo; for (b in 1:3) base[, , b] <- topo[, , b] * mult
base_r <- as.raster(base)

# ---- main panel -------------------------------------------------------------------------------------
lab_season <- c(winter = sprintf("Winter (March), n = %d", n_season[["winter"]]),
                summer = sprintf("Summer (June), n = %d", n_season[["summer"]]),
                plot   = "Sampling plot centroid")
pts_sf  <- st_as_sf(gps[order(gps$key), ], coords = c("x", "y"), crs = CRS)   # summer drawn on top
plot_sf <- st_as_sf(used_plots, coords = c("UTM33N_E", "UTM33N_N"), crs = CRS)
plot_lab <- used_plots
ring_r  <- sapply(used_plots$plot, function(g) {
  n <- sum(cen & gps$GridNR == g); r <- 1; while (sum(floor(2 * pi * (1:r)))  < n) r <- r + 1; r * d_m })
plot_lab$lx <- plot_lab$UTM33N_E + (ring_r + 0.9 * d_m) * cos(pi / 4)
plot_lab$ly <- plot_lab$UTM33N_N + (ring_r + 0.9 * d_m) * sin(pi / 4)
plot_lab$txt <- paste0("P", plot_lab$plot)

site_ll <- st_coordinates(st_transform(st_sfc(st_point(c(mean(gps$UTM33N_E), mean(gps$UTM33N_N))), crs = CRS), 4326))
LEG_TITLE <- sprintf("Lifjellet, Lierne  \u00b7  %.2f\u00b0 N, %.2f\u00b0 E", site_ll[2], site_ll[1])

sb <- list(x0 = ext["xmax"] - 3 * m_per_mm - seq(1000, 0, by = -250), y0 = ext["ymin"] + 3 * m_per_mm)

main <- ggplot() +
  annotation_raster(base_r, ext["xmin"], ext["xmax"], ext["ymin"], ext["ymax"], interpolate = TRUE) +
  geom_sf(data = plot_sf, aes(shape = key, colour = key, fill = key), size = PLOT_SIZE, stroke = 0.45) +
  geom_sf(data = pts_sf, aes(shape = key, colour = key, fill = key), size = PT_SIZE, stroke = 0.35) +
  geom_text(data = plot_lab, aes(lx, ly, label = txt), size = 7 / .pt, family = FONT, fontface = "bold",
            colour = INK, hjust = 0, vjust = 0) +
  scale_shape_manual(values = c(winter = 21, summer = 24, plot = 0), labels = lab_season,
                     breaks = names(lab_season), name = LEG_TITLE) +
  scale_fill_manual(values = c(winter = WINTER, summer = SUMMER, plot = NA), labels = lab_season,
                    breaks = names(lab_season), name = LEG_TITLE) +
  scale_colour_manual(values = c(winter = "white", summer = "white", plot = INK), labels = lab_season,
                      breaks = names(lab_season), name = LEG_TITLE) +
  # scale bar drawn by hand so it reads "1 km" (ggspatial labels a 1000 m bar "1000 m");
  # 1 km of UTM grid = 1 km on the ground to within 0.03 % here
  annotate("rect", xmin = sb$x0[-5], xmax = sb$x0[-1], ymin = sb$y0, ymax = sb$y0 + 1.2 * m_per_mm,
           fill = rep(c(INK, "white"), 2), colour = INK, linewidth = 0.25) +
  annotate("text", x = sb$x0[1] - 1.2 * m_per_mm, y = sb$y0 + 0.6 * m_per_mm, label = "1 km", hjust = 1,
           vjust = 0.5, size = 7 / .pt, family = FONT, colour = INK) +
  annotation_north_arrow(location = "br", which_north = "grid", height = unit(6, "mm"), width = unit(4.2, "mm"),
                         pad_x = unit(3 + 1000 / m_per_mm + 9, "mm"), pad_y = unit(2.2, "mm"),
                         style = north_arrow_orienteering(text_size = 7, text_family = FONT, fill = c("white", INK),
                                                          line_width = 0.5, line_col = INK)) +
  coord_sf(xlim = ext[c("xmin", "xmax")], ylim = ext[c("ymin", "ymax")], expand = FALSE, crs = CRS,
           datum = 4326) +
  scale_x_continuous(breaks = seq(13.10, 13.40, 0.04), labels = function(x) sprintf("%.2f\u00b0 E", x)) +
  scale_y_continuous(breaks = seq(64.42, 64.50, 0.01), labels = function(y) sprintf("%.2f\u00b0 N", y)) +
  guides(shape = guide_legend(override.aes = list(size = c(PT_SIZE, PT_SIZE, PLOT_SIZE),
                                                   stroke = c(0.35, 0.35, 0.45)))) +
  theme_void(base_size = 7, base_family = FONT) +
  theme(axis.text.x = element_text(size = 7, colour = "#4A4A4A", margin = margin(t = 1)),
        axis.text.y = element_text(size = 7, colour = "#4A4A4A", margin = margin(r = 1), hjust = 1),
        axis.ticks = element_line(colour = "#6B6B6B", linewidth = 0.3),
        axis.ticks.length = unit(1, "mm"),
        panel.border = element_rect(fill = NA, colour = "#6B6B6B", linewidth = 0.4),
        legend.position = "inside", legend.position.inside = c(0.985, 0.985),
        legend.justification = c(1, 1), legend.text = element_text(size = 7, family = FONT),
        legend.title = element_text(size = 7, family = FONT, face = "bold", margin = margin(b = 1, unit = "mm")),
        legend.background = element_rect(fill = alpha("white", 0.88), colour = "#9A9A9A", linewidth = 0.3),
        legend.margin = margin(1.5, 2, 1.5, 1.5, "mm"), legend.key.size = unit(3.4, "mm"),
        legend.spacing.y = unit(0, "mm"),
        plot.margin = margin(1, 1, 0.5, 0.5, "mm"))

# credit line (bottom-left corner): added after the audit below, it is deliberately 5 pt
credit <- annotate("label", x = ext["xmin"] + 1 * m_per_mm, y = ext["ymin"] + 1 * m_per_mm, hjust = 0, vjust = 0,
                   size = 5 / .pt, family = FONT, colour = "#4A4A4A", fill = alpha("white", 0.75),
                   label.size = 0, label.r = unit(0, "mm"), label.padding = unit(0.4, "mm"),
                   label = "Map & terrain \u00a9 Kartverket (CC BY 4.0)")

# ---- locator inset (Fennoscandia) ----------------------------------------------------------------------
ne_f <- file.path(CACHE, "ne_10m_admin_0_countries.gpkg")
if (!file.exists(ne_f))
  st_write(ne_download(scale = 10, type = "countries", category = "cultural", returnclass = "sf")[, "ADMIN"],
           ne_f, quiet = TRUE)
land <- st_read(ne_f, quiet = TRUE)
land <- st_make_valid(land[, "ADMIN"])
land <- suppressWarnings(st_crop(land, c(xmin = -2, xmax = 40, ymin = 52, ymax = 74)))
lo <- seq(4, 32, 0.25); la <- seq(57.6, 71.4, 0.25)
ring <- rbind(cbind(lo, 57.6), cbind(32, la), cbind(rev(lo), 71.4), cbind(4, rev(la)), c(4, 57.6))
win  <- st_bbox(st_transform(st_sfc(st_polygon(list(ring)), crs = 4326), CRS))
land <- st_transform(land, CRS)
arctic <- st_sfc(st_linestring(cbind(seq(0, 40, 0.5), 66.5622)), crs = 4326) |> st_transform(CRS)
ll  <- function(lon, lat) st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), CRS))
site_xy <- c(mean(gps$UTM33N_E), mean(gps$UTM33N_N))
site_ll <- st_coordinates(st_transform(st_sfc(st_point(site_xy), crs = CRS), 4326))
ac <- ll(31.6, 66.5622)
lab <- function(lon, lat, txt, col = "#7A7A7A", ...) {
  xy <- ll(lon, lat); annotate("text", x = xy[1], y = xy[2], label = txt, size = 7 / .pt, colour = col,
                               family = FONT, ...) }

# five-pointed star at the site (a polygon, so no symbol font is needed); outer radius in metres
star_r <- 55e3
star_a <- pi / 2 + seq(0, 9) * pi / 5
star <- data.frame(x = site_xy[1] + rep(c(star_r, 0.42 * star_r), 5) * cos(star_a),
                   y = site_xy[2] + rep(c(star_r, 0.42 * star_r), 5) * sin(star_a))

loc <- ggplot() +
  geom_sf(data = land, aes(fill = ADMIN == "Norway"), colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(`TRUE` = "#BDB5A8", `FALSE` = "#E7E3DC"), guide = "none") +
  geom_sf(data = arctic, colour = "#6E757D", linewidth = 0.3, linetype = "22") +
  annotate("text", x = ac[1], y = ac[2], label = "Arctic Circle", size = 7 / .pt, colour = "#5E5E5E",
           hjust = 1, vjust = -0.45, family = FONT) +
  lab(8.6, 61.0, "NORWAY", "#4F4F4F") + lab(16.6, 62.6, "SWEDEN") + lab(27.4, 64.2, "FINLAND") +
  geom_polygon(data = star, aes(x, y), fill = INK, colour = "white", linewidth = 0.3) +
  annotate("text", x = site_xy[1] - 62e3, y = site_xy[2], label = "Lifjellet", size = 7 / .pt,
           fontface = "bold", colour = INK, family = FONT, hjust = 1, vjust = 0.5) +
  coord_sf(xlim = win[c("xmin", "xmax")], ylim = win[c("ymin", "ymax")], expand = FALSE, crs = CRS,
           datum = NA) +
  theme_void(base_size = 7, base_family = FONT) +
  theme(panel.background = element_rect(fill = "white", colour = NA), legend.text = element_text(size = 7),
        panel.border = element_rect(fill = NA, colour = "#6B6B6B", linewidth = 0.4))
asp_loc <- unname((win["ymax"] - win["ymin"]) / (win["xmax"] - win["xmin"]))

# ---- audit (same rules as the appendix section-9 figure chunks) ----------------------------------------
audit <- function(p, id) {
  th <- p$theme
  for (nm in c("axis.text.x", "axis.text.y", "legend.text", "legend.title")) {
    el <- tryCatch(calc_element(nm, th), error = function(e) NULL)
    if (is.null(el) || inherits(el, "element_blank") || !is.numeric(el$size)) next
    if (el$size < 7 - 1e-9 || el$size > 8 + 1e-9) stop(sprintf("%s: theme %s = %.2f pt", id, nm, el$size))
  }
  for (i in seq_along(p$layers)) {
    l <- p$layers[[i]]
    if (inherits(l$geom, c("GeomText", "GeomLabel"))) {
      sz <- l$aes_params$size
      if (is.null(sz) || sz * .pt < 7 - 1e-9 || sz * .pt > 8 + 1e-9) stop(sprintf("%s: layer %d text size", id, i))
    }
    lw <- l$aes_params$linewidth
    if (is.numeric(lw) && lw * .pt < 0.25 - 1e-9) stop(sprintf("%s: layer %d linewidth %.2f pt", id, i, lw * .pt))
  }
  invisible(TRUE)
}
audit(main, "main"); audit(loc, "locator")
# place names go in after the audit (they are basemap labels, intentionally < 7 pt), right above the raster
nm_layer <- geom_text(data = PLACE_NAMES, aes(x, y, label = name, angle = angle, size = pt / .pt),
                      family = FONT, fontface = "italic",
                      colour = if (BASEMAP == "topo") "#2F5F8A" else "#505050", show.legend = FALSE)
main <- main + nm_layer + scale_size_identity() + credit
nl <- length(main$layers)                      # names: just above the raster; credit stays on top
main$layers <- c(main$layers[1], main$layers[nl - 1], main$layers[-c(1, nl - 1)])

# ---- compose + export ------------------------------------------------------------------------------------
INSET_W <- 0.30                                         # fraction of the panel width
inset_h <- INSET_W * PANEL_W * asp_loc / PANEL_H
fig <- main + inset_element(loc, left = 0.012, bottom = 1 - 0.012 - inset_h, right = 0.012 + INSET_W,
                            top = 0.988, align_to = "panel", clip = TRUE)

stem <- file.path(OUT, if (BASEMAP == "topo") "Fig1a_site_map" else "Fig1a_site_map_grey")
ggsave(paste0(stem, ".png"), fig, width = W_MM, height = H_MM, units = "mm", dpi = DPI, bg = "white",
       device = "png", type = "cairo")
ggsave(paste0(stem, ".pdf"), fig, width = W_MM, height = H_MM, units = "mm", device = cairo_pdf)
ggsave(paste0(stem, ".tiff"), fig, width = W_MM, height = H_MM, units = "mm", dpi = DPI, bg = "white",
       device = "tiff", type = "cairo", compression = "lzw")
message(sprintf("Fig 1a: %g x %g mm, %d droppings (%d own GPS, %d plot rings), site %.4f N %.4f E",
                W_MM, H_MM, nrow(gps), sum(!cen), sum(cen), site_ll[2], site_ll[1]))
