# ============================================================
# 11_study_map.R
# Study-area map: US inset -> Wisconsin (Vilas County) ->
# Escanaba Lake and Sparkling Lake (one panel each).
#
# Spatial layers are downloaded once and cached in
# derived/spatial/ (state/county boundaries from the US Census
# via tigris; lake polygons from the WI DNR 24K Hydrography
# "Lakes and Open Water" layer).
# ============================================================

library(tidyverse)
library(sf)
library(tigris)
library(ggspatial)
library(patchwork)

options(tigris_use_cache = TRUE)
sf_use_s2(FALSE)

fig_dir <- "figures/study_map"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
sp_dir <- file.path("derived", "spatial")
dir.create(sp_dir, recursive = TRUE, showWarnings = FALSE)

study_wbic <- c(Escanaba = 2339900, Sparkling = 1881900)

crs_us <- 5070   # CONUS Albers equal area
crs_wi <- 3071   # Wisconsin Transverse Mercator (NAD83(HARN))

# ------------------------------------------------------------
# Data
# ------------------------------------------------------------

cache_sf <- function(name, fetch) {
  f <- file.path(sp_dir, paste0(name, ".gpkg"))
  if (!file.exists(f)) st_write(fetch(), f, quiet = TRUE)
  st_read(f, quiet = TRUE)
}

# WI DNR 24K hydrography lakes (ArcGIS REST, returns GeoJSON)
dnr_lakes_url <- paste0(
  "https://dnrmaps.wi.gov/arcgis/rest/services/WT_SWDV/",
  "WY_INLAND_WATER_RESOURCES/MapServer/3/query"
)

query_dnr_lakes <- function(...) {
  q <- list(outFields = "WATERBODY_ROW_NAME,WATERBODY_WBIC,HYDROTYPE",
            outSR = 4326, f = "geojson", ...)
  url <- httr::modify_url(dnr_lakes_url, query = q)
  st_read(url, quiet = TRUE)
}

states <- cache_sf("us_states", function() {
  states(cb = TRUE, resolution = "5m", year = 2022) |>
    filter(!STUSPS %in% c("AK", "HI", "PR", "VI", "GU", "MP", "AS"))
})

wi_counties <- cache_sf("wi_counties", function() {
  counties(state = "WI", cb = TRUE, resolution = "500k", year = 2022)
})

study_lakes <- cache_sf("study_lakes", function() {
  query_dnr_lakes(where = sprintf("WATERBODY_WBIC IN (%s)",
                                  paste(study_wbic, collapse = ",")))
}) |>
  mutate(lake = names(study_wbic)[match(WATERBODY_WBIC, study_wbic)]) |>
  group_by(lake, WATERBODY_WBIC) |>
  summarise(.groups = "drop")

# Extent of the lake panel: both lakes plus a buffer
lake_box <- study_lakes |>
  st_transform(crs_wi) |>
  st_bbox() |>
  st_as_sfc() |>
  st_buffer(2500, endCapStyle = "SQUARE", joinStyle = "MITRE") |>
  st_bbox() |>
  st_as_sfc()

# All other lakes inside the lake panel, for context
context_lakes <- cache_sf("context_lakes", function() {
  bb <- st_bbox(st_transform(lake_box, 4326))
  query_dnr_lakes(
    where = "1=1",
    geometry = paste(bb[c("xmin", "ymin", "xmax", "ymax")], collapse = ","),
    geometryType = "esriGeometryEnvelope",
    inSR = 4326,
    spatialRel = "esriSpatialRelIntersects"
  )
}) |>
  filter(!WATERBODY_WBIC %in% study_wbic)

# ------------------------------------------------------------
# Styling
# ------------------------------------------------------------

col_land    <- "grey96"
col_other   <- "grey88"
col_water   <- "#cfe3f0"
col_lake    <- "#9ecae1"
col_wi      <- "grey80"
col_vilas   <- "#e6a03b"
col_study   <- "#08519c"
col_box     <- "#b2182b"

map_theme <- theme_void(base_size = 10) +
  theme(panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.4),
        plot.margin = margin(4, 4, 4, 4),
        plot.tag = element_text(face = "bold"))

# Latitude/longitude tick labels around the panel edge (no grid lines)
latlon_theme <- theme(axis.text = element_text(size = 6.5, colour = "grey25"),
                      axis.text.y = element_text(angle = 90, hjust = 0.5),
                      axis.ticks = element_line(colour = "grey30", linewidth = 0.3),
                      axis.ticks.length = unit(2, "pt"),
                      panel.grid = element_blank())

north <- function(location = "tr", height = 1.1) {
  annotation_north_arrow(location = location, which_north = "true",
                         height = unit(height, "cm"), width = unit(height, "cm"),
                         pad_x = unit(0.2, "cm"), pad_y = unit(0.2, "cm"),
                         style = north_arrow_fancy_orienteering(text_size = 7))
}

scale_bar <- function(location = "bl", width_hint = 0.3) {
  annotation_scale(location = location, width_hint = width_hint,
                   unit_category = "metric", style = "ticks",
                   text_cex = 0.7, line_width = 0.6,
                   pad_x = unit(0.3, "cm"), pad_y = unit(0.3, "cm"))
}

# ------------------------------------------------------------
# Panel A: conterminous US with Wisconsin highlighted
# ------------------------------------------------------------

states_us <- st_transform(states, crs_us)
wi_us     <- filter(states_us, STUSPS == "WI")

p_us <- ggplot() +
  geom_sf(data = states_us, fill = col_land, colour = "grey60", linewidth = 0.15) +
  geom_sf(data = wi_us, fill = col_box, colour = col_box, linewidth = 0.3) +
  coord_sf(crs = crs_us, datum = NA, expand = FALSE) +
  map_theme +
  theme(panel.background = element_rect(fill = "white", colour = NA))

# ------------------------------------------------------------
# Panel B: Wisconsin with Vilas County highlighted
# ------------------------------------------------------------

states_wi <- st_transform(states, crs_wi)
wi        <- filter(states_wi, STUSPS == "WI")
counties  <- st_transform(wi_counties, crs_wi)
vilas     <- filter(counties, NAME == "Vilas")

wi_lim <- st_bbox(st_buffer(wi, 20000))

p_wi <- ggplot() +
  geom_sf(data = states_wi, fill = col_other, colour = "grey60", linewidth = 0.2) +
  geom_sf(data = counties, fill = "white", colour = "grey70", linewidth = 0.15) +
  geom_sf(data = wi, fill = NA, colour = "grey25", linewidth = 0.4) +
  geom_sf(data = vilas, fill = col_vilas, colour = "grey25", linewidth = 0.3) +
  geom_sf(data = st_centroid(st_transform(study_lakes, crs_wi)),
          shape = 21, size = 1.8, fill = col_study, colour = "white", stroke = 0.4) +
  geom_sf_text(data = vilas, aes(label = "Vilas\nCounty"), size = 2.8,
               nudge_y = -42000, nudge_x = -15000, lineheight = 0.9,
               fontface = "bold", colour = "grey15") +
  annotate("text", x = st_coordinates(st_centroid(wi))[1],
           y = st_coordinates(st_centroid(wi))[2] - 40000,
           label = "WISCONSIN", size = 4, colour = "grey35", fontface = "bold") +
  scale_bar("bl", 0.3) +
  north("tr") +
  coord_sf(crs = crs_wi, datum = 4326, expand = FALSE,
           xlim = wi_lim[c("xmin", "xmax")], ylim = wi_lim[c("ymin", "ymax")]) +
  map_theme + latlon_theme +
  theme(panel.background = element_rect(fill = col_water, colour = NA))

# US inset in the lower-left corner of the Wisconsin panel (lies over Iowa/
# Minnesota, away from Wisconsin itself)
inset_w <- 0.40
p_wi_inset <- p_wi +
  inset_element(p_us, left = 0.01, bottom = 0.10, right = 0.01 + inset_w,
                top = 0.10 + inset_w * 0.62, align_to = "panel")

# ------------------------------------------------------------
# Panels C and D: each study lake on its own
# ------------------------------------------------------------

lakes_wi  <- st_transform(study_lakes, crs_wi)
others_wi <- st_transform(context_lakes, crs_wi)

# Square window centred on a lake, with a margin around it
lake_window <- function(lk, margin = 0.3) {
  bb   <- st_bbox(lk)
  half <- max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"]) / 2 * (1 + 2 * margin)
  cx   <- mean(bb[c("xmin", "xmax")])
  cy   <- mean(bb[c("ymin", "ymax")])
  list(x = c(cx - half, cx + half), y = c(cy - half, cy + half))
}

# Regular lon/lat breaks (degrees) covering a projected window
deg_breaks <- function(win, axis, step) {
  corners <- st_sfc(st_multipoint(cbind(win$x, win$y)), crs = crs_wi) |>
    st_transform(4326) |>
    st_bbox()
  rng <- if (axis == "x") corners[c("xmin", "xmax")] else corners[c("ymin", "ymax")]
  seq(ceiling(rng[1] / step) * step, floor(rng[2] / step) * step, by = step)
}

lake_panel <- function(name) {
  lk  <- filter(lakes_wi, lake == name)
  win <- lake_window(lk)
  ggplot() +
    geom_sf(data = others_wi, fill = col_lake, colour = NA) +
    geom_sf(data = lk, fill = col_study, colour = "grey15", linewidth = 0.3) +
    scale_bar("bl", 0.3) +
    north("tr", height = 0.9) +
    # Longitude ticks every 0.01 deg so labels don't collide; latitude every 0.005
    scale_x_continuous(breaks = deg_breaks(win, "x", 0.01)) +
    scale_y_continuous(breaks = deg_breaks(win, "y", 0.005)) +
    coord_sf(crs = crs_wi, datum = 4326, expand = FALSE, xlim = win$x, ylim = win$y) +
    labs(title = paste(name, "Lake")) +
    map_theme + latlon_theme +
    theme(panel.background = element_rect(fill = col_land, colour = NA),
          plot.margin = margin(4, 14, 4, 4),
          plot.title = element_text(face = "bold", size = 10, hjust = 0.5,
                                    margin = margin(b = 3)))
}

p_esc <- lake_panel("Escanaba")
p_spa <- lake_panel("Sparkling")

# ------------------------------------------------------------
# Assemble and save
# ------------------------------------------------------------

p_map <- wrap_elements(full = p_wi_inset) + (p_esc / p_spa) +
  plot_layout(widths = c(2, 1))

ggsave(file.path(fig_dir, "study_map.png"),  p_map, width = 8.5, height = 6.4, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "study_map.pdf"),  p_map, width = 8.5, height = 6.4, bg = "white")
ggsave(file.path(fig_dir, "study_map.tiff"), p_map, width = 8.5, height = 6.4, dpi = 600,
       compression = "lzw", bg = "white")
