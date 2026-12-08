# ============================================================
# 06_habitat_3d.R
# EXPLORATORY - interactive 3D view of habitat in each lake.
#
# Available habitat = every hour x 1 m depth cell, binned by
# temperature, dissolved oxygen (DO, with the diel cycle) and depth
# and weighted by the water volume of its depth layer. It is drawn
# as a shaded region: the more water-hours with a combination, the
# more opaque that part of the region.
# Used habitat = every hourly position of every analysis fish
# (mean temperature, DO and depth in that hour), each fish in its
# own colour, plus a large marker at each fish's average. One legend
# entry per fish covers both (double-click a fish to show it alone).
#
# Requires derived/*.rds from 01_data_prep.R and the plotly package.
# Writes one HTML file per lake to figures/habitat_3d/ (open in any
# browser; keep the lib/ folder next to it).
# ============================================================

source("R/00_functions.R")
library(plotly)

fig_dir <- "figures/habitat_3d"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Bin widths for the availability grid
temp_bin <- 0.5   # deg C
do_bin   <- 0.5   # mg/L
# depth uses the 1 m hypsography layers

# ============================================================
# 1. Available habitat: hour x 1 m cells with temperature and DO
# ============================================================

temp_vertical <- read_derived("temp_vertical")
oxygen_interp <- read_derived("oxygen_interp")

# (Escanaba's 0-1 m layer uses the 1 m temperature; set in 01_data_prep.R)
hypso_layers  <- read_derived("hypso_layers")

# DO is stored at fish timestamps; average it to the hour per depth
do_hourly <- oxygen_interp %>%
  mutate(datetime_hour = floor_date(with_tz(datetime, "UTC"), "hour")) %>%
  group_by(lake, datetime_hour, depth_m) %>%
  summarise(do_mgl = mean(do_mgl), .groups = "drop")

available <- temp_vertical %>%
  inner_join(do_hourly, by = c("lake", "datetime_hour", "depth_m")) %>%
  inner_join(hypso_layers %>% select(lake, depth_top, layer_volume_m3),
             by = c("lake", "depth_m" = "depth_top"))

available %>%
  group_by(lake) %>%
  summarise(cells = n(), hours = n_distinct(datetime_hour),
            depths = paste(range(depth_m), collapse = "-"),
            .groups = "drop") %>%
  print()

# Volume-weighted share of water-hours in each
# temperature x DO x depth bin (sums to 1 per lake). Bins are
# placed at their centres; every empty bin in the box is filled
# with 0 so the 3D volume can be drawn.
habitat_grid <- function(lake_code) {
  d <- available %>%
    filter(lake == lake_code) %>%
    mutate(t = floor(temp_c / temp_bin) * temp_bin + temp_bin / 2,
           o = floor(do_mgl / do_bin) * do_bin + do_bin / 2,
           z = depth_m + 0.5) %>%
    group_by(t, o, z) %>%
    summarise(w = sum(layer_volume_m3), .groups = "drop") %>%
    mutate(share = w / sum(w))

  expand_grid(
    t = seq(min(d$t) - temp_bin, max(d$t) + temp_bin, by = temp_bin),
    o = seq(max(min(d$o) - do_bin, do_bin / 2), max(d$o) + do_bin, by = do_bin),
    z = sort(unique(d$z))
  ) %>%
    left_join(d %>% select(t, o, z, share), by = c("t", "o", "z")) %>%
    mutate(share = replace_na(share, 0))
}

# ============================================================
# 2. Used habitat: hourly positions of every analysis fish
# ============================================================

valid_fish <- read_derived("valid_fish")

fish_hourly <- read_derived("fish_do") %>%
  inner_join(read_derived("archival_essp_full") %>%
               select(fish_id, date_time, temp_c),
             by = c("fish_id", "date_time")) %>%
  filter(fish_id %in% valid_fish$fish_id, !is.na(temp_c)) %>%
  mutate(hour = floor_date(date_time, "hour")) %>%
  group_by(lake, fish_id, hour) %>%
  summarise(temp_c = mean(temp_c), do_mgl = mean(do_mgl),
            depth_m = mean(depth_corr), .groups = "drop")

fish_hourly %>%
  group_by(lake) %>%
  summarise(fish = n_distinct(fish_id), fish_hours = n(), .groups = "drop") %>%
  print()

# ============================================================
# 3. Interactive 3D plot per lake
# ============================================================

lake_names  <- c(ES = "Escanaba Lake", SP = "Sparkling Lake")
lake_colors <- c(ES = "chocolate", SP = "dodgerblue4")

plot_lake_3d <- function(lake_code) {
  grid <- habitat_grid(lake_code)
  # Shade on a log scale so thinly used corners of the habitat
  # space still show, without the densest bins swamping the rest
  grid <- grid %>% mutate(shade = if_else(share > 0, log10(share), NA_real_))
  shade_min <- min(grid$shade, na.rm = TRUE)
  grid <- grid %>% mutate(shade = replace_na(shade, shade_min - 1))

  p <- plot_ly() %>%
    add_trace(
      data = grid, type = "volume",
      x = ~t, y = ~o, z = ~z, value = ~shade,
      isomin = shade_min, isomax = max(grid$shade),
      opacity = 0.25, surface = list(count = 12),
      opacityscale = list(c(0, 0.15), c(0.5, 0.5), c(1, 1)),
      colorscale = list(c(0, "#f0f0f0"), c(1, "#525252")),
      showscale = TRUE,
      colorbar = list(title = "Available<br>(log10 share of<br>water-hours)",
                      len = 0.5, y = 0.25),
      name = "Available habitat", showlegend = TRUE,
      hoverinfo = "skip"
    )

  fish_lake <- fish_hourly %>% filter(lake == lake_code)
  fish_ids <- sort(unique(fish_lake$fish_id))
  # One distinct colour per fish
  fish_cols <- setNames(scales::hue_pal(l = 55)(length(fish_ids)), fish_ids)

  centres <- fish_lake %>%
    group_by(fish_id) %>%
    summarise(temp_c = mean(temp_c), do_mgl = mean(do_mgl),
              depth_m = mean(depth_m), hours = n(), .groups = "drop")

  for (f in fish_ids) {
    p <- p %>%
      add_trace(
        data = fish_lake %>% filter(fish_id == f),
        type = "scatter3d", mode = "markers",
        x = ~temp_c, y = ~do_mgl, z = ~depth_m,
        marker = list(size = 1.8, color = fish_cols[[f]], opacity = 0.35),
        name = f, legendgroup = f,
        text = ~paste0(fish_id, "<br>", format(hour, "%d %b %H:00"),
                       "<br>", round(temp_c, 1), " \u00b0C, ",
                       round(do_mgl, 1), " mg/L, ", round(depth_m, 1), " m"),
        hoverinfo = "text"
      ) %>%
      add_trace(
        data = centres %>% filter(fish_id == f),
        type = "scatter3d", mode = "markers",
        x = ~temp_c, y = ~do_mgl, z = ~depth_m,
        marker = list(size = 9, color = fish_cols[[f]], opacity = 1,
                      symbol = "diamond",
                      line = list(color = "black", width = 2)),
        name = paste(f, "average"), legendgroup = f, showlegend = FALSE,
        text = ~paste0("<b>", fish_id, " average</b> (", hours, " h)",
                       "<br>", round(temp_c, 1), " \u00b0C, ",
                       round(do_mgl, 1), " mg/L, ", round(depth_m, 1), " m"),
        hoverinfo = "text"
      )
  }

  p %>%
    layout(
      title = paste(lake_names[[lake_code]],
                    "- available habitat (shaded), hourly fish positions and each fish's average (diamonds)"),
      scene = list(
        xaxis = list(title = "Temperature (°C)"),
        yaxis = list(title = "Dissolved oxygen (mg/L)"),
        zaxis = list(title = "Depth (m)", autorange = "reversed"),
        camera = list(eye = list(x = 1.6, y = -1.6, z = 0.8))
      ),
      legend = list(x = 0, y = 1, itemsizing = "constant")
    )
}

for (lk in c("ES", "SP")) {
  htmlwidgets::saveWidget(
    plot_lake_3d(lk),
    file.path(fig_dir, paste0("habitat_3d_", lk, ".html")),
    selfcontained = FALSE, libdir = "lib",
    title = paste(lake_names[[lk]], "3D habitat")
  )
}

list.files(fig_dir)
