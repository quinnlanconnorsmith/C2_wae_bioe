# ============================================================
# 07_habitat_3d_light.R
# EXPLORATORY - 3D habitat figure with a light axis.
#
# Same idea as 06_habitat_3d.R, but the axes are temperature,
# dissolved oxygen (DO) and light (log10 lux) instead of
# temperature, DO and depth. Depth is still shown on hover.
#   Available habitat = every hour x 1 m depth cell, binned by
#     temperature, DO and light and weighted by the water volume of
#     its depth layer, drawn as a shaded region.
#   Fish = every hourly position of every analysis fish (one colour
#     per fish) plus a diamond at each fish's average. Buttons at the
#     top switch the fish colours between fish identity and depth, so
#     all four variables can be seen on one figure.
#
# Two versions are written per lake: all hours, and daytime only
# (08:00-19:59, the same window as the light habitat-use analysis).
# The daytime version drops the night-time band at 0.1 lux (the
# light model sets night readings to 0.1 lux) and makes each fish's
# average light a daytime average.
#
# Light is floored at 0.01 lux (log10 = -2): the attenuation model
# gives vanishingly small values in deep or night-time water (down
# to ~1e-30 lux), which would otherwise stretch the axis across 30
# orders of magnitude. Everything at the floor reads as "dark".
#
# Requires derived/*.rds from 01_data_prep.R and the plotly package.
# Writes figures/habitat_3d/habitat_3d_light_<lake>.html (all hours)
# and habitat_3d_light_day_<lake>.html (daytime).
# ============================================================

source("R/00_functions.R")
library(plotly)

fig_dir <- "figures/habitat_3d"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

light_floor_lux <- 0.01
temp_bin  <- 0.5    # deg C
do_bin    <- 0.5    # mg/L
light_bin <- 0.25   # log10 lux

day_hours <- 8:19   # 08:00-19:59

log_light <- function(lux) log10(pmax(lux, light_floor_lux))

# ============================================================
# 1. Available habitat: hour x 1 m cells with temperature, DO, light
# ============================================================

do_hourly <- read_derived("oxygen_interp") %>%
  mutate(datetime_hour = floor_date(with_tz(datetime, "UTC"), "hour")) %>%
  group_by(lake, datetime_hour, depth_m) %>%
  summarise(do_mgl = mean(do_mgl), .groups = "drop")

available <- read_derived("temp_vertical") %>%
  inner_join(do_hourly, by = c("lake", "datetime_hour", "depth_m")) %>%
  inner_join(read_derived("light_hourly"),
             by = c("lake", "datetime_hour", "depth_m")) %>%
  inner_join(read_derived("hypso_layers") %>%
               select(lake, depth_top, layer_volume_m3),
             by = c("lake", "depth_m" = "depth_top")) %>%
  mutate(light_log = log_light(light_lux))

available %>%
  group_by(lake) %>%
  summarise(cells = n(), hours = n_distinct(datetime_hour),
            depths = paste(range(depth_m), collapse = "-"),
            share_at_floor = weighted.mean(light_lux <= light_floor_lux, layer_volume_m3),
            .groups = "drop") %>%
  print()

# Volume-weighted share of water-hours in each temperature x DO x
# light bin (sums to 1 per lake); empty bins filled with 0
habitat_grid <- function(lake_code, avail = available) {
  d <- avail %>%
    filter(lake == lake_code) %>%
    mutate(t = floor(temp_c / temp_bin) * temp_bin + temp_bin / 2,
           o = floor(do_mgl / do_bin) * do_bin + do_bin / 2,
           l = floor(light_log / light_bin) * light_bin + light_bin / 2) %>%
    group_by(t, o, l) %>%
    summarise(w = sum(layer_volume_m3), .groups = "drop") %>%
    mutate(share = w / sum(w))

  expand_grid(
    t = seq(min(d$t) - temp_bin, max(d$t) + temp_bin, by = temp_bin),
    o = seq(max(min(d$o) - do_bin, do_bin / 2), max(d$o) + do_bin, by = do_bin),
    l = seq(min(d$l) - light_bin, max(d$l) + light_bin, by = light_bin)
  ) %>%
    mutate(across(c(t, o, l), ~ round(.x, 4))) %>%
    left_join(d %>% mutate(across(c(t, o, l), ~ round(.x, 4))) %>%
                select(t, o, l, share),
              by = c("t", "o", "l")) %>%
    mutate(share = replace_na(share, 0))
}

# ============================================================
# 2. Fish: hourly temperature, DO, light and depth
#    Hourly light = mean lux in that hour, then log10 (floored)
# ============================================================

valid_fish <- read_derived("valid_fish")

fish_hourly <- read_derived("fish_do") %>%
  inner_join(read_derived("archival_essp_full") %>%
               select(fish_id, date_time, temp_c, I_pred_lux),
             by = c("fish_id", "date_time")) %>%
  filter(fish_id %in% valid_fish$fish_id, !is.na(temp_c), !is.na(I_pred_lux)) %>%
  mutate(hour = floor_date(date_time, "hour")) %>%
  group_by(lake, fish_id, hour) %>%
  summarise(temp_c = mean(temp_c), do_mgl = mean(do_mgl),
            light_log = log_light(mean(I_pred_lux)),
            depth_m = mean(depth_corr), .groups = "drop")

fish_hourly %>%
  group_by(lake) %>%
  summarise(fish = n_distinct(fish_id), fish_hours = n(),
            share_at_floor = mean(light_log <= log10(light_floor_lux)),
            .groups = "drop") %>%
  print()

# ============================================================
# 3. Interactive 3D plot per lake
# ============================================================

lake_names <- c(ES = "Escanaba Lake", SP = "Sparkling Lake")

plot_lake_3d_light <- function(lake_code, daytime = FALSE) {
  avail <- available
  fish_lake <- fish_hourly %>% filter(lake == lake_code)
  if (daytime) {
    avail <- avail %>% filter(hour(datetime_hour) %in% day_hours)
    fish_lake <- fish_lake %>% filter(hour(hour) %in% day_hours)
  }
  when <- if (daytime) "daytime (08:00-20:00)" else "all hours"

  grid <- habitat_grid(lake_code, avail) %>%
    mutate(shade = if_else(share > 0, log10(share), NA_real_))
  shade_min <- min(grid$shade, na.rm = TRUE)
  grid <- grid %>% mutate(shade = replace_na(shade, shade_min - 1))

  p <- plot_ly() %>%
    add_trace(
      data = grid, type = "volume",
      x = ~t, y = ~o, z = ~l, value = ~shade,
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

  fish_ids <- sort(unique(fish_lake$fish_id))
  fish_cols <- setNames(scales::hue_pal(l = 55)(length(fish_ids)), fish_ids)

  # Averages: light averaged on the log scale (geometric mean lux)
  centres <- fish_lake %>%
    group_by(fish_id) %>%
    summarise(temp_c = mean(temp_c), do_mgl = mean(do_mgl),
              light_log = mean(light_log), depth_m = mean(depth_m),
              hours = n(), .groups = "drop")

  # For the colour toggle: each fish trace's colour by fish and by
  # depth (traces are in order: volume, then points + average per fish)
  colour_by_fish  <- list()
  colour_by_depth <- list()
  depth_range <- range(fish_lake$depth_m)

  for (f in fish_ids) {
    pts <- fish_lake %>% filter(fish_id == f)
    cen <- centres %>% filter(fish_id == f)
    colour_by_fish  <- c(colour_by_fish, list(fish_cols[[f]], fish_cols[[f]]))
    colour_by_depth <- c(colour_by_depth, list(pts$depth_m, I(cen$depth_m)))

    p <- p %>%
      add_trace(
        data = fish_lake %>% filter(fish_id == f),
        type = "scatter3d", mode = "markers",
        x = ~temp_c, y = ~do_mgl, z = ~light_log,
        marker = list(size = 1.8, color = fish_cols[[f]], opacity = 0.35),
        name = f, legendgroup = f,
        text = ~paste0(fish_id, "<br>", format(hour, "%d %b %H:00"),
                       "<br>", round(temp_c, 1), " °C, ",
                       round(do_mgl, 1), " mg/L, ",
                       signif(10^light_log, 2), " lux, ",
                       round(depth_m, 1), " m"),
        hoverinfo = "text"
      ) %>%
      add_trace(
        data = centres %>% filter(fish_id == f),
        type = "scatter3d", mode = "markers",
        x = ~temp_c, y = ~do_mgl, z = ~light_log,
        marker = list(size = 9, color = fish_cols[[f]], opacity = 1,
                      symbol = "diamond",
                      line = list(color = "black", width = 2)),
        name = paste(f, "average"), legendgroup = f, showlegend = FALSE,
        text = ~paste0("<b>", fish_id, " average</b> (", hours, " h)",
                       "<br>", round(temp_c, 1), " °C, ",
                       round(do_mgl, 1), " mg/L, ",
                       signif(10^light_log, 2), " lux, ",
                       round(depth_m, 1), " m"),
        hoverinfo = "text"
      )
  }

  light_ticks <- seq(-2, 6, by = 2)
  fish_traces <- seq_along(colour_by_fish)   # 0-based in plotly: 1..n after the volume

  # Buttons: colour fish points by fish identity or by depth
  colour_buttons <- list(
    list(label = "Colour: fish", method = "restyle",
         args = list(list(marker.color = colour_by_fish,
                          marker.showscale = FALSE),
                     as.list(fish_traces))),
    list(label = "Colour: depth", method = "restyle",
         args = list(list(marker.color = colour_by_depth,
                          marker.colorscale = "Viridis",
                          marker.reversescale = TRUE,
                          marker.cmin = depth_range[1],
                          marker.cmax = depth_range[2],
                          marker.showscale = c(TRUE, rep(FALSE, length(fish_traces) - 1)),
                          marker.colorbar = list(title = "Depth (m)", len = 0.4,
                                                 y = 0.75, x = 1.1)),
                     as.list(fish_traces)))
  )

  p %>%
    layout(
      title = paste0(lake_names[[lake_code]], ", ", when,
                     " - temperature, oxygen and light: available habitat (shaded), hourly fish positions, fish averages (diamonds)"),
      scene = list(
        xaxis = list(title = "Temperature (°C)"),
        yaxis = list(title = "Dissolved oxygen (mg/L)"),
        zaxis = list(title = "Light (lux, log scale)",
                     tickvals = light_ticks,
                     ticktext = c("≤0.01", "1", "100", "10,000", "1,000,000")),
        camera = list(eye = list(x = 1.6, y = -1.6, z = 0.8))
      ),
      legend = list(x = 0, y = 1, itemsizing = "constant"),
      updatemenus = list(list(type = "buttons", direction = "right",
                              x = 0.5, xanchor = "center", y = 1.02, yanchor = "bottom",
                              buttons = colour_buttons))
    )
}

for (lk in c("ES", "SP")) {
  htmlwidgets::saveWidget(
    plot_lake_3d_light(lk),
    file.path(fig_dir, paste0("habitat_3d_light_", lk, ".html")),
    selfcontained = FALSE, libdir = "lib",
    title = paste(lake_names[[lk]], "3D habitat with light")
  )
  htmlwidgets::saveWidget(
    plot_lake_3d_light(lk, daytime = TRUE),
    file.path(fig_dir, paste0("habitat_3d_light_day_", lk, ".html")),
    selfcontained = FALSE, libdir = "lib",
    title = paste(lake_names[[lk]], "3D habitat with light, daytime")
  )
}

list.files(fig_dir)
