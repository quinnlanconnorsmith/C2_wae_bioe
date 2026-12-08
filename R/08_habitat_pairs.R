# ============================================================
# 08_habitat_pairs.R
# EXPLORATORY - all four habitat dimensions on one figure.
#
# A pairs plot per lake: temperature, depth, dissolved oxygen (DO)
# and light (log10 lux), shown as every 2D combination (lower
# triangle) plus each variable on its own (diagonal).
#   Grey tiles  = available habitat: every hour x 1 m depth cell,
#                 weighted by the water volume of its depth layer
#                 (darker = more water-hours, log scale)
#   Small dots  = every hourly fish position, one colour per fish
#   Diamonds    = each fish's average
#   Diagonal    = available (grey area) vs population use (line)
#
# Two versions per lake: all hours, and daytime only (08:00-19:59,
# the window used in the light habitat-use analysis).
# Light is floored at 0.01 lux, as in 07_habitat_3d_light.R.
#
# Requires derived/*.rds from 01_data_prep.R.
# Writes figures/habitat_pairs/habitat_pairs_<lake>_<all|day>.png
# ============================================================

source("R/00_functions.R")

fig_dir <- "figures/habitat_pairs"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

light_floor_lux <- 0.01
day_hours <- 8:19
log_light <- function(lux) log10(pmax(lux, light_floor_lux))

# Variables, labels and bin widths for the availability tiles
vars <- tribble(
  ~var,        ~label,                     ~bin,
  "temp_c",    "Temperature (°C)",    0.5,
  "depth_m",   "Depth (m)",                1,
  "do_mgl",    "Dissolved oxygen (mg/L)",  0.5,
  "light_log", "Light (log10 lux)",        0.25
)

lake_names  <- c(ES = "Escanaba Lake", SP = "Sparkling Lake")
lake_colors <- c(ES = "chocolate", SP = "dodgerblue4")

# ============================================================
# 1. Available habitat and fish-hours with all four variables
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
  mutate(light_log = log_light(light_lux),
         depth_m = depth_m + 0.5,          # centre of the 1 m layer
         hr = hour(datetime_hour))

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
            depth_m = mean(depth_corr), .groups = "drop") %>%
  mutate(hr = hour(hour))

# ============================================================
# 2. Panels
# ============================================================

bin_of <- function(x, w) floor(x / w) * w + w / 2

# Off-diagonal: availability tiles + fish-hours + fish averages
pair_panel <- function(avail, fish, centres, cols, xv, yv) {
  xb <- vars$bin[vars$var == xv]; yb <- vars$bin[vars$var == yv]
  tiles <- avail %>%
    mutate(x = bin_of(.data[[xv]], xb), y = bin_of(.data[[yv]], yb)) %>%
    group_by(x, y) %>%
    summarise(w = sum(layer_volume_m3), .groups = "drop") %>%
    mutate(share = w / sum(w))

  p <- ggplot() +
    geom_tile(data = tiles, aes(x, y, fill = log10(share)),
              width = xb, height = yb) +
    scale_fill_gradient(low = "#f2f2f2", high = "#4d4d4d", guide = "none") +
    geom_point(data = fish, aes(.data[[xv]], .data[[yv]], color = fish_id),
               size = 0.15, alpha = 0.08) +
    geom_point(data = centres, aes(.data[[xv]], .data[[yv]], color = fish_id),
               shape = 18, size = 3.2) +
    geom_point(data = centres, aes(.data[[xv]], .data[[yv]]),
               shape = 5, size = 2, stroke = 0.4, color = "black") +
    scale_color_manual(values = cols, guide = "none") +
    theme_classic(base_size = 9) +
    labs(x = vars$label[vars$var == xv], y = vars$label[vars$var == yv])
  if (yv == "depth_m") p <- p + scale_y_reverse()
  p
}

# Diagonal: volume-weighted availability vs population use
diag_panel <- function(avail, fish, lake_code, v) {
  p <- ggplot() +
    # availability depth comes in 1 m layers, so it is smoothed more
    geom_density(data = avail, aes(.data[[v]], weight = layer_volume_m3 / sum(layer_volume_m3)),
                 adjust = if (v == "depth_m") 2.5 else 1,
                 fill = "grey75", color = "grey50", alpha = 0.7) +
    geom_density(data = fish, aes(.data[[v]]),
                 color = lake_colors[[lake_code]], linewidth = 0.8) +
    theme_classic(base_size = 9) +
    labs(x = vars$label[vars$var == v], y = "Density")
  p
}

make_pairs <- function(lake_code, daytime = FALSE) {
  avail <- available %>% filter(lake == lake_code)
  fish  <- fish_hourly %>% filter(lake == lake_code)
  if (daytime) {
    avail <- avail %>% filter(hr %in% day_hours)
    fish  <- fish %>% filter(hr %in% day_hours)
  }
  ids <- sort(unique(fish$fish_id))
  cols <- setNames(scales::hue_pal(l = 55)(length(ids)), ids)
  centres <- fish %>%
    group_by(fish_id) %>%
    summarise(across(c(temp_c, depth_m, do_mgl, light_log), mean), .groups = "drop")

  n <- nrow(vars)
  panels <- list()
  for (i in seq_len(n)) for (j in seq_len(n)) {
    panels[[length(panels) + 1]] <-
      if (i == j) diag_panel(avail, fish, lake_code, vars$var[i])
      else if (i > j) pair_panel(avail, fish, centres, cols, vars$var[j], vars$var[i])
      else patchwork::plot_spacer()
  }

  when <- if (daytime) "daytime (08:00-20:00)" else "all hours"
  patchwork::wrap_plots(panels, ncol = n) +
    patchwork::plot_annotation(
      title = paste0(lake_names[[lake_code]], ", ", when),
      subtitle = paste("Grey = volume-weighted available habitat (darker = more water-hours);",
                       "dots = hourly fish positions, one colour per fish;",
                       "diamonds = fish averages; diagonal: grey = available, line = all fish"),
      theme = theme(plot.subtitle = element_text(size = 8))
    )
}

for (lk in c("ES", "SP")) {
  ggsave(file.path(fig_dir, paste0("habitat_pairs_", lk, "_all.png")),
         make_pairs(lk), width = 11, height = 10, dpi = 150)
  ggsave(file.path(fig_dir, paste0("habitat_pairs_", lk, "_day.png")),
         make_pairs(lk, daytime = TRUE), width = 11, height = 10, dpi = 150)
}

list.files(fig_dir)
