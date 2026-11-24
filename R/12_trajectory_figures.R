# ============================================================
# 12_trajectory_figures.R
# Example-day (29 June 2022) depth trajectories of two walleye per
# lake - one "average" and one "extreme" fish - drawn over the
# light, dissolved oxygen and temperature depth-time fields.
#
# Saves, per lake, one panel per variable and a combined vertical
# figure (light / oxygen / temperature).
#
# Requires derived/*.rds from 01_data_prep.R.
# ============================================================

source("R/00_functions.R")

fig_dir <- "figures/trajectories"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

archival_essp_full <- read_derived("archival_essp_full")
light_minute_day   <- read_derived("light_minute_day")
oxygen_interp      <- read_derived("oxygen_interp")
temp_interp        <- read_derived("temp_interp")
essp_hypso         <- read_derived("essp_hypso")

traj_day   <- as.Date("2022-06-29")
day_start  <- as.POSIXct(traj_day, tz = "UTC")
day_end    <- as.POSIXct(traj_day + 1, tz = "UTC")

lake_names <- c(ES = "Escanaba Lake", SP = "Sparkling Lake")

# ------------------------------------------------------------
# Example fish
# "Average": closest to the lake mean in both mean depth and depth SD
#            on the day (z-scores across fish in that lake).
# "Extreme": the deepest fish on the day.
# SP_54 / SP_40 are the fish used in the original Sparkling figures;
# the same rule picks ES_74 / ES_70 in Escanaba.
# ------------------------------------------------------------

fish_day_stats <- archival_essp_full %>%
  filter(date_time >= day_start, date_time < day_end) %>%
  group_by(lake, fish_id) %>%
  summarise(mean_depth = mean(depth_corr, na.rm = TRUE),
            sd_depth   = sd(depth_corr, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(lake) %>%
  mutate(z_mean = as.numeric(scale(mean_depth)),
         z_sd   = as.numeric(scale(sd_depth)),
         dist_from_avg = sqrt(z_mean^2 + z_sd^2)) %>%
  ungroup()

example_fish <- tribble(
  ~lake, ~role,     ~fish_id,
  "ES",  "Average", "ES_74",
  "ES",  "Extreme", "ES_70",
  "SP",  "Average", "SP_54",
  "SP",  "Extreme", "SP_40"
)

print(fish_day_stats %>%
        semi_join(example_fish, by = c("lake", "fish_id")) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))))

fish_tracks <- archival_essp_full %>%
  filter(date_time >= day_start, date_time < day_end) %>%
  inner_join(example_fish, by = c("lake", "fish_id")) %>%
  mutate(role = factor(role, levels = c("Average", "Extreme"))) %>%
  arrange(lake, role, date_time) %>%
  select(lake, role, fish_id, date_time, depth = depth_corr)

# ------------------------------------------------------------
# Environmental fields for the day
# (all times are on the stored clock, as in the fish data)
# ------------------------------------------------------------

# Lake bottom (hypsography). The light and temperature grids stop at the
# deepest sensor (ES: 7.2 m light, 7 m temperature; lake is 9 m), so for
# the figures both are extended to the bottom:
#   light       - continue Beer-Lambert decay below the grid with the
#                 attenuation coefficient at the deepest grid depth
#   temperature - hold the deepest logger's temperature down to the bottom
lake_bottom <- essp_hypso %>%
  group_by(lake) %>%
  summarise(bottom = max(depth_m), .groups = "drop") %>%
  deframe()

extend_light <- function(df, bottom) {
  deepest <- df %>%
    group_by(date_time) %>%
    slice_max(depth_m, n = 1, with_ties = FALSE) %>%
    ungroup()
  new_depths <- round(seq(max(df$depth_m) + 0.1, bottom, by = 0.1), 1)
  if (length(new_depths) == 0) return(df)
  extra <- deepest %>%
    select(date_time, z0 = depth_m, I0 = I_pred_lux, k_interp) %>%
    cross_join(tibble(depth_m = new_depths)) %>%
    mutate(I_pred_lux = I0 * exp(-k_interp * (depth_m - z0))) %>%
    select(date_time, depth_m, I_pred_lux)
  bind_rows(select(df, date_time, depth_m, I_pred_lux), extra)
}

light_day <- light_minute_day %>%
  filter(date_time >= day_start, date_time < day_end) %>%
  group_by(lake) %>%
  group_modify(~ extend_light(.x, lake_bottom[[.y$lake]])) %>%
  ungroup() %>%
  transmute(lake, datetime = date_time, depth_m,
            value = pmax(log10(I_pred_lux), 0))

# DO is stored at irregular times; fill to a 1-minute grid per depth
oxygen_day <- oxygen_interp %>%
  filter(datetime >= day_start, datetime < day_end) %>%
  group_by(lake) %>%
  group_modify(~ .x %>%
                 select(datetime, depth_m, do_mgl) %>%
                 complete(datetime = seq(day_start, day_end - 60, by = "1 min"),
                          depth_m) %>%
                 group_by(depth_m) %>%
                 arrange(datetime, .by_group = TRUE) %>%
                 mutate(do_mgl = na.approx(do_mgl, x = datetime, na.rm = FALSE, rule = 2)) %>%
                 ungroup()) %>%
  ungroup() %>%
  transmute(lake, datetime, depth_m, value = do_mgl)

# Temperature is hourly; fill to the same 1-minute grid (held flat past
# the first/last hour so the panel covers the whole day)
temp_day <- temp_interp %>%
  filter(datetime_hour >= day_start, datetime_hour < day_end) %>%
  group_by(lake) %>%
  group_modify(~ .x %>%
                 select(datetime = datetime_hour, depth_m, temp_c) %>%
                 # extend each hourly profile to the bottom (deepest value held)
                 complete(datetime,
                          depth_m = round(seq(0, lake_bottom[[.y$lake]], by = 0.1), 1)) %>%
                 group_by(datetime) %>%
                 arrange(depth_m, .by_group = TRUE) %>%
                 mutate(temp_c = na.approx(temp_c, x = depth_m, na.rm = FALSE, rule = 2)) %>%
                 ungroup() %>%
                 complete(datetime = seq(day_start, day_end - 60, by = "1 min"),
                          depth_m) %>%
                 group_by(depth_m) %>%
                 arrange(datetime, .by_group = TRUE) %>%
                 mutate(temp_c = na.approx(temp_c, x = datetime, na.rm = FALSE, rule = 2)) %>%
                 ungroup()) %>%
  ungroup() %>%
  transmute(lake, datetime, depth_m, value = temp_c)

# ------------------------------------------------------------
# Plotting
# ------------------------------------------------------------

env_vars <- list(
  light  = list(data = light_day,  option = "viridis",
                name = expression(Light~(log[10]~lux))),
  oxygen = list(data = oxygen_day, option = "inferno",
                name = "Dissolved\noxygen (mg/L)"),
  temp   = list(data = temp_day,   option = "plasma",
                name = "Temperature\n(°C)")
)

# Shared colour limits across lakes so the two lakes are comparable
for (v in names(env_vars)) {
  env_vars[[v]]$limits <- range(env_vars[[v]]$data$value, na.rm = TRUE)
}

# Common depth range per lake: deepest of any field or fish track
lake_depth_max <- bind_rows(light_day, oxygen_day, temp_day) %>%
  select(lake, depth = depth_m) %>%
  bind_rows(select(fish_tracks, lake, depth)) %>%
  group_by(lake) %>%
  summarise(max_depth = ceiling(max(depth, na.rm = TRUE)), .groups = "drop") %>%
  deframe()

# Line styling: each track gets a contrasting halo so it reads on any fill
track_col  <- c(Average = "black", Extreme = "white")
halo_col   <- c(Average = "white", Extreme = "black")

traj_theme <- theme_classic(base_size = 11) +
  theme(legend.key.height = unit(0.9, "cm"),
        legend.key.width  = unit(0.35, "cm"),
        legend.title = element_text(size = 9.5),
        legend.text  = element_text(size = 8.5),
        plot.title = element_text(face = "bold", size = 12),
        axis.line = element_blank(),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5))

# Short, wide keys for the fish-track legend
fish_key_theme <- theme(legend.key.height = unit(0.45, "cm"),
                        legend.key.width  = unit(1, "cm"),
                        legend.text = element_text(size = 10))

plot_traj <- function(lake_code, var, show_x = TRUE, show_fish = TRUE) {
  ev     <- env_vars[[var]]
  env    <- filter(ev$data, lake == lake_code)
  tracks <- filter(fish_tracks, lake == lake_code)
  labs_fish <- tracks %>%
    distinct(role, fish_id) %>%
    mutate(lab = paste0(role, " (", fish_id, ")"))
  fish_labels <- setNames(labs_fish$lab, as.character(labs_fish$role))

  p <- ggplot() +
    geom_raster(data = env, aes(datetime, depth_m, fill = value)) +
    geom_path(data = tracks, aes(date_time, depth, group = role),
              colour = halo_col[as.character(tracks$role)], linewidth = 1.6) +
    geom_path(data = tracks, aes(date_time, depth, colour = role), linewidth = 0.7) +
    scale_fill_viridis_c(option = ev$option, limits = ev$limits, name = ev$name) +
    scale_colour_manual(values = track_col, labels = fish_labels, name = NULL,
                        guide = if (show_fish)
                          guide_legend(override.aes = list(linewidth = 1.2), order = 1,
                                       theme = fish_key_theme)
                        else "none") +
    scale_x_datetime(date_labels = "%H:%M", date_breaks = "3 hours",
                     timezone = "UTC", expand = c(0, 0),
                     limits = c(day_start, day_end)) +
    scale_y_reverse(expand = c(0, 0), limits = c(lake_depth_max[[lake_code]], 0)) +
    labs(x = "Time of day (29 June 2022)", y = "Depth (m)") +
    traj_theme +
    theme(legend.key = element_rect(fill = "grey55", colour = NA),
          # Grey where a field has no data (below the deepest sensor)
          panel.background = element_rect(fill = "grey85", colour = NA))

  if (!show_x) {
    p <- p + theme(axis.title.x = element_blank(), axis.text.x = element_blank())
  }
  p
}

# Individual panels
for (lk in names(lake_names)) {
  for (v in names(env_vars)) {
    ggsave(file.path(fig_dir, sprintf("traj_%s_%s.png", lk, v)),
           plot_traj(lk, v) + labs(title = lake_names[[lk]]),
           width = 8, height = 4, dpi = 300)
  }
}

# Combined vertical figure per lake: light / oxygen / temperature
plot_traj_stack <- function(lake_code) {
  (plot_traj(lake_code, "light",  show_x = FALSE, show_fish = FALSE) /
   plot_traj(lake_code, "oxygen", show_x = FALSE, show_fish = FALSE) /
   (plot_traj(lake_code, "temp") +
      theme(legend.position = "right") +
      guides(colour = guide_legend(position = "bottom", direction = "horizontal",
                                   override.aes = list(linewidth = 1.2),
                                   theme = fish_key_theme)))) +
    plot_layout(guides = "keep") +
    plot_annotation(title = lake_names[[lake_code]], tag_levels = "a",
                    theme = theme(plot.title = element_text(face = "bold", size = 13))) &
    theme(plot.tag = element_text(face = "bold"))
}

for (lk in names(lake_names)) {
  p <- plot_traj_stack(lk)
  ggsave(file.path(fig_dir, sprintf("traj_%s_combined.png", lk)), p,
         width = 8, height = 9.5, dpi = 300)
  ggsave(file.path(fig_dir, sprintf("traj_%s_combined.pdf", lk)), p,
         width = 8, height = 9.5)
}
