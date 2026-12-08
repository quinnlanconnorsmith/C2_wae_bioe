# ============================================================
# traj_helpers.R
# Shared set-up for the example-day (29 June 2022) trajectory
# figures (12_trajectory_figures.R, 13_consequence_trajectories.R):
# example fish and their depth tracks, light / oxygen / temperature
# depth-time fields extended to the lake bottom, and plot_traj().
#
# plot_traj() draws the field env_vars[[var]] (a list with data,
# option, name), so each script defines its own env_vars.
# ============================================================

source("R/00_functions.R")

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
#   (DO is extended likewise, below)
# The panels run to the lake bottom, or to the deepest fish record on the
# day if that is deeper (depth-sensor offsets), rounded up to 0.1 m
lake_bottom <- essp_hypso %>%
  group_by(lake) %>%
  summarise(bottom = max(depth_m), .groups = "drop") %>%
  left_join(fish_tracks %>%
              group_by(lake) %>%
              summarise(fish_max = max(depth, na.rm = TRUE), .groups = "drop"),
            by = "lake") %>%
  mutate(bottom = ceiling(pmax(bottom, fish_max, na.rm = TRUE) * 10) / 10) %>%
  select(lake, bottom) %>%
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
  transmute(lake, datetime = date_time, depth_m, lux = I_pred_lux,
            value = pmax(log10(I_pred_lux), 0))

# DO is stored at irregular times on a 1 m grid; extend each profile to
# the surface and the bottom (nearest value held, e.g. ES has no 0 m or
# 9 m DO), then fill to a 1-minute grid per depth
oxygen_day <- oxygen_interp %>%
  filter(datetime >= day_start, datetime < day_end) %>%
  group_by(lake) %>%
  group_modify(~ .x %>%
                 select(datetime, depth_m, do_mgl) %>%
                 complete(datetime,
                          depth_m = 0:ceiling(lake_bottom[[.y$lake]])) %>%
                 group_by(datetime) %>%
                 arrange(depth_m, .by_group = TRUE) %>%
                 mutate(do_mgl = na.approx(do_mgl, x = depth_m, na.rm = FALSE, rule = 2)) %>%
                 ungroup() %>%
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
# Plotting helpers
# ------------------------------------------------------------

# Common depth range per lake: surface to the bottom used above
lake_depth_max <- lake_bottom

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
    # Each lake gets its own colour range (from that lake's field on the day)
    scale_fill_viridis_c(option = ev$option, limits = range(env$value, na.rm = TRUE),
                         name = ev$name) +
    scale_colour_manual(values = track_col, labels = fish_labels, name = NULL,
                        guide = if (show_fish)
                          guide_legend(override.aes = list(linewidth = 1.2), order = 1,
                                       theme = fish_key_theme)
                        else "none") +
    scale_x_datetime(date_labels = "%H:%M", date_breaks = "3 hours",
                     timezone = "UTC", expand = c(0, 0),
                     limits = c(day_start, day_end)) +
    scale_y_reverse(expand = c(0, 0)) +
    # Zoom rather than set scale limits, so cells straddling the bottom
    # (e.g. 1 m DO bands) are clipped, not dropped
    coord_cartesian(ylim = c(lake_depth_max[[lake_code]], 0), expand = FALSE) +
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

# Vertical stack of fields for one lake; the fish legend goes under the
# bottom panel and only the bottom panel keeps its time axis
plot_traj_stack <- function(lake_code, vars) {
  n <- length(vars)
  panels <- lapply(seq_len(n), function(i) {
    if (i < n) {
      plot_traj(lake_code, vars[i], show_x = FALSE, show_fish = FALSE)
    } else {
      plot_traj(lake_code, vars[i]) +
        theme(legend.position = "right") +
        guides(colour = guide_legend(position = "bottom", direction = "horizontal",
                                     override.aes = list(linewidth = 1.2),
                                     theme = fish_key_theme))
    }
  })
  wrap_plots(panels, ncol = 1) +
    plot_layout(guides = "keep") +
    plot_annotation(title = lake_names[[lake_code]], tag_levels = "a",
                    theme = theme(plot.title = element_text(face = "bold", size = 13))) &
    theme(plot.tag = element_text(face = "bold"))
}
