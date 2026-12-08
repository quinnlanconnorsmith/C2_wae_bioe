# ============================================================
# 04_do_diel_explore.R
# Figures and checks for the diel dissolved-oxygen (DO) cycle.
# Nothing in derived/ is written here.
#
# 01_data_prep.R builds an average diel DO cycle per lake from the
# 2024 minute-resolution sondes and adds it to the weekly-profile
# DO at every depth (do_mgl; the profile-only value is kept as
# do_profile_mgl). This script shows the sonde cycles and compares
# fish DO use, availability, OVL and an example day with and
# without the cycle. The settings and functions it uses
# (sensor clock shifts, read_sondes, make_cycle, add_diel) are in
# 00_functions.R.
#
# Requires derived/*.rds from 01_data_prep.R and the two files
#   es_oxo_combine.csv, sp_oxo_combine.csv   (project root)
# Figures are written to figures/do_diel/.
# ============================================================

source("R/00_functions.R")

fig_dir <- "figures/do_diel"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Sonde cycles, with and without the clock correction
# ============================================================

sonde <- read_sondes(clock_corrected = TRUE)

sonde %>%
  group_by(lake, sensor) %>%
  summarise(first = min(datetime), last = max(datetime),
            mean_do = mean(do, na.rm = TRUE), .groups = "drop") %>%
  print()

cycle_corrected <- make_cycle(make_anomalies(sonde))
cycle_as_recorded <- make_cycle(make_anomalies(read_sondes(clock_corrected = FALSE)))

# The same cycle 01_data_prep.R applied
diel_cycle <- read_derived("diel_cycle")

diel_cycle %>%
  group_by(lake) %>%
  summarise(
    sensors = first(n_sensors),
    peak_time = tod_bin[which.max(do_anom)] / 60,
    low_time = tod_bin[which.min(do_anom)] / 60,
    amplitude_mg_l = max(do_anom) - min(do_anom),
    .groups = "drop"
  ) %>%
  print()

# Weekly profiles were taken around midday; how far is midday from
# the daily mean in this cycle?
profile_times <- read_csv("oxygen_df.csv", show_col_types = FALSE) %>%
  mutate(datetime = mdy_hm(date_time),
         lake = case_when(lake == "Escanaba" ~ "ES",
                          lake == "Sparkling" ~ "SP",
                          TRUE ~ lake)) %>%
  filter(month(datetime) %in% 5:9) %>%
  distinct(lake, datetime) %>%
  mutate(tod_bin = floor((hour(datetime) * 60 + minute(datetime)) / diel_bin_min) * diel_bin_min) %>%
  left_join(diel_cycle %>% select(lake, tod_bin, do_anom), by = c("lake", "tod_bin"))

profile_times %>%
  group_by(lake) %>%
  summarise(profiles = n(),
            median_time = median(hour(datetime) + minute(datetime) / 60),
            mean_anomaly_at_profile = mean(do_anom, na.rm = TRUE),
            .groups = "drop") %>%
  print()

# ------------------------------------------------------------
# Cycle figures
# ------------------------------------------------------------

p_sensors <- bind_rows(
  cycle_as_recorded$per_sensor %>% mutate(version = "As recorded"),
  cycle_corrected$per_sensor %>% mutate(version = "Clock-corrected")
) %>%
  left_join(sensor_clock_shift_h %>% mutate(shifted = "Shifted sensor"),
            by = c("lake", "sensor")) %>%
  mutate(shifted = replace_na(shifted, "Unshifted sensor")) %>%
  ggplot(aes(tod_bin / 60, do_anom, group = sensor, color = shifted)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_line(linewidth = 0.7) +
  facet_grid(lake ~ version) +
  scale_x_continuous(breaks = seq(0, 24, 4)) +
  scale_color_manual(values = c("Shifted sensor" = "firebrick",
                                "Unshifted sensor" = "grey30")) +
  theme_classic() +
  labs(x = "Time of day (fish clock, CDT)",
       y = "DO minus daily mean (mg/L)", color = NULL,
       title = "Per-sensor diel DO cycles")

p_cycle <- bind_rows(
  cycle_as_recorded$lake %>% mutate(version = "As recorded"),
  cycle_corrected$lake %>% mutate(version = "Clock-corrected")
) %>%
  ggplot(aes(tod_bin / 60, do_anom, color = version)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_ribbon(data = cycle_corrected$lake %>% mutate(version = "Clock-corrected"),
              aes(ymin = do_anom - do_anom_sd, ymax = do_anom + do_anom_sd,
                  fill = version), color = NA, alpha = 0.15) +
  geom_line(linewidth = 1) +
  facet_wrap(~ lake) +
  scale_x_continuous(breaks = seq(0, 24, 4)) +
  scale_color_manual(values = c("As recorded" = "grey60",
                                "Clock-corrected" = "steelblue")) +
  scale_fill_manual(values = c("Clock-corrected" = "steelblue"), guide = "none") +
  theme_classic() +
  labs(x = "Time of day (fish clock, CDT)",
       y = "DO minus daily mean (mg/L)", color = NULL,
       title = "Average diel DO cycle applied to each lake",
       subtitle = "Ribbon = SD across sensors")

ggsave(file.path(fig_dir, "cycle_per_sensor.png"), p_sensors, width = 10, height = 6, dpi = 120)
ggsave(file.path(fig_dir, "cycle_lake.png"), p_cycle, width = 10, height = 4, dpi = 120)

# ============================================================
# 2. Fish DO and availability with and without the cycle
#    derived/ holds both: do_mgl (with cycle), do_profile_mgl
# ============================================================

fish_do       <- read_derived("fish_do")
oxygen_interp <- read_derived("oxygen_interp")
hypso_layers  <- read_derived("hypso_layers")
valid_fish    <- read_derived("valid_fish")

profiles_only <- function(df) mutate(df, do_mgl = do_profile_mgl)

fish_do_diel       <- fish_do
oxygen_interp_diel <- oxygen_interp
fish_do            <- profiles_only(fish_do)
oxygen_interp      <- profiles_only(oxygen_interp)

bind_rows(
  fish_do %>% mutate(version = "Profiles only"),
  fish_do_diel %>% mutate(version = "With diel cycle")
) %>%
  group_by(lake, version) %>%
  summarise(mean_do = mean(do_mgl), sd_do = sd(do_mgl),
            p05 = quantile(do_mgl, 0.05), p95 = quantile(do_mgl, 0.95),
            below_2 = mean(do_mgl < 2), .groups = "drop") %>%
  print()

# ============================================================
# 3. DO use vs availability, with and without the cycle
#    (same 0.5 mg/L bins and volume weighting as 02_habitat_use.R)
# ============================================================

do_breaks <- seq(0, 13, by = 0.5)
do_lookup <- tibble(
  do_bin = cut(head(do_breaks, -1), breaks = do_breaks, include.lowest = TRUE, right = FALSE),
  do_mid = head(do_breaks, -1) + 0.25
)
bin_do <- function(x) cut(x, breaks = do_breaks, include.lowest = TRUE, right = FALSE)

do_distributions <- function(fish_df, oxy_df, version) {
  avail <- oxy_df %>%
    left_join(hypso_layers %>% select(lake, depth_top, layer_volume_m3),
              by = c("lake", "depth_m" = "depth_top")) %>%
    filter(!is.na(layer_volume_m3)) %>%
    mutate(do_bin = bin_do(do_mgl)) %>%
    group_by(lake, do_bin) %>%
    summarise(w = sum(layer_volume_m3), .groups = "drop") %>%
    complete(lake, do_bin = do_lookup$do_bin, fill = list(w = 0)) %>%
    group_by(lake) %>% mutate(prop = w / sum(w)) %>% ungroup()

  # Empty bins are filled with 0 so every curve spans the full axis
  pop <- fish_df %>%
    mutate(do_bin = bin_do(do_mgl)) %>%
    count(lake, do_bin) %>%
    complete(lake, do_bin = do_lookup$do_bin, fill = list(n = 0)) %>%
    group_by(lake) %>% mutate(prop = n / sum(n)) %>% ungroup()

  ind <- fish_df %>%
    mutate(do_bin = bin_do(do_mgl)) %>%
    count(lake, fish_id, do_bin) %>%
    group_by(lake, fish_id) %>%
    complete(do_bin = do_lookup$do_bin, fill = list(n = 0)) %>%
    mutate(prop = n / sum(n)) %>% ungroup()

  list(avail = avail, pop = pop, ind = ind) %>%
    map(~ .x %>% left_join(do_lookup, by = "do_bin") %>% mutate(version = version))
}

dist_profiles <- do_distributions(fish_do, oxygen_interp, "Profiles only")
dist_diel     <- do_distributions(fish_do_diel, oxygen_interp_diel, "With diel cycle")
dists <- map2(dist_profiles, dist_diel, bind_rows)

# Example fish used in the habitat figures
fish_groups <- tribble(
  ~lake, ~type,     ~fish_id,
  "ES",  "Average", "ES_74",
  "ES",  "Extreme", "ES_70",
  "SP",  "Average", "SP_54",
  "SP",  "Extreme", "SP_40"
) %>%
  mutate(panel = paste(lake, type, fish_id, sep = " - "))

panelize <- function(df) {
  df %>% inner_join(fish_groups %>% select(lake, panel), by = "lake",
                    relationship = "many-to-many")
}

p_selected <- ggplot() +
  geom_area(data = panelize(dists$avail), aes(do_mid, prop),
            fill = "grey75", alpha = 0.7) +
  geom_line(data = panelize(dists$pop), aes(do_mid, prop),
            color = "steelblue", linetype = "dashed") +
  geom_line(data = dists$ind %>% inner_join(fish_groups, by = c("lake", "fish_id")),
            aes(do_mid, prop), color = "black", linewidth = 1) +
  facet_grid(version ~ panel) +
  theme_classic() +
  labs(x = "Dissolved oxygen (mg/L)", y = "Proportion",
       title = "Example fish: DO use vs availability, without and with the diel cycle",
       subtitle = "Grey = volume-weighted availability, blue dashed = population, black = individual")

ggsave(file.path(fig_dir, "selected_fish_do.png"), p_selected, width = 12, height = 6, dpi = 120)

plot_lake_all <- function(lake_code) {
  ggplot() +
    geom_line(data = dists$ind %>% filter(lake == lake_code),
              aes(do_mid, prop, color = version), linewidth = 0.6) +
    facet_wrap(~ fish_id) +
    scale_color_manual(values = c("Profiles only" = "grey50",
                                  "With diel cycle" = "firebrick")) +
    theme_classic() +
    theme(legend.position = "top") +
    labs(x = "Dissolved oxygen (mg/L)", y = "Proportion", color = NULL,
         title = paste(lake_code, "- individual DO use without and with the diel cycle"))
}

ggsave(file.path(fig_dir, "all_fish_ES.png"), plot_lake_all("ES"), width = 12, height = 9, dpi = 110)
ggsave(file.path(fig_dir, "all_fish_SP.png"), plot_lake_all("SP"), width = 12, height = 8, dpi = 110)

# ============================================================
# 4. Oxygen OVL with and without the cycle
#    (same leave-one-fish-out OVL as 02_habitat_use.R)
# ============================================================

ovl_loo <- function(df, n_grid = 500, n_min = 20) {
  df <- filter(df, is.finite(value))
  x_min <- min(df$value); x_max <- max(df$value)
  ind <- df %>%
    group_by(fish_id) %>%
    group_modify(~ {
      v <- .x$value
      if (length(v) < n_min || n_distinct(v) < 2) return(tibble())
      d <- density(v, from = x_min, to = x_max, n = n_grid)
      area <- sum(diff(d$x) * (head(d$y, -1) + tail(d$y, -1)) / 2)
      tibble(x = d$x, density = d$y / area)
    }) %>%
    ungroup()
  ind %>%
    group_by(x) %>%
    mutate(n_fish = n(),
           loo = pmax((n_fish * mean(density) - density) / (n_fish - 1), 0)) %>%
    group_by(fish_id) %>%
    arrange(x, .by_group = TRUE) %>%
    summarise(OVL = sum(diff(x) * (pmin(head(density, -1), head(loo, -1)) +
                                     pmin(tail(density, -1), tail(loo, -1))) / 2),
              .groups = "drop")
}

ovl_for <- function(fish_df) {
  fish_df %>%
    filter(fish_id %in% valid_fish$fish_id) %>%
    select(fish_id, lake, value = do_mgl) %>%
    group_by(lake) %>%
    group_modify(~ ovl_loo(.x)) %>%
    ungroup()
}

ovl_compare <- inner_join(
  ovl_for(fish_do), ovl_for(fish_do_diel),
  by = c("lake", "fish_id"), suffix = c("_profiles", "_diel")
) %>%
  mutate(change = OVL_diel - OVL_profiles)

ovl_compare %>%
  group_by(lake) %>%
  summarise(fish = n(),
            mean_profiles = mean(OVL_profiles), mean_diel = mean(OVL_diel),
            r = cor(OVL_profiles, OVL_diel),
            max_abs_change = max(abs(change)), .groups = "drop") %>%
  print()

ovl_compare %>% filter(fish_id %in% fish_groups$fish_id) %>% print()

p_ovl <- ggplot(ovl_compare, aes(OVL_profiles, OVL_diel, color = lake)) +
  geom_abline(linetype = "dashed", color = "grey60") +
  geom_point(size = 2.5) +
  coord_equal() +
  scale_color_manual(values = c("ES" = "chocolate", "SP" = "dodgerblue4")) +
  theme_classic() +
  labs(x = "Oxygen OVL, profiles only", y = "Oxygen OVL, with diel cycle",
       color = NULL, title = "Individual-population oxygen overlap")

ggsave(file.path(fig_dir, "ovl_oxygen.png"), p_ovl, width = 6, height = 6, dpi = 120)


# ============================================================
# 5. Example-day DO heatmaps (29 June 2022), as in the trajectory
#    plots of 02_habitat_use.R: profile-only DO vs DO with the
#    diel cycle, with the same fish depth tracks on top.
# ============================================================

archival_essp_full <- read_derived("archival_essp_full")
traj_day <- as.Date("2022-06-29")
traj_fish <- tribble(
  ~lake, ~fish_id, ~track,
  "ES",  "ES_01",  "ES_01",
  "SP",  "SP_40",  "SP_40",
  "SP",  "SP_54",  "SP_54"
)

# DO on a 1-minute x 1 m grid for one lake-day, filled between fish
# timestamps by linear interpolation (as in 02)
do_day_grid <- function(lake_code) {
  oxygen_interp %>%
    filter(lake == lake_code,
           datetime >= as.POSIXct(traj_day, tz = "UTC"),
           datetime <  as.POSIXct(traj_day + 1, tz = "UTC")) %>%
    # profile-only DO, refilled per minute; the cycle is added after
    select(lake, datetime, depth_m, do_mgl) %>%
    complete(datetime = seq(min(datetime), max(datetime), by = "1 min"),
             depth_m) %>%
    arrange(depth_m, datetime) %>%
    group_by(depth_m) %>%
    mutate(do_mgl = na.approx(do_mgl, x = datetime, na.rm = FALSE)) %>%
    ungroup() %>%
    mutate(lake = lake_code)
}

do_day <- map_dfr(c("ES", "SP"), do_day_grid)

do_day_both <- bind_rows(
  do_day %>% mutate(version = "Profiles only"),
  add_diel(do_day, "datetime", diel_cycle) %>% mutate(version = "With diel cycle")
) %>%
  filter(!is.na(do_mgl))

fish_tracks <- archival_essp_full %>%
  inner_join(traj_fish, by = c("lake", "fish_id")) %>%
  filter(date_time >= as.POSIXct(traj_day, tz = "UTC"),
         date_time <  as.POSIXct(traj_day + 1, tz = "UTC")) %>%
  select(lake, track, date_time, depth_corr)

do_limits <- range(do_day_both$do_mgl)

plot_do_heatmap <- function(lake_code) {
  ggplot() +
    geom_tile(data = do_day_both %>% filter(lake == lake_code),
              aes(datetime, -depth_m, fill = do_mgl)) +
    geom_path(data = fish_tracks %>% filter(lake == lake_code),
              aes(date_time, -depth_corr, linetype = track),
              color = "white", linewidth = 0.8) +
    facet_wrap(~ version, ncol = 1) +
    scale_fill_viridis_c(option = "inferno", limits = do_limits,
                         name = "Dissolved oxygen (mg/L)") +
    scale_x_datetime(date_labels = "%H:%M", date_breaks = "3 hours", timezone = "UTC",
                     expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    theme_classic() +
    labs(x = "Time of day, 29 June 2022 (CDT)", y = "Depth (m)",
         linetype = "Fish",
         title = paste(lake_code, "- DO on 29 June 2022, without and with the diel cycle"))
}

ggsave(file.path(fig_dir, "heatmap_ES_20220629.png"), plot_do_heatmap("ES"),
       width = 10, height = 7, dpi = 120)
ggsave(file.path(fig_dir, "heatmap_SP_20220629.png"), plot_do_heatmap("SP"),
       width = 10, height = 8, dpi = 120)

# Difference at each depth through the day (same for every depth,
# apart from where DO would go below 0)
do_day_both %>%
  group_by(lake, version) %>%
  summarise(min_do = min(do_mgl), max_do = max(do_mgl), .groups = "drop") %>%
  print()
