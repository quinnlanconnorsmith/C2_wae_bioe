# ============================================================
# 00_functions.R
# Shared libraries, parameters and helper functions.
# Sourced at the top of every other script - nothing here
# creates data, so it is cheap to run.
# ============================================================

library(tidyverse)
library(lubridate)
library(zoo)
library(patchwork)

# Where intermediate .rds files live (written by 01_data_prep.R)
derived_dir <- "derived"

read_derived <- function(name) {
  readRDS(file.path(derived_dir, paste0(name, ".rds")))
}

save_derived <- function(obj, name) {
  saveRDS(obj, file.path(derived_dir, paste0(name, ".rds")))
}

# ------------------------------------------------------------
# FB4 respiration model for Walleye (Sander vitreus)
# Based on Kitchell et al. 1977 (Equation 2)
# ------------------------------------------------------------

RA  <- 0.0108  # Intercept of allometric function for SMR
RB  <- -0.2    # Slope of allometric function for SMR
RQ  <- 2.1     # Q10-type rate at which the function increases
RTO <- 27      # Optimum temperature for respiration
RTM <- 32      # Lethal water temperature
ACT <- 1       # Activity multiplier

# Oxycalorific coefficient (kJ per g O2)
OXY_KJ <- 13.6

# Length-weight conversion: W = a * L^b (L in cm, W in g)
# FishBase Bayesian parameters for walleye
# TODO: replace with data from GS, MW, JTM?
lw_a <- 0.00631
lw_b <- 3.15

length_mm_to_mass_g <- function(tl_mm, a = lw_a, b = lw_b) {
  a * ((tl_mm / 10) ^ b)
}

# Temperature function of FB4 respiration Equation 2 (Kitchell et
# al. 1977), the equation FB4 uses for walleye:
#   V = (RTM - T) / (RTM - RTO)
#   Z = ln(RQ) * (RTM - RTO);  Y = ln(RQ) * (RTM - RTO + 2)
#   X = Z^2 * (1 + sqrt(1 + 40 / Y))^2 / 400
#   f(T) = V^X * exp(X * (1 - V))
# f = 1 at RTO and 0 at RTM; temperatures at or above RTM give 0.
TF_calc <- function(T_C, RTO, RTM, RQ) {
  V <- pmax((RTM - T_C) / (RTM - RTO), 0)
  Z <- log(RQ) * (RTM - RTO)
  Y <- log(RQ) * (RTM - RTO + 2)
  X <- (Z^2 * (1 + sqrt(1 + 40 / Y))^2) / 400
  V^X * exp(X * (1 - V))
}

# FB4 respiration is a daily rate (g O2 per g fish per day)
respiration_FB4_daily <- function(W_g, T_C, RA, RB, RQ, RTO, RTM, ACT) {
  RA * (W_g ^ RB) * TF_calc(T_C, RTO, RTM, RQ) * ACT
}

# Hourly rate (g O2 per g fish per hour) = daily rate / 24.
# Every analysis works with hourly values (R_gO2_g_h), so this is
# the function the scripts call.
respiration_FB4 <- function(W_g, T_C, RA, RB, RQ, RTO, RTM, ACT) {
  respiration_FB4_daily(W_g, T_C, RA, RB, RQ, RTO, RTM, ACT) / 24
}

# Hourly energetic requirement (kJ/h) for a fish of a given mass
energy_kJ_h <- function(mass_g, temp_c) {
  respiration_FB4(mass_g, temp_c, RA, RB, RQ, RTO, RTM, ACT) *
    OXY_KJ * mass_g
}

# ------------------------------------------------------------
# Environmental search performance
#
# Same formulas that were repeated in build_env_space_fish(),
# build_env_space_size(), build_frontier() and env_perf:
#   swim speed  = 0.4 m/s scaled by a Gaussian thermal
#                 performance curve (optimum 22 C, sd 6)
#   reaction    = 0.05 + 0.08 * log10(lux + 1), bounded 0.05-0.30 m
#   volume      = pi * reaction^2 * distance swum per hour
#
# Adds: thermal_perf, swim_speed_m_s, reaction_dist_m,
#       distance_m_h, volume_m3_h
# ------------------------------------------------------------

add_search_performance <- function(df,
                                   opt_temp = 22,
                                   U_opt = 0.4,
                                   perf_sd = 6) {
  df %>%
    mutate(
      thermal_perf    = exp(-((temp_c - opt_temp)^2) / (2 * perf_sd^2)),
      swim_speed_m_s  = U_opt * thermal_perf,
      reaction_dist_m = 0.05 + 0.08 * log10(light_lux + 1),
      reaction_dist_m = pmin(pmax(reaction_dist_m, 0.05), 0.30),
      distance_m_h    = swim_speed_m_s * 3600,
      volume_m3_h     = pi * (reaction_dist_m^2) * distance_m_h
    )
}

# ------------------------------------------------------------
# Interpolation helpers (temperature, oxygen)
# ------------------------------------------------------------

interp_vertical_profile <- function(df_profile, grid_depths) {
  df_profile <- df_profile %>%
    filter(!is.na(depth_m), !is.na(temp_c)) %>%
    arrange(depth_m) %>%
    distinct(depth_m, .keep_all = TRUE)
  
  if (nrow(df_profile) < 2) {
    return(tibble(
      depth_m = numeric(0),
      temp_c = numeric(0)
    ))
  }
  
  out <- approx(
    x = df_profile$depth_m,
    y = df_profile$temp_c,
    xout = grid_depths,
    method = "linear",
    rule = 1
  )
  
  tibble(
    depth_m = out$x,
    temp_c = out$y
  ) %>%
    filter(!is.na(temp_c))
}

interp_do_profile <- function(df, grid_depths) {
  df <- df %>%
    arrange(depth_m) %>%
    distinct(depth_m, .keep_all = TRUE)
  
  if (nrow(df) < 2) {
    return(tibble(depth_m = numeric(0), do_mgl = numeric(0)))
  }
  
  out <- approx(
    x = df$depth_m,
    y = df$do_mgl,
    xout = grid_depths,
    rule = 1
  )
  
  tibble(
    depth_m = out$x,
    do_mgl = out$y
  ) %>%
    filter(!is.na(do_mgl))
}

interp_time_series <- function(df, target_times) {
  df <- df %>%
    arrange(datetime) %>%
    distinct(datetime, .keep_all = TRUE)
  
  if (nrow(df) < 2) {
    return(tibble(datetime = as.POSIXct(character()), do_mgl = numeric()))
  }
  
  out <- approx(
    x = as.numeric(df$datetime),
    y = df$do_mgl,
    xout = as.numeric(target_times),
    rule = 1
  )
  
  tibble(
    datetime = as.POSIXct(out$x, origin = "1970-01-01", tz = "UTC"),
    do_mgl = out$y
  ) %>%
    filter(!is.na(do_mgl))
}

# ------------------------------------------------------------
# Light attenuation: k(z) and predicted light grid for one
# HOBO time step. Only used by archive/light_grids_one_time.R
# ------------------------------------------------------------

process_time_step_midpoints <- function(df_time,
                                        delta_z = 0.1,
                                        small_light = 0.1,
                                        min_sensors = 3) {
  
  df_time <- df_time %>%
    arrange(depth_m) %>%
    mutate(light_lux = ifelse(is.na(light_lux) | light_lux <= 0,
                              small_light, light_lux))
  
  # Require enough sensors
  if (sum(df_time$light_lux > 0) < min_sensors) {
    return(list(midpoint_k = tibble(), light_grid = tibble()))
  }
  
  d <- df_time$depth_m
  I <- df_time$light_lux
  
  # ---------- 1. Bulk k ----------
  lm_fit <- lm(log(I) ~ d)
  k_bulk <- -coef(lm_fit)[2]
  I0_reg <- exp(coef(lm_fit)[1])
  
  # ---------- 2. Local midpoint k-values (NO interpolation) ----------
  k_local <- -log(I[-1] / I[-length(I)]) / diff(d)
  mid_depth <- (d[-1] + d[-length(d)]) / 2
  
  midpoint_df <- tibble(depth_mid = mid_depth,
                        k_mid = k_local)
  
  # Fix zeros: if k == 0 replace by previous k
  for (i in seq_len(nrow(midpoint_df))) {
    if (midpoint_df$k_mid[i] <= 0 &&
        i > 1) {
      midpoint_df$k_mid[i] <- midpoint_df$k_mid[i - 1]
    }
  }
  
  # ---------- 3. Interpolate k(z) only for light prediction grid ----------
  max_z <- max(d)
  grid_z <- seq(0, max_z, by = delta_z)
  
  if (nrow(midpoint_df) == 1) {
    k_interp <- rep(midpoint_df$k_mid[1], length(grid_z))
  } else {
    k_interp <- approx(x = midpoint_df$depth_mid,
                       y = midpoint_df$k_mid,
                       xout = grid_z,
                       rule = 2)$y
  }
  
  # Prevent negative / zero k
  k_interp[k_interp <= 0] <- 0.0001
  
  # ---------- 4. Integrate k(z) and compute I(z) ----------
  dz <- delta_z
  tau <- numeric(length(k_interp))
  for (i in 2:length(k_interp)) {
    tau[i] <- tau[i - 1] + 0.5*(k_interp[i - 1] + k_interp[i])*dz
  }
  
  I0 <- I0_reg
  if (is.na(I0) || I0 <= 0) {
    I0 <- I[1] * exp(midpoint_df$k_mid[1] * d[1])
  }
  
  I_pred <- I0 * exp(-tau)
  
  light_grid <- tibble(
    depth_m = grid_z,
    k_interp = k_interp,
    tau = tau,
    I_pred_lux = I_pred
  )
  
  return(list(
    midpoint_k = midpoint_df %>% mutate(k_bulk = k_bulk,
                                        I0_reg = I0_reg),
    light_grid = light_grid %>% mutate(k_bulk = k_bulk,
                                       I0_reg = I0_reg)
  ))
}


# ------------------------------------------------------------
# Diel dissolved-oxygen cycle (from the 2024 sonde deployments)
#
# Used by 01_data_prep.R (builds and applies the cycle) and
# 04_do_diel_explore.R (figures and comparisons).
# ------------------------------------------------------------

# Five ES sondes logged in UTC (confirmed); the rest logged in CST.
# Hours listed here are SUBTRACTED from their timestamps to put
# them on CST.
sensor_clock_shift_h <- tribble(
  ~lake, ~sensor,  ~shift_h,
  "ES",  "litm2",  6,
  "ES",  "litm3",  6,
  "ES",  "litnm3", 6,
  "ES",  "pel2",   6,
  "ES",  "pel3",   6
)

# Sonde files are in CST; fish timestamps are local summer time
# (CDT). Hours ADDED to sonde times so the cycle lines up with the
# fish clock.
cst_to_fish_clock_h <- 1

# Cycle resolution (minutes) and the minimum share of a day that
# must be recorded for that sensor-day to be used
diel_bin_min <- 10
min_day_coverage <- 0.95

sonde_files <- c(ES = "es_oxo_combine.csv", SP = "sp_oxo_combine.csv")

# Sonde data in long format: one row per sensor-minute.
# clock_corrected = FALSE keeps the timestamps as recorded (CST
# label), only moved onto the fish clock.
read_sondes <- function(clock_corrected = TRUE) {
  sonde <- imap_dfr(sonde_files, function(file, lake_code) {
    read_csv(file, show_col_types = FALSE) %>%
      mutate(datetime = as.POSIXct(mdy(date), tz = "UTC") + as.numeric(CST)) %>%
      select(datetime, starts_with("do_"), starts_with("temp_")) %>%
      pivot_longer(-datetime,
                   names_to = c(".value", "sensor"),
                   names_pattern = "^(do|temp)_(.*)$") %>%
      mutate(lake = lake_code)
  })
  shifts <- if (clock_corrected) sensor_clock_shift_h else sensor_clock_shift_h[0, ]
  sonde %>%
    left_join(shifts, by = c("lake", "sensor")) %>%
    mutate(shift_h = replace_na(shift_h, 0),
           datetime = datetime - shift_h * 3600 + cst_to_fish_clock_h * 3600) %>%
    select(-shift_h)
}

# Anomaly = DO minus that sensor's mean for the same day, so the
# cycle does not depend on the overall DO level (2024 vs 2022)
make_anomalies <- function(sonde) {
  sonde %>%
    filter(!is.na(do)) %>%
    mutate(day = as.Date(datetime),
           tod_min = hour(datetime) * 60 + minute(datetime)) %>%
    group_by(lake, sensor, day) %>%
    filter(n() >= min_day_coverage * 1440) %>%
    mutate(do_anom = do - mean(do),
           temp_anom = temp - mean(temp)) %>%
    ungroup() %>%
    mutate(tod_bin = floor(tod_min / diel_bin_min) * diel_bin_min)
}

# Per-sensor cycle (mean over days), then lake cycle = mean over
# sensors, so every sensor counts equally
make_cycle <- function(anom) {
  per_sensor <- anom %>%
    group_by(lake, sensor, tod_bin) %>%
    summarise(do_anom = mean(do_anom), temp_anom = mean(temp_anom),
              n_days = n_distinct(day), .groups = "drop")
  lake_cycle <- per_sensor %>%
    group_by(lake, tod_bin) %>%
    summarise(do_anom_sd = sd(do_anom),
              do_anom = mean(do_anom),
              n_sensors = n(), .groups = "drop")
  list(per_sensor = per_sensor, lake = lake_cycle)
}

# Adds the lake's cycle to profile DO at every depth:
#   do_mgl = max(do_profile_mgl + cycle(time of day), 0)
# The profile value (treated as the daily mean) is kept as
# do_profile_mgl, so applying this again does not stack cycles.
# Time of day is read on the fish clock (times stored as "UTC").
add_diel <- function(df, time_col, cycle) {
  if (!"do_profile_mgl" %in% names(df)) df <- mutate(df, do_profile_mgl = do_mgl)
  df %>%
    mutate(.clock = with_tz(.data[[time_col]], "UTC"),
           tod_bin = floor((hour(.clock) * 60 + minute(.clock)) / diel_bin_min) * diel_bin_min) %>%
    select(-.clock) %>%
    left_join(cycle %>% select(lake, tod_bin, do_anom), by = c("lake", "tod_bin")) %>%
    mutate(do_mgl = pmax(do_profile_mgl + do_anom, 0)) %>%
    select(-tod_bin, -do_anom)
}

# ------------------------------------------------------------
# Leave-one-fish-out overlap (OVL) between each fish and its
# population. df: fish_id, lake, value (one habitat dimension).
# Used by 02_habitat_use.R and 09_habitat_stats.R.
# ------------------------------------------------------------

calculate_ovl <- function(df,
                          n_grid = 500,
                          n_min = 20) {
  
  # Remove missing/non-finite observations
  df <- df %>%
    filter(is.finite(value))
  
  # Common range for all fish in this lake/habitat
  x_min <- min(df$value, na.rm = TRUE)
  x_max <- max(df$value, na.rm = TRUE)
  
  # Common x-axis
  x_grid <- seq(
    x_min,
    x_max,
    length.out = n_grid
  )
  
  # ----------------------------------------------------------
  # Individual kernel densities
  # ----------------------------------------------------------
  
  ind_dens <- df %>%
    group_by(fish_id, lake) %>%
    group_modify(~ {
      
      values <- .x$value
      
      # Require enough observations and variation
      if (
        length(values) < n_min ||
        length(unique(values)) < 2
      ) {
        return(tibble())
      }
      
      d <- density(
        values,
        from = x_min,
        to = x_max,
        n = n_grid
      )
      
      # Explicitly normalize area to 1
      area <- sum(
        diff(d$x) *
          (
            head(d$y, -1) +
              tail(d$y, -1)
          ) / 2
      )
      
      tibble(
        x = d$x,
        density = d$y / area
      )
      
    }) %>%
    ungroup()
  
  
  # ----------------------------------------------------------
  # Population density
  #
  # Every fish receives equal weight.
  # ----------------------------------------------------------
  
  pop_dens <- ind_dens %>%
    group_by(lake, x) %>%
    summarise(
      pop_density = mean(density),
      n_fish = n(),
      .groups = "drop"
    )
  
  
  # ----------------------------------------------------------
  # Leave-one-fish-out population density
  #
  # f[-i](x) =
  # [N * f_pop(x) - f_i(x)] / (N - 1)
  #
  # This prevents each fish from contributing to its own
  # reference population distribution.
  # ----------------------------------------------------------
  
  loo_dens <- ind_dens %>%
    left_join(
      pop_dens,
      by = c("lake", "x")
    ) %>%
    mutate(
      loo_population_density =
        if_else(
          n_fish > 1,
          (n_fish * pop_density - density) /
            (n_fish - 1),
          NA_real_
        ),
      
      # Guard against tiny negative values caused by
      # floating-point precision
      loo_population_density =
        pmax(loo_population_density, 0)
    )
  
  
  # ----------------------------------------------------------
  # Calculate OVL
  #
  # OVL = integral of the minimum of the two densities
  # ----------------------------------------------------------
  
  ovl <- loo_dens %>%
    group_by(lake, fish_id) %>%
    arrange(x) %>%
    summarise(
      
      OVL = sum(
        diff(x) *
          (
            pmin(
              head(density, -1),
              head(loo_population_density, -1)
            ) +
              pmin(
                tail(density, -1),
                tail(loo_population_density, -1)
              )
          ) / 2,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    )
  
  ovl
}

