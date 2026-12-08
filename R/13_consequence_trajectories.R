# ============================================================
# 13_consequence_trajectories.R
# Consequence version of the example-day trajectory figures:
# the same average / extreme fish tracks (29 June 2022) drawn over
# depth-time fields of
#   - volume searched (m3/h), from temperature and light
#   - energetic requirement (kJ/h), from temperature
#
# The fields use the same formulas as the lake-wide availability in
# 03_consequences.R (add_search_performance(), energy_kJ_h()).
# Volume searched does not depend on fish size. Energetic requirement
# does, so - as for env_reference in 03 - it is shown for a 440 mm
# reference fish, giving one field per lake for both tracks.
#
# Requires derived/*.rds from 01_data_prep.R. Fish, fields and
# plot_traj() are in traj_helpers.R.
# ============================================================

source("R/traj_helpers.R")

fig_dir <- "figures/consequence_trajectories"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

tl_ref     <- 440                           # mm, as in 03_consequences.R
mass_ref_g <- length_mm_to_mass_g(tl_ref)

# Light and temperature on the same minute x 0.1 m grid (both already
# extended to the lake bottom in traj_helpers.R)
perf_day <- light_day %>%
  transmute(lake, datetime, depth_m = round(depth_m, 1), light_lux = lux) %>%
  inner_join(temp_day %>%
               transmute(lake, datetime, depth_m = round(depth_m, 1), temp_c = value),
             by = c("lake", "datetime", "depth_m")) %>%
  add_search_performance() %>%
  mutate(E_kJ_h = energy_kJ_h(mass_ref_g, temp_c))

volume_day <- perf_day %>% transmute(lake, datetime, depth_m, value = volume_m3_h)
energy_day <- perf_day %>% transmute(lake, datetime, depth_m, value = E_kJ_h)

env_vars <- list(
  volume = list(data = volume_day, option = "mako",
                name = "Volume searched\n(m³/h)"),
  energy = list(data = energy_day, option = "rocket",
                name = sprintf("Energetic\nrequirement\n(kJ/h, %d mm fish)", tl_ref))
)

# Quick check of the field ranges per lake
perf_day %>%
  group_by(lake) %>%
  summarise(across(c(volume_m3_h, E_kJ_h), list(min = min, max = max)),
            .groups = "drop") %>%
  print()

# Individual panels
for (lk in names(lake_names)) {
  for (v in names(env_vars)) {
    ggsave(file.path(fig_dir, sprintf("ctraj_%s_%s.png", lk, v)),
           plot_traj(lk, v) + labs(title = lake_names[[lk]]),
           width = 8, height = 4, dpi = 300)
  }
}

# Combined vertical figure per lake: volume searched / energetic requirement
for (lk in names(lake_names)) {
  p <- plot_traj_stack(lk, c("volume", "energy"))
  ggsave(file.path(fig_dir, sprintf("ctraj_%s_combined.png", lk)), p,
         width = 8, height = 6.8, dpi = 300)
  ggsave(file.path(fig_dir, sprintf("ctraj_%s_combined.pdf", lk)), p,
         width = 8, height = 6.8)
}
