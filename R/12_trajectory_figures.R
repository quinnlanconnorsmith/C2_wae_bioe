# ============================================================
# 12_trajectory_figures.R
# Example-day (29 June 2022) depth trajectories of two walleye per
# lake - one "average" and one "extreme" fish - drawn over the
# light, dissolved oxygen and temperature depth-time fields.
#
# Saves, per lake, one panel per variable and a combined vertical
# figure (light / oxygen / temperature).
#
# Requires derived/*.rds from 01_data_prep.R. Fish, fields and
# plot_traj() are in traj_helpers.R.
# ============================================================

source("R/traj_helpers.R")

fig_dir <- "figures/trajectories"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

env_vars <- list(
  light  = list(data = light_day,  option = "viridis",
                name = expression(Light~(log[10]~lux))),
  oxygen = list(data = oxygen_day, option = "inferno",
                name = "Dissolved\noxygen (mg/L)"),
  temp   = list(data = temp_day,   option = "plasma",
                name = "Temperature\n(°C)")
)

# Individual panels
for (lk in names(lake_names)) {
  for (v in names(env_vars)) {
    ggsave(file.path(fig_dir, sprintf("traj_%s_%s.png", lk, v)),
           plot_traj(lk, v) + labs(title = lake_names[[lk]]),
           width = 8, height = 4, dpi = 300)
  }
}

# Combined vertical figure per lake: light / oxygen / temperature
for (lk in names(lake_names)) {
  p <- plot_traj_stack(lk, c("light", "oxygen", "temp"))
  ggsave(file.path(fig_dir, sprintf("traj_%s_combined.png", lk)), p,
         width = 8, height = 9.5, dpi = 300)
  ggsave(file.path(fig_dir, sprintf("traj_%s_combined.pdf", lk)), p,
         width = 8, height = 9.5)
}
