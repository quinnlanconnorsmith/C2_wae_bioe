# ============================================================
# 10_consequence_stats.R
# Chapter 2 (consequences) - statistics that sit alongside the
# figures in 03_consequences.R:
#   1. Lake and sex differences in energetic requirement and volume
#      searched, at the same body size
#   2. Repeatability of daily consequences within individuals
#   3. Strategy classes (stoplight quadrants) by lake
#   4. Synchrony and portfolio effects: does individual variation
#      stabilize population-level foraging and energy demand?
#
# Requires derived/ files from 03_consequences.R (fish_consequences,
# fish_daily_consequences) and 01_data_prep.R. Run from a fresh
# R session. Tables -> output/tables/, figures -> figures/chapter_stats/.
# ============================================================

source("R/00_functions.R")
library(lme4)
library(lmerTest)

fig_dir <- "figures/chapter_stats"
tab_dir <- "output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(2022)
n_boot <- 500
lake_colors <- c(ES = "chocolate", SP = "dodgerblue4")
lake_labels <- c(ES = "Escanaba", SP = "Sparkling")

valid_fish <- read_derived("valid_fish")

fish <- read_derived("fish_consequences") %>%
  filter(fish_id %in% valid_fish$fish_id) %>%
  left_join(read_derived("fish_traits") %>% select(fish_id, sex), by = "fish_id") %>%
  mutate(lake = factor(lake, levels = c("ES", "SP")),
         sex = factor(sex, levels = c("F", "M", "U")))

daily <- read_derived("fish_daily_consequences") %>%
  filter(fish_id %in% valid_fish$fish_id) %>%
  left_join(fish %>% select(fish_id, mass_g, sex), by = "fish_id") %>%
  mutate(lake = factor(lake, levels = c("ES", "SP")))

daily %>%
  group_by(lake) %>%
  summarise(fish = n_distinct(fish_id), fish_days = n(),
            days = n_distinct(date), .groups = "drop") %>%
  print()

# ============================================================
# 1. Lake and sex differences at the same body size
#    log(mean daily value) ~ log(mass) + lake + sex
#    exp(lake coefficient) - 1 = % difference, Sparkling vs
#    Escanaba, for fish of the same mass and sex.
#    The mass x lake term tests whether scaling differs by lake.
# ============================================================

responses <- c(Energy = "mean_energy_J_day", Volume = "mean_volume_m3_day")

lake_size_models <- map_dfr(names(responses), function(r) {
  f_main <- reformulate(c("log(mass_g)", "lake", "sex"), paste0("log(", responses[[r]], ")"))
  f_int  <- reformulate(c("log(mass_g) * lake", "sex"), paste0("log(", responses[[r]], ")"))
  m <- lm(f_main, data = fish)
  m_int <- lm(f_int, data = fish)
  co <- summary(m)$coefficients
  ci <- confint(m)
  tibble(
    response = r,
    term = rownames(co),
    estimate = co[, 1], se = co[, 2], p = co[, 4],
    pct_effect = if_else(rownames(co) %in% c("lakeSP", "sexM", "sexU"),
                         (exp(co[, 1]) - 1) * 100, NA_real_),
    pct_low = if_else(rownames(co) %in% c("lakeSP", "sexM", "sexU"),
                      (exp(ci[, 1]) - 1) * 100, NA_real_),
    pct_high = if_else(rownames(co) %in% c("lakeSP", "sexM", "sexU"),
                       (exp(ci[, 2]) - 1) * 100, NA_real_),
    r_squared = summary(m)$r.squared,
    p_mass_x_lake = anova(m, m_int)$`Pr(>F)`[2]
  )
})

lake_size_models %>%
  filter(term != "(Intercept)") %>%
  mutate(across(where(is.double), ~ signif(.x, 3))) %>%
  print(n = Inf)

write_csv(lake_size_models, file.path(tab_dir, "consequences_lake_size_sex.csv"))

# ============================================================
# 2. Repeatability of daily consequences
#    log(daily value) ~ log(mass) + (1 | fish) + (1 | date), per lake.
#    The date effect absorbs conditions all fish shared that day, so
#      R_adjusted = fish variance / (fish + residual)
#    is consistency of each fish relative to the others on the same
#    days. R_total also counts day-to-day variance in the denominator.
#    95% CI from a parametric bootstrap.
# ============================================================

repeatability <- function(d, resp, nsim = 200) {
  f <- reformulate(c("log(mass_g)", "(1 | fish_id)", "(1 | date)"), paste0("log(", resp, ")"))
  m <- lmer(f, data = d)
  rpt <- function(fit) {
    vc <- as.data.frame(VarCorr(fit))
    v <- setNames(vc$vcov, vc$grp)
    c(R_adjusted = v[["fish_id"]] / (v[["fish_id"]] + v[["Residual"]]),
      R_total = v[["fish_id"]] / sum(v))
  }
  est <- rpt(m)
  b <- bootMer(m, rpt, nsim = nsim, type = "parametric", use.u = FALSE)
  tibble(measure = names(est), estimate = est,
         ci_low = apply(b$t, 2, quantile, 0.025, na.rm = TRUE),
         ci_high = apply(b$t, 2, quantile, 0.975, na.rm = TRUE))
}

repeat_results <- expand_grid(lake = c("ES", "SP"),
                              response = c(Energy = "daily_E_J", Volume = "daily_volume_m3")) %>%
  mutate(metric = names(response),
         res = map2(lake, response, ~ repeatability(daily %>% filter(lake == .x), .y))) %>%
  select(lake, metric, res) %>%
  unnest(res)

print(repeat_results)
write_csv(repeat_results, file.path(tab_dir, "consequences_repeatability.csv"))

# ============================================================
# 3. Strategy classes by lake (size-adjusted stoplight map)
# ============================================================

strategy <- fish %>%
  mutate(quadrant = case_when(
    energy_size_adj <  1 & volume_size_adj >= 1 ~ "Green: low energy, high volume",
    energy_size_adj >= 1 & volume_size_adj <  1 ~ "Red: high energy, low volume",
    TRUE                                        ~ "Yellow: mixed"
  ))

strategy_table <- strategy %>% count(lake, quadrant) %>%
  pivot_wider(names_from = lake, values_from = n, values_fill = 0)
print(strategy_table)
strategy_test <- fisher.test(table(strategy$lake, strategy$quadrant))
print(strategy_test)
write_csv(strategy_table, file.path(tab_dir, "consequences_strategy_classes.csv"))

# ============================================================
# 4. Synchrony and portfolio effects
#    For each lake, the population's daily total energy demand and
#    total volume searched are the sums over individuals.
#    Synchrony (Loreau & de Mazancourt 2008):
#      phi = var(total) / (sum of individual SDs)^2
#    0 = individuals fluctuate independently, 1 = in lockstep.
#    Portfolio effect = 1 / sqrt(phi): how many times less variable
#    the population total is than if every fish fluctuated together.
#    Uses days on which every fish in the lake was tracked.
#    Two versions:
#      raw          - includes the shared seasonal trend
#      day-to-day   - each fish's 7-day running mean removed, so only
#                     short-term fluctuations remain
#    Null (day-to-day): each fish's series is shifted by a random
#    number of days (circularly), keeping its own variability but
#    breaking any alignment with the other fish.
#    95% CI from a leave-one-fish-out jackknife (resampling fish with
#    replacement would duplicate fish, and a duplicated fish is
#    perfectly synchronous with itself, which inflates phi).
# ============================================================

phi <- function(m) {
  m <- m[, colSums(!is.na(m)) == nrow(m), drop = FALSE]
  var(rowSums(m)) / sum(apply(m, 2, sd))^2
}

complete_days <- function(d, value_col) {
  n_fish <- n_distinct(d$fish_id)
  d %>%
    group_by(date) %>% filter(n_distinct(fish_id) == n_fish) %>% ungroup() %>%
    select(date, fish_id, value = all_of(value_col)) %>%
    pivot_wider(names_from = fish_id, values_from = value) %>%
    arrange(date)
}

detrend <- function(m, k = 7) {
  apply(m, 2, function(x) x - zoo::rollmean(x, k, fill = NA, align = "center"))
}

portfolio <- expand_grid(lake = c("ES", "SP"),
                         metric = c("Energy", "Volume")) %>%
  mutate(res = map2(lake, metric, function(lk, mt) {
    col <- if (mt == "Energy") "daily_E_J" else "daily_volume_m3"
    w <- complete_days(daily %>% filter(lake == lk), col)
    m_raw <- as.matrix(select(w, -date))
    m_dd  <- detrend(m_raw)
    m_dd  <- m_dd[complete.cases(m_dd), , drop = FALSE]

    # Jackknife 95% CI (normal approximation)
    jack_ci <- function(m) {
      est <- phi(m)
      loo <- map_dbl(seq_len(ncol(m)), ~ phi(m[, -.x, drop = FALSE]))
      n <- length(loo)
      se <- sqrt((n - 1) / n * sum((loo - mean(loo))^2))
      c(max(est - 1.96 * se, 0), min(est + 1.96 * se, 1))
    }
    null_dd <- replicate(n_boot, {
      shifted <- apply(m_dd, 2, function(x) {
        s <- sample.int(length(x), 1)
        c(x[s:length(x)], x[seq_len(s - 1)])
      })
      phi(shifted)
    })
    raw <- phi(m_raw); dd <- phi(m_dd)
    ci_raw <- jack_ci(m_raw); ci_dd <- jack_ci(m_dd)
    tibble(
      version = c("raw", "day-to-day"),
      days = c(nrow(m_raw), nrow(m_dd)),
      fish = ncol(m_raw),
      synchrony = c(raw, dd),
      ci_low = c(ci_raw[1], ci_dd[1]),
      ci_high = c(ci_raw[2], ci_dd[2]),
      null_mean = c(NA, mean(null_dd)),
      null_high = c(NA, quantile(null_dd, 0.975)),
      p_more_synchronous_than_null = c(NA, (sum(null_dd >= dd) + 1) / (n_boot + 1)),
      portfolio_effect = 1 / sqrt(c(raw, dd))
    )
  })) %>%
  unnest(res)

print(portfolio)
write_csv(portfolio, file.path(tab_dir, "consequences_synchrony_portfolio.csv"))

# ============================================================
# 5. Figures
# ============================================================

# Energy and volume against body mass, by lake
p_size <- fish %>%
  select(fish_id, lake, mass_g, sex, Energy = mean_energy_J_day,
         Volume = mean_volume_m3_day) %>%
  pivot_longer(c(Energy, Volume), names_to = "metric", values_to = "value") %>%
  ggplot(aes(mass_g, value, color = lake)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15) +
  geom_point(aes(shape = sex), size = 2) +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ metric, scales = "free_y",
             labeller = as_labeller(c(Energy = "Energy required (J/day)",
                                      Volume = "Volume searched (m³/day)"))) +
  scale_color_manual(values = lake_colors, labels = lake_labels) +
  scale_shape_manual(values = c(F = 16, M = 17, U = 1),
                     labels = c(F = "Female", M = "Male", U = "Unknown")) +
  theme_classic() +
  labs(x = "Body mass (g, log scale)", y = "Mean daily value (log scale)",
       color = "Lake", shape = "Sex",
       title = "Daily consequences scale with body size; lakes compared at the same size")

ggsave(file.path(fig_dir, "consequences_size_lake.png"), p_size, width = 10, height = 4.5, dpi = 150)

# Repeatability
p_rpt <- repeat_results %>%
  filter(measure == "R_adjusted") %>%
  ggplot(aes(metric, estimate, color = lake)) +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high),
                  position = position_dodge(width = 0.4)) +
  scale_color_manual(values = lake_colors, labels = lake_labels) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic() +
  labs(x = NULL, y = "Repeatability (fish / [fish + residual])", color = "Lake",
       title = "Consistency of daily consequences within individuals",
       subtitle = "Shared day-to-day conditions removed; 95% parametric bootstrap CI")

ggsave(file.path(fig_dir, "consequences_repeatability.png"), p_rpt, width = 6, height = 4.5, dpi = 150)

# Daily series: each fish relative to its own mean, plus the
# population total relative to its mean
series <- daily %>%
  group_by(lake) %>%
  group_modify(~ {
    n_fish <- n_distinct(.x$fish_id)
    .x %>% group_by(date) %>% filter(n_distinct(fish_id) == n_fish) %>% ungroup()
  }) %>%
  ungroup() %>%
  pivot_longer(c(daily_E_J, daily_volume_m3), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, daily_E_J = "Energy", daily_volume_m3 = "Volume")) %>%
  group_by(lake, metric, fish_id) %>%
  mutate(relative = value / mean(value)) %>%
  ungroup()

totals <- series %>%
  group_by(lake, metric, date) %>%
  summarise(total = sum(value), .groups = "drop") %>%
  group_by(lake, metric) %>%
  mutate(relative = total / mean(total)) %>%
  ungroup()

sync_labels <- portfolio %>%
  filter(version == "raw") %>%
  mutate(date = min(series$date), relative = max(series$relative)) %>%
  mutate(label = sprintf("synchrony = %.2f\nportfolio effect = %.2f", synchrony, portfolio_effect))

p_series <- ggplot() +
  geom_line(data = series, aes(date, relative, group = fish_id),
            color = "grey65", linewidth = 0.3, alpha = 0.6) +
  geom_line(data = totals, aes(date, relative, color = lake), linewidth = 1) +
  geom_text(data = sync_labels, aes(x = date, y = relative, label = label),
            hjust = 0, vjust = 1, size = 3) +
  facet_grid(metric ~ lake, labeller = labeller(lake = lake_labels)) +
  scale_color_manual(values = lake_colors, guide = "none") +
  theme_classic() +
  labs(x = NULL, y = "Daily value / own mean",
       title = "Individual (grey) vs population total (colour) daily consequences",
       subtitle = "Days on which every fish in the lake was tracked")

ggsave(file.path(fig_dir, "consequences_portfolio_series.png"), p_series, width = 11, height = 6, dpi = 150)

# Synchrony with CI and null
p_sync <- portfolio %>%
  mutate(version = factor(version, levels = c("raw", "day-to-day"))) %>%
  ggplot(aes(metric, synchrony, color = lake)) +
  geom_errorbar(aes(ymin = 0, ymax = null_high), width = 0,
                color = "grey80", linewidth = 4,
                position = position_dodge(width = 0.5), na.rm = TRUE) +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high),
                  position = position_dodge(width = 0.5)) +
  facet_wrap(~ version) +
  scale_color_manual(values = lake_colors, labels = lake_labels) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic() +
  labs(x = NULL, y = "Synchrony (0 = independent, 1 = lockstep)", color = "Lake",
       title = "Synchrony of individual daily consequences",
       subtitle = "Grey bar = 95% upper bound if individuals fluctuated independently (day-to-day only)")

ggsave(file.path(fig_dir, "consequences_synchrony.png"), p_sync, width = 8, height = 4.5, dpi = 150)
