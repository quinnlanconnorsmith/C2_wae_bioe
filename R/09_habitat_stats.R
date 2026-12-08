# ============================================================
# 09_habitat_stats.R
# Chapter 1 (habitat use) - statistics that sit alongside the
# figures in 02_habitat_use.R:
#   1. Individual-population overlap (OVL) recomputed and checked
#      against 02, with day labels kept for the null model
#   2. OVL mixed model with fish size and sex as covariates
#   3. Null model: is each fish more different from its population
#      than expected by chance? (fish-day block permutation)
#   4. Habitat-use synchrony among individuals (response diversity,
#      the "portfolio" side of resilience)
#
# Requires derived/*.rds from 01_data_prep.R. Run from a fresh
# R session. Tables -> output/tables/, figures -> figures/chapter_stats/.
# The null model is the slow part (n_perm permutations x 4
# habitat dimensions); lower n_perm for a quick look.
# ============================================================

source("R/00_functions.R")
library(lme4)
library(lmerTest)
library(emmeans)

fig_dir <- "figures/chapter_stats"
tab_dir <- "output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

n_perm <- 199          # permutations for the null model
set.seed(2022)

habitat_levels <- c("Temperature", "Depth", "Light", "Oxygen")
lake_colors <- c(ES = "chocolate", SP = "dodgerblue4")

# ============================================================
# 1. Habitat-use data (same definitions as the OVL section of 02)
#    plus the day of each observation for the null model
# ============================================================

archival_essp_full <- read_derived("archival_essp_full")
fish_do     <- read_derived("fish_do")
valid_fish  <- read_derived("valid_fish")
fish_traits <- read_derived("fish_traits") %>%
  filter(fish_id %in% valid_fish$fish_id) %>%
  mutate(sex = factor(sex, levels = c("F", "M", "U")))

habitat_use <- bind_rows(
  # Temperature: every record
  archival_essp_full %>%
    filter(year == 2022, month %in% 5:9, !is.na(temp_c)) %>%
    transmute(fish_id, lake, day = as.Date(date_time), value = temp_c,
              habitat = "Temperature"),
  # Depth: hourly mean depth (ES restricted to <= 9 m, as in 02)
  archival_essp_full %>%
    group_by(lake, fish_id, hour_time) %>%
    summarise(value = mean(depth_corr, na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(value), lake != "ES" | value <= 9) %>%
    transmute(fish_id, lake, day = as.Date(hour_time), value,
              habitat = "Depth"),
  # Light: daytime (08:00-19:59) records with light > 0, in lux
  archival_essp_full %>%
    filter(month %in% 5:9, hour(date_time) >= 8, hour(date_time) < 20,
           !is.na(I_pred_lux), I_pred_lux > 0) %>%
    transmute(fish_id, lake, day = as.Date(date_time), value = I_pred_lux,
              habitat = "Light"),
  # Dissolved oxygen at each matched record (with the diel cycle)
  fish_do %>%
    filter(!is.na(do_mgl)) %>%
    transmute(fish_id, lake, day = as.Date(date_time), value = do_mgl,
              habitat = "Oxygen")
) %>%
  filter(fish_id %in% valid_fish$fish_id) %>%
  mutate(habitat = factor(habitat, levels = habitat_levels))

rm(archival_essp_full); gc()

ovl_by_habitat <- function(df) {
  df %>%
    group_by(habitat) %>%
    group_modify(~ calculate_ovl(.x)) %>%
    ungroup()
}

ovl_obs <- ovl_by_habitat(habitat_use %>% select(habitat, fish_id, lake, value))

# Check: should match the OVL values saved by 02_habitat_use.R
ovl_02 <- read_derived("fish_habitat_traits") %>%
  select(fish_id, starts_with("ovl_")) %>%
  pivot_longer(-fish_id, names_to = "habitat", values_to = "OVL_02") %>%
  mutate(habitat = factor(str_to_title(sub("ovl_", "", habitat)), levels = habitat_levels))
ovl_obs %>%
  inner_join(ovl_02, by = c("fish_id", "habitat")) %>%
  summarise(fish_habitats = n(), max_abs_difference = max(abs(OVL - OVL_02))) %>%
  print()

# ============================================================
# 2. OVL mixed model with size and sex
#    logit(OVL) ~ habitat x lake (+ length + sex) + (1 | fish)
#    Sex: F, M, or U (unknown, 12 of 44 fish). Females are larger
#    in both lakes, so size and sex are partly confounded.
# ============================================================

ovl_model_data <- ovl_obs %>%
  left_join(fish_traits %>% select(fish_id, tl_pre, sex), by = "fish_id") %>%
  mutate(
    lake = factor(lake, levels = c("ES", "SP")),
    OVL_adj = pmin(pmax(OVL, 0.001), 0.999),
    logit_OVL = qlogis(OVL_adj),
    length_z = as.numeric(scale(tl_pre))   # per 1 SD of length
  )

cat("\nLength SD (mm):", round(sd(fish_traits$tl_pre), 1), "\n")

# Fitted with ML so the models can be compared by likelihood ratio
m_base  <- lmer(logit_OVL ~ habitat * lake + (1 | fish_id),
                data = ovl_model_data, REML = FALSE)
m_cov   <- lmer(logit_OVL ~ habitat * lake + length_z + sex + (1 | fish_id),
                data = ovl_model_data, REML = FALSE)
m_cov_x <- lmer(logit_OVL ~ habitat * lake + habitat * length_z + sex + (1 | fish_id),
                data = ovl_model_data, REML = FALSE)

model_comparison <- anova(m_base, m_cov, m_cov_x)
print(model_comparison)

get_icc <- function(model) {
  vc <- as.data.frame(VarCorr(model))
  vc$vcov[vc$grp == "fish_id"] / sum(vc$vcov)
}

icc_compare <- tibble(
  model = c("habitat x lake", "+ length + sex", "+ length x habitat + sex"),
  ICC = c(get_icc(m_base), get_icc(m_cov), get_icc(m_cov_x)),
  AIC = c(AIC(m_base), AIC(m_cov), AIC(m_cov_x))
)
print(icc_compare)

# Main covariate model, refitted with REML for estimates
m_cov_reml <- update(m_cov, REML = TRUE)
covariate_fixed <- summary(m_cov_reml)$coefficients %>%
  as.data.frame() %>%
  rownames_to_column("term") %>%
  as_tibble()
print(covariate_fixed %>% filter(term %in% c("length_z", "sexM", "sexU")))
anova(m_cov_reml) %>% print()

# Sensitivity: known-sex fish only
m_cov_known <- lmer(logit_OVL ~ habitat * lake + length_z + sex + (1 | fish_id),
                    data = ovl_model_data %>% filter(sex != "U") %>% droplevels())
summary(m_cov_known)$coefficients %>%
  as.data.frame() %>% rownames_to_column("term") %>%
  filter(term %in% c("length_z", "sexM")) %>% print()

write_csv(covariate_fixed, file.path(tab_dir, "ovl_model_size_sex_fixed_effects.csv"))
write_csv(icc_compare, file.path(tab_dir, "ovl_model_comparison.csv"))

# ============================================================
# 3. Null model: fish-day block permutation
#    Within each lake, habitat dimension and calendar day, the fish
#    labels of that day's data are shuffled among the fish tracked
#    that day. Every fish keeps exactly the days it was tracked
#    (so seasonal change is matched) and each day's data stay intact
#    (within-day autocorrelation kept), but any consistent individual
#    preference across days is removed. If fish were interchangeable,
#    their OVL would look like the permuted OVL.
#    SES = (observed - null mean) / null SD; negative = more
#    distinct from the population than chance.
#    p_lower = share of permutations with OVL <= observed.
# ============================================================

blocks <- habitat_use %>% distinct(habitat, lake, fish_id, day)
hu_small <- habitat_use %>% select(habitat, lake, fish_id, day, value)

null_runs <- vector("list", n_perm)
t0 <- Sys.time()
for (b in seq_len(n_perm)) {
  perm_map <- blocks %>%
    group_by(habitat, lake, day) %>%
    mutate(perm_fish = fish_id[sample.int(n())]) %>%
    ungroup()
  null_runs[[b]] <- hu_small %>%
    inner_join(perm_map, by = c("habitat", "lake", "fish_id", "day")) %>%
    transmute(habitat, fish_id = perm_fish, lake, value) %>%
    ovl_by_habitat() %>%
    mutate(perm = b)
  if (b %% 25 == 0) cat("permutation", b, "of", n_perm,
                        "-", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
ovl_null <- bind_rows(null_runs)

null_by_fish <- ovl_null %>%
  group_by(habitat, lake, fish_id) %>%
  summarise(null_mean = mean(OVL), null_sd = sd(OVL),
            null_low = quantile(OVL, 0.025), null_high = quantile(OVL, 0.975),
            null_values = list(OVL), .groups = "drop") %>%
  inner_join(ovl_obs, by = c("habitat", "lake", "fish_id")) %>%
  mutate(SES = (OVL - null_mean) / null_sd,
         p_lower = map2_dbl(null_values, OVL, ~ (sum(.x <= .y) + 1) / (length(.x) + 1)),
         distinct_from_population = p_lower < 0.05) %>%
  select(-null_values)

# ------------------------------------------------------------
# 3b. One pooled "null fish" per lake (and habitat)
#    The per-fish null distributions above are almost identical
#    within a lake and habitat (every fish was tracked ~130-139
#    days, so each draws its shuffled days from nearly the same
#    pool). Here all permuted fish in a lake are pooled into one
#    null distribution - the OVL of an interchangeable "null fish"
#    built from randomly reassigned fish-days - and every fish in
#    that lake is compared with it. The pooling assumes all fish
#    faced the same days, which holds for these full-season fish.
# ------------------------------------------------------------

null_pooled <- ovl_null %>%
  group_by(habitat, lake) %>%
  summarise(pool_mean = mean(OVL), pool_sd = sd(OVL),
            pool_low = quantile(OVL, 0.025), pool_high = quantile(OVL, 0.975),
            pool_values = list(OVL), n_null = n(), .groups = "drop")

null_by_fish_pooled <- ovl_obs %>%
  inner_join(null_pooled, by = c("habitat", "lake")) %>%
  mutate(SES_pooled = (OVL - pool_mean) / pool_sd,
         p_lower_pooled = map2_dbl(pool_values, OVL, ~ (sum(.x <= .y) + 1) / (length(.x) + 1)),
         distinct_pooled = p_lower_pooled < 0.05) %>%
  select(-pool_values)

# Comparison with the per-fish nulls
null_compare <- null_by_fish %>%
  select(habitat, lake, fish_id, OVL, null_mean, null_sd, SES, p_lower,
         distinct_from_population) %>%
  inner_join(null_by_fish_pooled %>%
               select(habitat, lake, fish_id, pool_mean, pool_sd, pool_low, pool_high,
                      SES_pooled, p_lower_pooled, distinct_pooled),
             by = c("habitat", "lake", "fish_id"))

null_compare_summary <- null_compare %>%
  group_by(habitat, lake) %>%
  summarise(n_fish = n(),
            pooled_null_mean = first(pool_mean),
            pooled_null_low  = first(pool_low),
            pooled_null_high = first(pool_high),
            n_distinct_per_fish = sum(distinct_from_population),
            n_distinct_pooled   = sum(distinct_pooled),
            n_classification_changed = sum(distinct_from_population != distinct_pooled),
            mean_SES_per_fish = mean(SES),
            mean_SES_pooled   = mean(SES_pooled),
            max_abs_SES_diff  = max(abs(SES - SES_pooled)),
            cor_SES = cor(SES, SES_pooled),
            .groups = "drop")

print(null_compare_summary)

write_csv(null_compare, file.path(tab_dir, "ovl_null_pooled_vs_per_fish.csv"))
write_csv(null_compare_summary, file.path(tab_dir, "ovl_null_pooled_vs_per_fish_summary.csv"))

# Population level: is mean OVL lower than chance?
null_summary <- ovl_null %>%
  group_by(habitat, lake, perm) %>%
  summarise(mean_null = mean(OVL), .groups = "drop") %>%
  inner_join(ovl_obs %>% group_by(habitat, lake) %>%
               summarise(mean_obs = mean(OVL), .groups = "drop"),
             by = c("habitat", "lake")) %>%
  group_by(habitat, lake) %>%
  summarise(fish = NA_integer_,
            observed_mean_OVL = first(mean_obs),
            null_mean_OVL = mean(mean_null),
            null_low = quantile(mean_null, 0.025),
            null_high = quantile(mean_null, 0.975),
            p_population = (sum(mean_null <= first(mean_obs)) + 1) / (n() + 1),
            .groups = "drop") %>%
  left_join(null_by_fish %>% group_by(habitat, lake) %>%
              summarise(n_fish = n(), n_distinct = sum(distinct_from_population),
                        mean_SES = mean(SES), .groups = "drop"),
            by = c("habitat", "lake")) %>%
  select(-fish)

print(null_summary)

write_csv(null_by_fish, file.path(tab_dir, "ovl_null_model_by_fish.csv"))
write_csv(null_summary, file.path(tab_dir, "ovl_null_model_summary.csv"))

# Does size or sex predict how distinct a fish is (SES)?
ses_model <- lmer(SES ~ habitat * lake + as.numeric(scale(tl_pre)) + sex + (1 | fish_id),
                  data = null_by_fish %>%
                    left_join(fish_traits %>% select(fish_id, tl_pre, sex), by = "fish_id"))
summary(ses_model)$coefficients %>%
  as.data.frame() %>% rownames_to_column("term") %>%
  filter(grepl("tl_pre|sex", term)) %>% print()

# ============================================================
# 4. Habitat-use synchrony among individuals
#    Daily mean of each habitat dimension per fish. Synchrony = mean
#    pairwise correlation of those daily series among fish in a lake
#    (days both fish were tracked). Low synchrony = individuals do
#    not shift habitat together, so a change in one part of the lake
#    reaches fewer of them at once (response diversity).
#    Two versions: raw daily means (include the shared seasonal
#    trend) and day-to-day (each fish's 7-day running mean removed,
#    so only short-term shifts remain).
#    95% CI by resampling fish.
# ============================================================

daily_use <- habitat_use %>%
  group_by(habitat, lake, fish_id, day) %>%
  summarise(value = mean(value), .groups = "drop") %>%
  mutate(value = if_else(habitat == "Light", log10(value), value))

mean_pairwise_r <- function(wide) {
  r <- cor(wide, use = "pairwise.complete.obs")
  mean(r[upper.tri(r)], na.rm = TRUE)
}

sync_one <- function(wide) {
    obs <- mean_pairwise_r(wide)
    boots <- replicate(500, {
      cols <- sample(ncol(wide), replace = TRUE)
      cols <- cols[!duplicated(cols)]          # duplicate fish give r = 1
      if (length(cols) < 3) return(NA_real_)
      mean_pairwise_r(wide[, cols, drop = FALSE])
    })
    tibble(n_fish = ncol(wide), synchrony = obs,
           ci_low = quantile(boots, 0.025, na.rm = TRUE),
           ci_high = quantile(boots, 0.975, na.rm = TRUE))
}

synchrony <- daily_use %>%
  group_by(habitat, lake) %>%
  group_modify(~ {
    wide <- .x %>%
      pivot_wider(id_cols = day, names_from = fish_id, values_from = value) %>%
      arrange(day) %>%
      select(-day) %>% as.matrix()
    # day-to-day: remove each fish's centred 7-day running mean
    # (computed over the fish's own tracked days)
    wide_dd <- apply(wide, 2, function(x) {
      ok <- !is.na(x)
      out <- rep(NA_real_, length(x))
      if (sum(ok) >= 7) out[ok] <- x[ok] - zoo::rollmean(x[ok], 7, fill = NA, align = "center")
      out
    })
    bind_rows(sync_one(wide) %>% mutate(version = "raw"),
              sync_one(wide_dd) %>% mutate(version = "day-to-day"))
  }) %>%
  ungroup()

print(synchrony)
write_csv(synchrony, file.path(tab_dir, "habitat_use_synchrony.csv"))

# ============================================================
# 5. Figures
# ============================================================

# Null model: each fish's observed OVL against its null interval
p_null <- null_by_fish %>%
  group_by(habitat, lake) %>%
  mutate(rank = rank(OVL, ties.method = "first")) %>%
  ungroup() %>%
  ggplot(aes(rank)) +
  geom_linerange(aes(ymin = null_low, ymax = null_high), color = "grey70", linewidth = 1.2) +
  geom_point(aes(y = null_mean), color = "grey40", size = 0.8) +
  geom_point(aes(y = OVL, fill = distinct_from_population, color = lake),
             shape = 21, size = 2) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"),
                    labels = c(`TRUE` = "More distinct than chance (p < 0.05)",
                               `FALSE` = "Within chance")) +
  scale_color_manual(values = lake_colors, guide = "none") +
  facet_grid(lake ~ habitat, scales = "free_x") +
  theme_classic() +
  theme(legend.position = "top") +
  labs(x = "Fish (ordered by observed OVL)", y = "Overlap with population (OVL)",
       fill = NULL,
       title = "Observed overlap vs a null model of interchangeable individuals",
       subtitle = "Grey = 95% range of OVL when fish-days are randomly reassigned among fish")

ggsave(file.path(fig_dir, "ovl_null_model.png"), p_null, width = 11, height = 6, dpi = 150)

# Null model with one pooled null fish per lake: the grey bar is the
# null fish's 95% OVL range (line = its mean); each fish's observed
# OVL is joined across the four habitats. Filled points are more
# distinct than chance (p < 0.05 against the null fish).
null_pooled_plot <- null_by_fish_pooled %>%
  mutate(lake_name = factor(c(ES = "Escanaba", SP = "Sparkling")[lake],
                            levels = c("Escanaba", "Sparkling")))

p_null_pooled <- ggplot(null_pooled_plot, aes(x = habitat)) +
  geom_crossbar(data = null_pooled_plot %>% distinct(lake_name, habitat, pool_mean, pool_low, pool_high),
                aes(y = pool_mean, ymin = pool_low, ymax = pool_high),
                width = 0.5, fill = "grey80", colour = "grey45", linewidth = 0.4) +
  geom_line(aes(y = OVL, group = fish_id), colour = "grey55", linewidth = 0.45, alpha = 0.8) +
  geom_point(aes(y = OVL, fill = distinct_pooled), shape = 21, size = 2.2,
             colour = "black", stroke = 0.5) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"),
                    labels = c(`TRUE` = "More distinct than the null fish (p < 0.05)",
                               `FALSE` = "Within the null fish's range"),
                    name = NULL) +
  facet_wrap(~ lake_name) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = NULL, y = "Overlap with population use (OVL)") +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(size = 12, colour = "black"),
    axis.title = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 13, face = "bold"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 12)
  )

ggsave(file.path(fig_dir, "ovl_null_model_pooled.png"), p_null_pooled,
       width = 11, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "ovl_null_model_pooled.pdf"), p_null_pooled,
       width = 11, height = 5.5)

# Ranked version (same layout as ovl_null_model.png): fish ordered by
# observed OVL in each lake x habitat panel, with the pooled null fish
# as one band across the panel (95% range) and a line (its mean)
# instead of a separate null interval per fish
null_rank_pooled <- null_by_fish_pooled %>%
  group_by(habitat, lake) %>%
  mutate(rank = rank(OVL, ties.method = "first"),
         n_fish = n()) %>%
  ungroup() %>%
  mutate(lake_name = factor(c(ES = "Escanaba", SP = "Sparkling")[lake],
                            levels = c("Escanaba", "Sparkling")))

null_bands <- null_rank_pooled %>%
  distinct(habitat, lake, lake_name, pool_mean, pool_low, pool_high, n_fish)

p_null_ranked_pooled <- ggplot(null_rank_pooled, aes(rank, OVL)) +
  geom_rect(data = null_bands,
            aes(xmin = 0.5, xmax = n_fish + 0.5, ymin = pool_low, ymax = pool_high),
            inherit.aes = FALSE, fill = "grey80") +
  geom_segment(data = null_bands,
               aes(x = 0.5, xend = n_fish + 0.5, y = pool_mean, yend = pool_mean),
               inherit.aes = FALSE, colour = "grey40", linewidth = 0.6) +
  geom_point(aes(fill = distinct_pooled, colour = lake), shape = 21, size = 2.3,
             stroke = 0.7) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"),
                    labels = c(`TRUE` = "More distinct than the null fish (p < 0.05)",
                               `FALSE` = "Within the null fish's 95% range"),
                    name = NULL) +
  scale_colour_manual(values = lake_colors, guide = "none") +
  # each panel spans its own lake's fish (27 in ES, 17 in SP)
  ggh4x::facet_grid2(lake_name ~ habitat, scales = "free_x", independent = "x") +
  scale_x_continuous(breaks = function(l) seq(5, floor(l[2]), by = 5),
                     expand = expansion(add = 0)) +
  labs(x = "Fish (ordered by observed OVL)",
       y = "Overlap with population use (OVL)") +
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(size = 12, colour = "black"),
    axis.title = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 13, face = "bold"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    axis.line = element_blank(),
    panel.spacing = unit(0.8, "lines"),
    legend.position = "bottom",
    legend.text = element_text(size = 12)
  )

ggsave(file.path(fig_dir, "ovl_null_model_ranked_pooled.png"), p_null_ranked_pooled,
       width = 12, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "ovl_null_model_ranked_pooled.pdf"), p_null_ranked_pooled,
       width = 12, height = 6.5)

# Comparison of the two null versions: each fish's SES against its own
# null (previous version) vs against the pooled null fish
p_null_compare <- null_compare %>%
  mutate(lake_name = c(ES = "Escanaba", SP = "Sparkling")[lake]) %>%
  ggplot(aes(SES, SES_pooled, colour = habitat)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(size = 2, alpha = 0.85) +
  facet_wrap(~ lake_name) +
  scale_colour_brewer(palette = "Dark2", name = NULL) +
  coord_equal() +
  labs(x = "SES against each fish's own null",
       y = "SES against the pooled null fish") +
  theme_classic(base_size = 13) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6),
        axis.line = element_blank(),
        legend.position = "bottom")

ggsave(file.path(fig_dir, "ovl_null_pooled_vs_per_fish.png"), p_null_compare,
       width = 9, height = 5, dpi = 300)

# OVL against length and sex
p_size_sex <- ovl_model_data %>%
  ggplot(aes(tl_pre, OVL)) +
  geom_smooth(aes(color = lake), method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.7) +
  geom_point(aes(color = lake, shape = sex), size = 2) +
  facet_wrap(~ habitat, nrow = 1) +
  scale_color_manual(values = lake_colors) +
  scale_shape_manual(values = c(F = 16, M = 17, U = 1),
                     labels = c(F = "Female", M = "Male", U = "Unknown")) +
  theme_classic() +
  labs(x = "Total length (mm)", y = "Overlap with population (OVL)",
       color = "Lake", shape = "Sex",
       title = "Individual overlap against fish size and sex")

ggsave(file.path(fig_dir, "ovl_size_sex.png"), p_size_sex, width = 12, height = 4, dpi = 150)

# Synchrony of daily habitat use
p_sync <- synchrony %>%
  mutate(version = factor(version, levels = c("raw", "day-to-day"))) %>%
  ggplot(aes(habitat, synchrony, color = lake)) +
  geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high),
                  position = position_dodge(width = 0.4)) +
  facet_wrap(~ version) +
  scale_color_manual(values = lake_colors, labels = c(ES = "Escanaba", SP = "Sparkling")) +
  theme_classic() +
  labs(x = NULL, y = "Mean pairwise correlation of daily habitat use",
       color = "Lake",
       title = "How synchronously individuals shift habitat from day to day",
       subtitle = "Lower = more asynchronous (response diversity); 95% CI from resampling fish")

ggsave(file.path(fig_dir, "habitat_synchrony.png"), p_sync, width = 10, height = 4.5, dpi = 150)

save_derived(null_by_fish, "ovl_null_by_fish")
