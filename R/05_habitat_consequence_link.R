# ============================================================
# 05_habitat_consequence_link.R
# EXPLORATORY - links individual habitat-use traits (02) to the
# individual consequences of that use (03).
#
# Question: do fish whose habitat use departs from their
# population's require more or less energy, or search more or
# less water, than expected for their size?
#
# Requires derived/ files written by 02_habitat_use.R
# (fish_habitat_traits, habitat_pca) and 03_consequences.R
# (fish_consequences). Figures go to figures/habitat_consequences/.
#
# READ BEFORE INTERPRETING: energy and volume are MODELLED from the
# same habitat data. Energy comes from temperature (FB4); volume
# comes from light (reaction distance) and swim speed (itself from
# FB4, so temperature). Links between the temperature or light
# shifts and the consequences are therefore partly built in. Depth
# and oxygen do not enter either calculation, so links with those
# dimensions arise only through how they co-vary with temperature
# and light.
# ============================================================

source("R/00_functions.R")

fig_dir <- "figures/habitat_consequences"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Coefficient table from an lm, with 95% CIs
broom_like <- function(fit) {
  co <- summary(fit)$coefficients
  ci <- confint(fit)
  tibble(term = rownames(co),
         estimate = co[, 1], se = co[, 2], t = co[, 3], p = co[, 4],
         conf_low = ci[, 1], conf_high = ci[, 2])
}

# ============================================================
# 1. Data: one row per fish
# ============================================================

habitat_pca <- read_derived("habitat_pca")

fish <- read_derived("fish_habitat_traits") %>%
  inner_join(read_derived("fish_consequences") %>% select(-lake),
             by = "fish_id") %>%
  mutate(
    lake = factor(lake, levels = c("ES", "SP")),
    # Size-adjusted consequences on the log scale: 0 = as expected
    # for the fish's size; 0.10 is about 10% above expected
    log_energy = log(energy_size_adj),
    log_volume = log(volume_size_adj),
    # Overall specialization: mean overlap with the population
    # across the four habitat dimensions (lower = more specialized)
    mean_ovl = rowMeans(across(c(ovl_temperature, ovl_depth,
                                 ovl_light, ovl_oxygen)))
  )

fish %>% count(lake) %>% print()

# What the PCA axes mean (directional shifts, standardized)
habitat_pca$variance_explained %>% round(3) %>% print()
habitat_pca$loadings %>%
  select(variable, PC1, PC2) %>%
  mutate(across(c(PC1, PC2), ~ round(.x, 2))) %>%
  print()

# ============================================================
# 2. Planned models (two per response, kept small for n = 44)
#    A: direction of habitat shifts  -> PC1 + PC2 + lake
#    B: overall specialization       -> mean OVL + lake
# ============================================================

responses <- c(Energy = "log_energy", Volume = "log_volume")

fit_planned <- function(resp, rhs) lm(reformulate(rhs, resp), data = fish)

planned <- expand_grid(
  response = names(responses),
  model = c("A: PC1 + PC2 + lake", "B: mean OVL + lake")
) %>%
  mutate(
    rhs = if_else(startsWith(model, "A"),
                  list(c("PC1", "PC2", "lake")),
                  list(c("mean_ovl", "lake"))),
    fit = map2(response, rhs, ~ fit_planned(responses[[.x]], .y))
  )

planned_coefs <- planned %>%
  mutate(coefs = map(fit, ~ broom_like(.x))) %>%
  select(response, model, coefs) %>%
  unnest(coefs)

planned_fit_stats <- planned %>%
  transmute(response, model,
            n = map_int(fit, nobs),
            r_squared = map_dbl(fit, ~ summary(.x)$r.squared),
            adj_r_squared = map_dbl(fit, ~ summary(.x)$adj.r.squared))

print(planned_fit_stats)
print(planned_coefs %>% filter(term != "(Intercept)"), n = Inf)

# Does the PC relationship differ between lakes? (secondary check)
lake_interaction <- map_dfr(names(responses), function(r) {
  m0 <- fit_planned(responses[[r]], c("PC1", "PC2", "lake"))
  m1 <- lm(reformulate("(PC1 + PC2) * lake", responses[[r]]), data = fish)
  a <- anova(m0, m1)
  tibble(response = r, F = a$F[2], df = a$Df[2], p = a$`Pr(>F)`[2])
})
print(lake_interaction)

# Influential fish in the planned A models (Cook's D > 4/n)
planned %>%
  filter(startsWith(model, "A")) %>%
  mutate(influential = map(fit, ~ fish$fish_id[cooks.distance(.x) > 4 / nobs(.x)])) %>%
  select(response, influential) %>%
  unnest(influential) %>%
  print()

# ============================================================
# 3. Exploratory: each habitat dimension on its own
#    response ~ predictor (scaled to 1 SD) + lake, for the four
#    directional shifts and the four OVLs. BH-adjusted over all
#    16 tests (8 predictors x 2 responses).
# ============================================================

predictors <- c(
  shift_temperature = "Shift: temperature",
  shift_depth       = "Shift: depth",
  shift_light       = "Shift: light (log10 lux)",
  shift_oxygen      = "Shift: oxygen",
  ovl_temperature   = "OVL: temperature",
  ovl_depth         = "OVL: depth",
  ovl_light         = "OVL: light",
  ovl_oxygen        = "OVL: oxygen"
)

fit_one_trait <- function(resp_name, trait) {
  d <- fish
  d$x <- as.numeric(scale(d[[trait]]))
  fit <- lm(reformulate(c("x", "lake"), responses[[resp_name]]), data = d)
  broom_like(fit) %>%
    filter(term == "x") %>%
    mutate(response = resp_name, predictor = trait, .before = 1)
}

exploratory <- expand_grid(response = names(responses),
                           predictor = names(predictors)) %>%
  pmap_dfr(~ fit_one_trait(..1, ..2)) %>%
  mutate(
    p_adj = p.adjust(p, method = "BH"),
    label = predictors[predictor],
    # back-transformed: % change in size-adjusted value per 1 SD
    pct_per_sd = (exp(estimate) - 1) * 100,
    pct_low = (exp(conf_low) - 1) * 100,
    pct_high = (exp(conf_high) - 1) * 100
  )

exploratory %>%
  select(response, label, pct_per_sd, pct_low, pct_high, p, p_adj) %>%
  mutate(across(c(pct_per_sd, pct_low, pct_high), ~ round(.x, 1)),
         across(c(p, p_adj), ~ signif(.x, 2))) %>%
  arrange(response, p) %>%
  print(n = Inf)

# ============================================================
# 4. Figures
# ============================================================

p_effects <- exploratory %>%
  mutate(label = factor(label, levels = rev(predictors)),
         significant = p_adj < 0.05) %>%
  ggplot(aes(pct_per_sd, label, color = significant)) +
  geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
  geom_errorbar(aes(xmin = pct_low, xmax = pct_high), width = 0, orientation = "y") +
  geom_point(size = 2.5) +
  facet_wrap(~ response) +
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "grey60"),
                     labels = c(`TRUE` = "FDR p < 0.05", `FALSE` = "n.s.")) +
  theme_classic() +
  labs(x = "% change in size-adjusted value per 1 SD of the habitat trait (95% CI)",
       y = NULL, color = NULL,
       title = "Habitat traits and their consequences, one trait at a time",
       subtitle = "Each estimate from response ~ trait + lake; 44 fish")

ggsave(file.path(fig_dir, "trait_effects.png"), p_effects,
       width = 10, height = 5, dpi = 120)

pc_long <- fish %>%
  select(fish_id, lake, PC1, PC2, log_energy, log_volume) %>%
  pivot_longer(c(PC1, PC2), names_to = "axis", values_to = "score") %>%
  pivot_longer(c(log_energy, log_volume), names_to = "response", values_to = "value") %>%
  mutate(response = recode(response,
                           log_energy = "Energy (size-adjusted)",
                           log_volume = "Volume searched (size-adjusted)"),
         ratio = exp(value))

p_pc <- ggplot(pc_long, aes(score, ratio, color = lake)) +
  geom_hline(yintercept = 1, color = "grey60", linetype = "dashed") +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.8) +
  facet_grid(response ~ axis, scales = "free") +
  scale_color_manual(values = c("ES" = "chocolate", "SP" = "dodgerblue4"),
                     labels = c("ES" = "Escanaba", "SP" = "Sparkling")) +
  theme_classic() +
  labs(x = "PCA score of directional habitat shifts",
       y = "Observed / expected for fish size", color = "Lake",
       title = "Direction of habitat shifts vs size-adjusted consequences")

ggsave(file.path(fig_dir, "pc_vs_consequences.png"), p_pc,
       width = 9, height = 7, dpi = 120)

