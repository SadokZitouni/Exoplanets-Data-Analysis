# =====================================================================
# PART 2 - Figures and statistical tests
# =====================================================================
library(tidyverse)
library(broom)
library(scales)

dir.create("figures", showWarnings = FALSE)

# --- Read the cleaned data (limit columns read as text: no warning) ----
planetes <- read_csv(
  "exoplanetes_oec/planetes_propres.csv",
  col_types = cols(
    radius_rearth_limit = col_character(),
    radius_rjup_limit = col_character(),
    mass_mearth_limit = col_character(),
    mass_mjup_limit = col_character(),
    orbital_period_days_limit = col_character(),
    semi_major_axis_au_limit = col_character(),
    eccentricity_limit = col_character(),
    equilibrium_temperature_k_limit = col_character(),
    distance_parsec_limit = col_character()
  )
) |>
  filter(str_detect(lists, "Confirmed planets")) |>
  mutate(
    discovery_method_grp = discovery_method_grp |>
      as.factor() |> fct_infreq() |> fct_relevel("other", after = Inf)
  )

cat("Planets kept:", nrow(planetes), "\n")

ref_method <- "transit"
stopifnot(ref_method %in% levels(planetes$discovery_method_grp))

theme_set(theme_minimal(base_size = 14))
pal      <- scale_colour_brewer(palette = "Dark2")
pal_fill <- scale_fill_brewer(palette = "Dark2")

# --- Figure 1: discoveries per year by method --------------------------
fig1 <- planetes |>
  filter(!is.na(discovery_year)) |>
  count(discovery_year, discovery_method_grp) |>
  ggplot(aes(discovery_year, n, fill = discovery_method_grp)) +
  geom_col(width = 0.85) +
  pal_fill +
  labs(x = "Discovery year", y = "Planets discovered", fill = "Method",
       title = "Discovery waves follow the instruments")
ggsave("figures/fig1_history.png", fig1, width = 9, height = 5, dpi = 300)

# --- Figure 2: period vs radius (log-log) ------------------------------
fig2 <- planetes |>
  filter(!is.na(orbital_period_days_value), !is.na(radius_rearth_value)) |>
  ggplot(aes(orbital_period_days_value, radius_rearth_value,
             colour = discovery_method_grp)) +
  geom_point(alpha = 0.5, size = 1.4) +
  geom_hline(yintercept = c(1, 11.2), linetype = "dashed", colour = "grey50") +
  annotate("text", x = Inf, y = c(1, 11.2), label = c("Earth", "Jupiter"),
           hjust = 1.1, vjust = -0.5, colour = "grey40", size = 3.5) +
  scale_x_log10(labels = label_number(big.mark = " ")) +
  scale_y_log10() +
  pal +
  labs(x = "Orbital period (days, log scale)",
       y = "Radius (Earth radii, log scale)", colour = "Method",
       title = "Each method sees its own corner of parameter space")
ggsave("figures/fig2_parameter_space.png", fig2, width = 9, height = 6, dpi = 300)

# --- Test: Kruskal-Wallis + pairwise Wilcoxon (Holm) -------------------
run_kw <- function(data, var, min_n = 10) {
  d <- data |>
    filter(!is.na(.data[[var]])) |>
    group_by(discovery_method_grp) |>
    filter(n() >= min_n) |>
    ungroup() |>
    mutate(discovery_method_grp = droplevels(discovery_method_grp))
  
  kw <- kruskal.test(x = d[[var]], g = d$discovery_method_grp)
  n  <- nrow(d)
  pw <- pairwise.wilcox.test(d[[var]], d$discovery_method_grp,
                             p.adjust.method = "holm", exact = FALSE)
  list(
    summary = d |>
      group_by(discovery_method_grp) |>
      summarise(n = n(), median = median(.data[[var]]),
                q1 = quantile(.data[[var]], 0.25),
                q3 = quantile(.data[[var]], 0.75), .groups = "drop"),
    kw = tibble(H = unname(kw$statistic), df = unname(kw$parameter),
                p = kw$p.value, n = n,
                epsilon_sq = unname(kw$statistic) / (n - 1)),
    pairwise = tidy(pw)
  )
}

vars <- c("radius_rearth_value", "orbital_period_days_value")
tests <- map(vars, \(v) run_kw(planetes, v))
names(tests) <- vars

walk2(tests, vars, \(t, v) {
  cat("\n=====", v, "=====\n")
  print(t$summary)
  print(t$kw, width = Inf)
  print(t$pairwise, n = Inf)
})

write_csv(bind_rows(map(tests, "kw"), .id = "variable"),
          "exoplanetes_oec/tests_kruskal.csv")
write_csv(bind_rows(map(tests, "pairwise"), .id = "variable"),
          "exoplanetes_oec/tests_pairwise.csv")

# --- Figure 3: radius distributions by method --------------------------
fig3 <- planetes |>
  filter(!is.na(radius_rearth_value)) |>
  group_by(discovery_method_grp) |>
  filter(n() >= 10) |>
  ungroup() |>
  ggplot(aes(discovery_method_grp, radius_rearth_value,
             fill = discovery_method_grp)) +
  geom_boxplot(outlier.alpha = 0.3, show.legend = FALSE) +
  scale_y_log10() +
  pal_fill +
  labs(x = NULL, y = "Radius (Earth radii, log scale)",
       title = "Radius distributions differ by detection method")
ggsave("figures/fig3_radius_by_method.png", fig3, width = 8, height = 5, dpi = 300)

# --- Figure 4: missingness as a finding --------------------------------
miss <- planetes |>
  group_by(discovery_method_grp) |>
  summarise(n = n(),
            Radius = mean(has_radius),
            Mass   = mean(has_mass),
            .groups = "drop")
print(miss)

fig4 <- miss |>
  pivot_longer(c(Radius, Mass), names_to = "quantity", values_to = "share") |>
  mutate(label = paste0(discovery_method_grp, "\n(n = ", n, ")")) |>
  ggplot(aes(label, share, fill = quantity)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_fill_manual(values = c(Radius = "#1b9e77", Mass = "#d95f02")) +
  labs(x = NULL, y = "Share of planets with a measurement", fill = NULL,
       title = "What gets measured depends on how the planet was found")
ggsave("figures/fig4_missingness.png", fig4, width = 9, height = 5, dpi = 300)

# --- Regression: nature or instruments? --------------------------------
reg <- planetes |>
  filter(!is.na(log10_radius_rearth), !is.na(discovery_year),
         discovery_year >= 1995) |>
  group_by(discovery_method_grp) |>
  filter(n() >= 10) |>
  ungroup() |>
  mutate(discovery_method_grp = droplevels(discovery_method_grp))

m0 <- lm(log10_radius_rearth ~ discovery_year, data = reg)
m1 <- lm(log10_radius_rearth ~ discovery_year + discovery_method_grp, data = reg)
m2 <- lm(log10_radius_rearth ~ discovery_year,
         data = filter(reg, discovery_method_grp == ref_method))

year_effect <- bind_rows(
  `M0: year only`     = tidy(m0, conf.int = TRUE),
  `M1: year + method` = tidy(m1, conf.int = TRUE),
  `M2: transit only`  = tidy(m2, conf.int = TRUE),
  .id = "model"
) |>
  filter(term == "discovery_year") |>
  mutate(pct_change_per_year = 100 * (10^estimate - 1))

print(year_effect, width = Inf)
print(anova(m0, m1))
print(map_dfr(list(M0 = m0, M1 = m1, M2 = m2), glance, .id = "model") |>
        select(model, r.squared, adj.r.squared, nobs))
write_csv(year_effect, "exoplanetes_oec/regression_year_effect.csv")

png("figures/diag_m1.png", width = 1000, height = 1000, res = 150)
par(mfrow = c(2, 2)); plot(m1); par(mfrow = c(1, 1))
dev.off()

# --- Figure 5: pooled vs within-method trends --------------------------
fig5 <- reg |>
  ggplot(aes(discovery_year, radius_rearth_value)) +
  geom_point(aes(colour = discovery_method_grp), alpha = 0.35, size = 1.2) +
  geom_smooth(aes(group = 1), method = "lm", colour = "black", se = FALSE,
              linewidth = 1.2) +
  geom_smooth(aes(colour = discovery_method_grp), method = "lm", se = FALSE,
              linewidth = 0.8, linetype = "dashed") +
  scale_y_log10() +
  pal +
  labs(x = "Discovery year", y = "Radius (Earth radii, log scale)",
       colour = "Method",
       title = "Pooled trend (black) vs within-method trends (dashed)")
ggsave("figures/fig5_regression.png", fig5, width = 9, height = 5.5, dpi = 300)

cat("\nDone. Figures are in the 'figures' folder.\n")