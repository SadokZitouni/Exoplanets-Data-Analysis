library(tidyverse)
library(scales)

# One fixed color per method, used in every figure
method_cols <- c(transit = "#1b9e77", rv = "#d95f02",
                 microlensing = "#7570b3", imaging = "#e7298a",
                 timing = "#66a61e", other = "#e6ab02")
col_scale  <- scale_colour_manual(values = method_cols, drop = TRUE)
fill_scale <- scale_fill_manual(values = method_cols, drop = TRUE)
snap <- "Data: Open Exoplanet Catalogue, snapshot up to October 2023"

# Figure 1
fig1 <- planetes |>
  filter(!is.na(discovery_year)) |>
  count(discovery_year, discovery_method_grp) |>
  ggplot(aes(discovery_year, n, fill = discovery_method_grp)) +
  geom_col(width = 0.85) +
  fill_scale +
  labs(x = "Discovery year", y = "Planets discovered", fill = "Method",
       title = "Discovery waves follow the instruments",
       caption = paste0(snap, ". 2023 is a partial year."))
ggsave("figures/fig1_history_final.png", fig1, width = 9, height = 5, dpi = 300)

# Figure 2
fig2 <- planetes |>
  filter(!is.na(orbital_period_days_value), !is.na(radius_rearth_value)) |>
  ggplot(aes(orbital_period_days_value, radius_rearth_value,
             colour = discovery_method_grp)) +
  geom_point(alpha = 0.5, size = 1.4) +
  geom_hline(yintercept = c(1, 11.2), linetype = "dashed", colour = "grey50") +
  annotate("text", x = Inf, y = c(1, 11.2), label = c("Earth", "Jupiter"),
           hjust = 1.1, vjust = -0.5, colour = "grey40", size = 3.5) +
  scale_x_log10(breaks = 10^(0:7), labels = label_number(big.mark = " ")) +
  scale_y_log10() +
  col_scale +
  labs(x = "Orbital period (days, log scale)",
       y = "Radius (Earth radii, log scale)", colour = "Method",
       title = "Each method sees its own corner of parameter space",
       caption = "Only planets with both a period and a radius. Microlensing is absent (5 periods in total).")
ggsave("figures/fig2_parameter_space_final.png", fig2, width = 9, height = 6, dpi = 300)

# Figure 3
d3 <- planetes |>
  filter(!is.na(radius_rearth_value)) |>
  group_by(discovery_method_grp) |>
  filter(n() >= 10) |>
  mutate(label = paste0(discovery_method_grp, "\n(n = ", comma(n()), ")")) |>
  ungroup() |>
  mutate(label = fct_reorder(label, as.integer(discovery_method_grp)))

fig3 <- ggplot(d3, aes(label, radius_rearth_value, fill = discovery_method_grp)) +
  geom_boxplot(outlier.alpha = 0.3, show.legend = FALSE) +
  scale_y_log10() +
  fill_scale +
  labs(x = NULL, y = "Radius (Earth radii, log scale)",
       title = "Radius distributions differ by detection method",
       caption = "Only planets with a measured radius (99% of transit planets, 12% of rv planets).")
ggsave("figures/fig3_radius_by_method_final.png", fig3, width = 8, height = 5, dpi = 300)

# Figure 4 (different colors: this figure is about the measurement, not the method)
fig4 <- miss |>
  pivot_longer(c(Radius, Mass), names_to = "quantity", values_to = "share") |>
  mutate(label = paste0(discovery_method_grp, "\n(n = ", comma(n), ")"),
         label = fct_reorder(label, as.integer(factor(discovery_method_grp,
                                                      levels = levels(planetes$discovery_method_grp))))) |>
  ggplot(aes(label, share, fill = quantity)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_fill_manual(values = c(Radius = "#2c7fb8", Mass = "#969696")) +
  labs(x = NULL, y = "Share of planets with a measurement", fill = NULL,
       title = "What gets measured depends on how the planet was found",
       caption = "Only 1,511 of 5,200 planets (29%) have both a radius and a mass.")
ggsave("figures/fig4_missingness_final.png", fig4, width = 9, height = 5, dpi = 300)

# Figure 5
fig5 <- reg |>
  ggplot(aes(discovery_year, radius_rearth_value)) +
  geom_point(aes(colour = discovery_method_grp), alpha = 0.35, size = 1.2) +
  geom_smooth(aes(group = 1), method = "lm", colour = "black", se = FALSE,
              linewidth = 1.2) +
  geom_smooth(aes(colour = discovery_method_grp), method = "lm", se = FALSE,
              linewidth = 0.8, linetype = "dashed") +
  scale_y_log10() +
  col_scale +
  labs(x = "Discovery year", y = "Radius (Earth radii, log scale)",
       colour = "Method",
       title = "Pooled trend (black) vs within-method trends (dashed)",
       caption = "Microlensing line rests on very few planets.")
ggsave("figures/fig5_regression_final.png", fig5, width = 9, height = 5.5, dpi = 300)

cat("\nDone. Final figures are in the 'figures' folder (names end in _final).\n")