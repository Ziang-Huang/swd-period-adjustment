# ==============================================================================
# make_figures_56.R - Figures 5 (break-even) and 6 (shape-sensitivity collapse)
# Run from the project root (D:/swd_manuscript_revision1), i.e. the folder that
# contains results_ext/ and figures_v2/. Do NOT copy-paste from the chat/markdown;
# open this file in RStudio and click Source (or Ctrl+Alt+S).
# ==============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
dir.create("figures_v2", showWarnings = FALSE)

# --------------------------- Fig 5: break-even MSE crossover (B1) ------------
b1 <- bind_rows(lapply(list.files("results_ext/B1", pattern = "^trend_.*csv",
                                  full.names = TRUE), read.csv))

# bias loading g per unit trend (verified against simulation: sim/analytic ~ 1.00)
g_tab <- tibble(outcome = rep(c("binary", "continuous"), each = 2),
                J      = rep(c(4, 9), 2),
                g      = c(1.98, 4.45, 2.00, 4.49))

vline_dat <- b1 %>%
  left_join(g_tab, by = c("outcome", "J")) %>%
  group_by(outcome, J) %>%
  summarise(xv = sqrt(empse1[1]^2 - empse0[1]^2) / g[1], .groups = "drop")

fig5 <- b1 %>%
  left_join(g_tab, by = c("outcome", "J")) %>%
  ggplot(aes(magnitude)) +
  geom_line(aes(y = mse0, colour = "Unadjusted"), linewidth = 0.9) +
  geom_point(aes(y = mse0, colour = "Unadjusted")) +
  geom_line(aes(y = mse1, colour = "Categorical adjustment"), linewidth = 0.9) +
  geom_point(aes(y = mse1, colour = "Categorical adjustment")) +
  geom_vline(data = vline_dat, aes(xintercept = xv), linetype = "dashed") +
  facet_wrap(outcome ~ J, scales = "free_y",
             labeller = label_bquote(cols = .(outcome) ~ (J == .(J)))) +
  scale_colour_manual(values = c("Unadjusted" = "steelblue",
                                 "Categorical adjustment" = "maroon")) +
  labs(x = "Temporal trend per period (logit / SD units)",
       y = "Mean squared error of the intervention effect",
       title = "Break-even size of a linear temporal trend",
       subtitle = "Dashed line: closed-form break-even gamma* = SE0 * sqrt(IF^2 - 1) / g") +
  theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank())

ggsave("figures_v2/fig5_breakeven.tiff", fig5, width = 9, height = 5.5,
       dpi = 800, device = "tiff", compression = "lzw")
cat("fig5_breakeven.tiff written (800 dpi, LZW compression)\n")

# --------------------------- Fig 6: shape-sensitivity bias collapse (B2) -----
# Analytic bias loading (X'PX)^-1 X'P s for ANY trend surface s(t, x),
# equation (7) of Appendix A. Verified: sim/analytic in [0.995, 0.999].
g_obs <- function(J, sfun, I = 24, start = 2) {
  R <- I / (J - 1)
  d <- expand.grid(cluster = 1:I, t = 1:J)
  d$x <- as.integer(d$t >= start + (d$cluster - 1) %/% R)
  s <- sfun(d$t, d$x)
  xm <- ave(d$x, d$cluster)
  sm <- ave(s, d$cluster)
  sum((d$x - xm) * (s - sm)) / sum((d$x - xm)^2)
}

gs <- bind_rows(
  tibble(scenario = "step",         J = 4,
         g = g_obs(4, function(t, x) ifelse(t >= 2, 1, 0))),
  tibble(scenario = "step",         J = 9,
         g = g_obs(9, function(t, x) ifelse(t >= 5, 1, 0))),
  tibble(scenario = "step_early",   J = 9,
         g = g_obs(9, function(t, x) ifelse(t >= 2, 1, 0))),
  tibble(scenario = "seasonal",     J = 4,
         g = g_obs(4, function(t, x) sin(2 * pi * (t - 1) / 4))),
  tibble(scenario = "seasonal",     J = 9,
         g = g_obs(9, function(t, x) sin(2 * pi * (t - 1) / 4))),
  tibble(scenario = "quadratic",    J = 4,
         g = {z <- (1:4) - 2.5; g_obs(4, function(t, x) z[t]^2 / mean(z^2) - 1)}),
  tibble(scenario = "quadratic",    J = 9,
         g = {z <- (1:9) - 5;   g_obs(9, function(t, x) z[t]^2 / mean(z^2) - 1)}),
  tibble(scenario = "control_only", J = 4,
         g = g_obs(4, function(t, x) (t - 1) * (1 - x))),
  tibble(scenario = "control_only", J = 9,
         g = g_obs(9, function(t, x) (t - 1) * (1 - x))))

print(gs)   # analytic loadings; cross-check against Table in 3.7

b2 <- bind_rows(lapply(list.files("results_ext/B2", pattern = "^trend_.*csv",
                                  full.names = TRUE), read.csv))

fig6 <- b2 %>%
  filter(outcome == "continuous") %>%
  left_join(gs, by = c("scenario", "J")) %>%
  mutate(scenario = factor(scenario,
                           levels = c("step", "step_early", "seasonal",
                                      "quadratic", "control_only"))) %>%
  ggplot(aes(magnitude, bias0)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", colour = "grey60") +
  geom_point() +
  geom_line() +
  geom_abline(aes(slope = g, intercept = 0), linetype = "dashed", colour = "maroon") +
  facet_wrap(scenario ~ J, scales = "free", nrow = 3) +
  labs(x = "Scenario magnitude",
       y = "Bias of the unadjusted estimator",
       title = "Simulated bias collapses onto the analytic line g_shape x magnitude",
       subtitle = "Dashed maroon: analytic loading from equation (7); dotted: y = x") +
  theme_bw()

ggsave("figures_v2/fig6_shape_collapse.tiff", fig6, width = 9, height = 8,
       dpi = 800, device = "tiff", compression = "lzw")
cat("fig6_shape_collapse.tiff written (800 dpi, LZW compression)\n")
