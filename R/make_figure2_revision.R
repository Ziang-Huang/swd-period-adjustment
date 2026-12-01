# ==============================================================================
# make_figure2_revision.R - Revision 2 (2026-11-28): Figure 2 dose-response with
# the closed-form curve (A6) overlaid, plus Figure 1 x-axis label fix
# ("Cohen's h" instead of "Standardized effect size (h / d)" for the binary-only
# panel). Data: figures_v2/inflation_summary.csv (deposited bootstrap CIs) and
# results_v2 power CSVs. Style and geometry identical to swd_figures.R v2.2.
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })

COL_BIN  <- "#B22222"   # binary (red)
COL_CONT <- "#1f77b4"   # continuous (blue)
COL_CORRECT <- "steelblue"
COL_OVERFIT <- "maroon"

theme_swd <- function(base_size = 10, style = "stata") {
  theme_bw() + theme(
    text              = element_text(size = base_size),
    panel.grid        = element_blank(),
    panel.border      = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    axis.ticks        = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.length = unit(-0.12, "cm"),
    axis.text.x       = element_text(margin = margin(t = 0.30, unit = "cm"), size = base_size - 1),
    axis.text.y       = element_text(margin = margin(r = 0.30, unit = "cm"), size = base_size - 1),
    axis.title        = element_text(size = base_size),
    legend.position   = "right", legend.title = element_blank(),
    legend.background = element_blank(),
    plot.title        = element_text(size = base_size + 2, hjust = 0),
    plot.subtitle     = element_text(size = base_size, hjust = 0),
    plot.margin       = margin(8, 12, 8, 8))
}

dir.create("figures_revision2", showWarnings = FALSE)

# ---------------- Figure 2: dose-response + closed form ------------------------
summ <- read.csv("Figures/inflation_summary.csv") %>%
  mutate(outcome = factor(outcome, levels = c("Binary (Cohen's h)", "Continuous (Cohen's d)")))

theory_IF <- function(J) sqrt(2 * (J - 1) / (J - 2))
th <- data.frame(J = seq(3.4, 9.5, length.out = 200))
th$IF <- theory_IF(th$J)

d <- summ %>% filter(icc == 0.10)
p2 <- ggplot(d, aes(J, inflation)) +
  geom_hline(yintercept = 1, linetype = "dotted", linewidth = 0.5) +
  geom_line(data = th, aes(x = J, y = IF, linetype = "Closed form (A6)"),
            colour = "black", linewidth = 0.7, inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = infl_lo, ymax = infl_hi, colour = outcome),
                width = 0.12, linewidth = 0.7) +
  geom_line(aes(colour = outcome), linewidth = 0.9) +
  geom_point(aes(colour = outcome), size = 2.6) +
  scale_colour_manual(values = c("Binary (Cohen's h)" = COL_BIN,
                                 "Continuous (Cohen's d)" = COL_CONT)) +
  scale_linetype_manual(values = c("Closed form (A6)" = "dashed")) +
  scale_x_continuous(breaks = sort(unique(d$J))) +
  labs(title = "Over-Adjustment Penalty vs. Number of Periods",
       subtitle = "Inflation factor at 80% power (bootstrap 95% CI) | I=24 | ICC=0.10 | canonical SWD",
       x = "Number of periods (J)", y = "Effect-size inflation factor (x)") +
  theme_swd() + theme(legend.position = "bottom", legend.box = "vertical")
ggsave("figures_revision2/dose_response_closedform.png", p2, width = 7, height = 6, dpi = 300)

# ---------------- Figure 1: binary 4-period power curve, x-label fix -----------
pc <- read.csv("Results/power_binary_4p_icc0.1.csv")
p1 <- ggplot(pc, aes(es)) +
  geom_hline(yintercept = 80, linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = power_correct, colour = "Correct model"), linewidth = 0.8) +
  geom_point(aes(y = power_correct, colour = "Correct model"), size = 2.2) +
  geom_line(aes(y = power_overfit, colour = "Over-fitted model"), linewidth = 0.8) +
  geom_point(aes(y = power_overfit, colour = "Over-fitted model"), size = 2.2) +
  scale_colour_manual(values = c("Correct model" = COL_CORRECT,
                                 "Over-fitted model" = COL_OVERFIT)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(title = "Simulated Power: 4-Period Stepped Wedge Design",
       subtitle = "Binary (Cohen's h) | 4 periods | I=24 | ICC=0.10 | n=140/cell",
       x = "Standardized effect size (Cohen's h)", y = "Power (%)") +
  theme_swd() + theme(legend.position = "bottom")
ggsave("figures_revision2/power_binary_4p_icc0.10_hlabel.png", p1, width = 7, height = 6, dpi = 300)

cat("=== revision-2 figures written to figures_revision2/ ===\n")
