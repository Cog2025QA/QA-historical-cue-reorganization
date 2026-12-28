# =========================================================================
# 05_hypothesis_testing.R
# Causal pathway evaluation, Delta comparison, and Figure A2
# =========================================================================

library(dplyr)
library(ggplot2)
library(patchwork)
library(brms)

fit_A <- readRDS("output/models/fit_A.rds")
fit_D <- readRDS("output/models/fit_D.rds")
fit_B <- readRDS("output/models/fit_B.rds")
fit_C <- readRDS("output/models/fit_C.rds")

post_A <- as_draws_df(fit_A)
post_B <- as_draws_df(fit_B)
post_C <- as_draws_df(fit_C)
post_D <- as_draws_df(fit_D)

# Match number of draws across models
n <- min(nrow(post_A), nrow(post_B), nrow(post_C), nrow(post_D))
set.seed(42)
idx_A <- sample(nrow(post_A), n)
idx_B <- sample(nrow(post_B), n)
idx_C <- sample(nrow(post_C), n)
idx_D <- sample(nrow(post_D), n)

# Derived quantities
dominance_A <- post_A$b_vot_scaled[idx_A] - post_A$b_f2_scaled[idx_A]
dominance_B <- post_B$b_vot_scaled[idx_B] - post_B$b_f2_scaled[idx_B]
dominance_D <- post_D$b_vot_scaled[idx_D] - post_D$b_f2_scaled[idx_D]
dominance_C <- post_C$b_vot_scaled[idx_C] - post_C$b_f2_scaled[idx_C]

delta_B <- dominance_C - dominance_B
delta_D <- dominance_C - dominance_D

# Hypothesis Test & Effect Size
prob_ABC   <- mean(delta_D > delta_B)
diff_delta <- delta_D - delta_B
ci_diff    <- quantile(diff_delta, c(0.025, 0.5, 0.975))

cat("\n====================================\n")
cat("P(Path A produces stronger shift):", round(prob_ABC, 3), "\n")
cat("Difference (Path A - Path B) 95% CrI:\n")
print(round(ci_diff, 3))
cat("====================================\n")

# Plots for Figure A2
df_dom <- data.frame(
  stage = factor(rep(c("A", "B", "D", "C"), each = length(dominance_A)), levels = c("A", "D", "B", "C")),
  dominance = c(dominance_A, dominance_B, dominance_D, dominance_C)
)

p1 <- ggplot(df_dom, aes(x = stage, y = dominance, fill = stage)) +
  geom_violin(color = "black", alpha = 0.7) +
  stat_summary(fun = median, geom = "point", size = 2, color = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_fill_manual(values = c(
    "A" = "#377EB8",  # Proto
    "D" = "#999999",  # 2A (Neutralized)
    "B" = "#984EA3",  # 2B (Strong VOT)
    "C" = "#E41A1C"   # Modern
  )) +
  labs(title = "A. Cue dominance across states", x = "State", y = "Dominance (VOT − F2)") +
  scale_x_discrete(labels = c(
    "A" = "Proto\n(F2-dominant)",
    "D" = "2A\n(Neutralized)",
    "B" = "2B\n(VOT-dominant)",
    "C" = "Modern\n(VOT-dominant)"
  )) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(size = 11), legend.position = "none", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

df_shift_long <- data.frame(shift = c(delta_D, delta_B), path = rep(c("Path A", "Path B"), each = length(delta_B)))

p2 <- ggplot(df_shift_long, aes(x = shift, fill = path)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  guides(fill = guide_legend(title = "Path:", override.aes = list(size = 3, alpha = 0.5))) +
  labs(title = "B. Dominance shifts\nin Paths A and B", x = "Shift in dominance", y = "Density", fill = "Path") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12), axis.text.x = element_text(size = 11), legend.position = "top")

df_diff <- data.frame(value = as.vector(diff_delta))

p3 <- ggplot(df_diff, aes(x = value)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(title = "C. Difference\n(Path A − Path B)", x = "Shift in difference", y = NULL) +
  theme_minimal() +
  theme(plot.title = element_text(size = 12), axis.text.x = element_text(size = 11))

top_row    <- (plot_spacer() | p1 | plot_spacer()) + plot_layout(widths = c(0.5, 5, 1))
bottom_row <- (p2 | p3) + plot_layout(widths = c(1.5, 1))
delta_plot <- top_row / bottom_row

ggsave("output/figures/FigureA2_Delta.png", plot = delta_plot, width = 8, height = 10, dpi = 300)
message("Hypothesis test completed; Figure A2 saved.")
