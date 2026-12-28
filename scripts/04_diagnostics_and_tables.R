# =========================================================================
# 04_diagnostics_and_tables.R
# LOOIC entropy, Rhat diagnostics, Table 4, priors, and Figure A1
# =========================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(brms)
library(tidybayes)
library(loo)
library(bayesplot)
library(ggh4x)

fit_A <- readRDS("output/models/fit_A.rds")
fit_D <- readRDS("output/models/fit_D.rds")
fit_B <- readRDS("output/models/fit_B.rds")
fit_C <- readRDS("output/models/fit_C.rds")

# 5A. Predictive Entropy (LOOIC)
loo_A <- loo(fit_A)
loo_D <- loo(fit_D)
loo_B <- loo(fit_B, reloo = TRUE)
loo_C <- loo(fit_C, reloo = TRUE)

cat("\n=======================================================\n")
cat("      BAYESIAN PERCEPTUAL ENTROPY (LOOIC METRICS)      \n")
cat("=======================================================\n")
cat("1. Proto-Qatari:  ", round(loo_A$estimates["looic", "Estimate"], 1), "\n")
cat("2A. F2 first:     ", round(loo_D$estimates["looic", "Estimate"], 1), "\n")
cat("2B. VOT first:    ", round(loo_B$estimates["looic", "Estimate"], 1), "\n")
cat("3. Modern Qatari: ", round(loo_C$estimates["looic", "Estimate"], 1), "\n")
cat("=======================================================\n")

# 5B. Fixed Effects & 95% Credible Intervals (Table 4)
extract_cis <- function(model, state_name) {
  df <- as.data.frame(fixef(model, probs = c(0.025, 0.975)))
  df$Parameter <- rownames(df)
  df$State     <- state_name
  rownames(df) <- NULL
  
  df %>%
    filter(Parameter != "Intercept") %>%
    mutate(
      Parameter = ifelse(Parameter == "vot_scaled", "VOT (scaled)", "F2 (scaled)"),
      Estimate  = round(Estimate, 2),
      `95% CrI` = paste0("[", sprintf("%.2f", round(Q2.5, 2)), ", ", sprintf("%.2f", round(Q97.5, 2)), "]")
    ) %>%
    dplyr::select(State, Parameter, Estimate, `95% CrI`)
}

ci_table <- bind_rows(
  extract_cis(fit_A, "1. Proto-Qatari"),
  extract_cis(fit_D, "2A. Vowel Backs First"),
  extract_cis(fit_B, "2B. Aspiration First"),
  extract_cis(fit_C, "3. Modern Qatari")
)

if (!dir.exists("output/tables")) dir.create("output/tables", recursive = TRUE)
write.csv(ci_table, "output/tables/Table4_Credible_Intervals.csv", row.names = FALSE)
print(ci_table, row.names = FALSE)

# 5C. Rhat Convergence Diagnostics
model_list <- list(
  "1. Proto-Qatari"               = fit_A,
  "2A. Path A: Vowel Backs First" = fit_D,
  "2B. Path B: Aspiration First"  = fit_B,
  "3. Modern Qatari"              = fit_C
)

rhat_table <- bind_rows(lapply(names(model_list), function(name) {
  fixed_effects <- as.data.frame(summary(model_list[[name]])$fixed)
  data.frame(
    State     = name,
    Parameter = rownames(fixed_effects),
    Rhat      = round(fixed_effects$Rhat, 3)
  )
}))

write.csv(rhat_table, "output/tables/Rhat_Convergence_Diagnostics.csv", row.names = FALSE)
print(rhat_table, row.names = FALSE)

# 5D. MCMC Trace Plots
pdf("output/figures/Appendix_MCMC_Traceplots.pdf", width = 8, height = 10)
print(mcmc_trace(fit_A, pars = c("b_Intercept", "b_vot_scaled", "b_f2_scaled")) + ggtitle("State 1: Proto-Qatari"))
print(mcmc_trace(fit_D, pars = c("b_Intercept", "b_vot_scaled", "b_f2_scaled")) + ggtitle("State 2A: Vowel Backs First"))
print(mcmc_trace(fit_B, pars = c("b_Intercept", "b_vot_scaled", "b_f2_scaled")) + ggtitle("State 2B: Aspiration First"))
print(mcmc_trace(fit_C, pars = c("b_Intercept", "b_vot_scaled", "b_f2_scaled")) + ggtitle("State 3: Modern Qatari"))
dev.off()

# 5E. Posterior Cue Weight Evolution Plot (Figure A1)
extract_weights <- function(model, state_label, path_label, y_order) {
  model %>%
    as_draws_df() %>%
    as.data.frame() %>%
    dplyr::select(b_vot_scaled, b_f2_scaled) %>%
    mutate(
      VOT_Weight = abs(b_vot_scaled),
      F2_Weight  = abs(b_f2_scaled),
      State      = state_label,
      Path       = path_label,
      Order      = y_order
    )
}

draws_proto  <- extract_weights(fit_A, "1. Proto-Qatari",  "Both Paths", 1)
draws_crisis  <- extract_weights(fit_D, "2A. F2 First",      "Path A",     2)
draws_hyper  <- extract_weights(fit_B, "2B. VOT First",     "Path B",     2)
draws_modern <- extract_weights(fit_C, "3. Modern Qatari",  "Both Paths", 3)

posteriors_path_A <- bind_rows(draws_proto, draws_crisis, draws_modern) %>%
  mutate(State = reorder(State, desc(Order)))
posteriors_path_B <- bind_rows(draws_proto, draws_hyper, draws_modern) %>%
  mutate(State = reorder(State, desc(Order)))

data_long_A <- posteriors_path_A %>%
  pivot_longer(cols = c(VOT_Weight, F2_Weight), names_to = "Cue", values_to = "Weight") %>%
  mutate(Cue = ifelse(Cue == "VOT_Weight", "VOT Posterior Weight", "F2 Posterior Weight"))

plot_A <- ggplot(data_long_A, aes(x = Weight, y = State, fill = Cue, slab_color = Cue)) +
  stat_halfeye(
    .width = c(0.66, 0.95),
    point_interval = "median_qi",
    slab_linewidth = 0.5,
    interval_size_range = c(0.5, 1),
    interval_color = "black",
    point_color = "black"
  ) +
  scale_fill_manual(values = c("F2 Posterior Weight" = scales::alpha("#2ca02c", 0.5), "VOT Posterior Weight" = scales::alpha("#d62728", 0.5))) +
  scale_color_manual(aesthetics = "slab_color", values = c("F2 Posterior Weight" = "#145214", "VOT Posterior Weight" = "#7f0000")) +
  facet_wrap(~Cue, scales = "free_x") +
  ggh4x::facetted_pos_scales(
    x = list(
      Cue == "F2 Posterior Weight"  ~ scale_x_continuous(limits = c(0, 4.5), expand = c(0, 0)),
      Cue == "VOT Posterior Weight" ~ scale_x_continuous(limits = c(0, 8),   expand = c(0, 0))
    )
  ) +
  labs(title = "Path A", x = "Parameter Estimate (Log-Odds)", y = "") +
  theme_bw() +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 12), strip.text = element_text(face = "bold", size = 10))

data_long_B <- posteriors_path_B %>%
  pivot_longer(cols = c(VOT_Weight, F2_Weight), names_to = "Cue", values_to = "Weight") %>%
  mutate(Cue = ifelse(Cue == "VOT_Weight", "VOT Posterior Weight", "F2 Posterior Weight"))

plot_B <- ggplot(data_long_B, aes(x = Weight, y = State, fill = Cue, slab_color = Cue)) +
  stat_halfeye(
    .width = c(0.66, 0.95),
    point_interval = "median_qi",
    slab_linewidth = 0.5,
    interval_size_range = c(0.5, 1),
    interval_color = "black",
    point_color = "black"
  ) +
  scale_fill_manual(values = c("F2 Posterior Weight" = scales::alpha("#2ca02c", 0.5), "VOT Posterior Weight" = scales::alpha("#d62728", 0.5))) +
  scale_color_manual(aesthetics = "slab_color", values = c("F2 Posterior Weight" = "#145214", "VOT Posterior Weight" = "#7f0000")) +
  facet_wrap(~Cue, scales = "free_x") +
  ggh4x::facetted_pos_scales(
    x = list(
      Cue == "F2 Posterior Weight"  ~ scale_x_continuous(limits = c(0, 4.5), expand = c(0, 0)),
      Cue == "VOT Posterior Weight" ~ scale_x_continuous(limits = c(0, 8),   expand = c(0, 0))
    )
  ) +
  labs(title = "Path B", x = "Parameter Estimate (Log-Odds)", y = "") +
  theme_bw() +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 12), strip.text = element_text(face = "bold", size = 10))

bayes_final_plot <- (plot_A / plot_B) +
  plot_annotation(
    title    = "Posterior Cue Weights (Bayesian Inference)",
    subtitle = "Points = Median; Thick Bars = 67% CrI; Thin Bars = 95% CrI",
    theme    = theme(plot.title = element_text(size = 14, face = "bold"))
  )

ggsave("output/figures/FigureA1_Paths.png", plot = bayes_final_plot, width = 9, height = 7, dpi = 300)
message("Diagnostics and Figure A1 successfully saved.")
