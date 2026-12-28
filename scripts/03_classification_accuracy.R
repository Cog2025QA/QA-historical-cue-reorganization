# =========================================================================
# 03_classification_accuracy.R
# Posterior classification accuracy and Figure 3 layout
# =========================================================================

library(dplyr)
library(ggplot2)
library(patchwork)
library(brms)

states <- readRDS("data/simulated_states.rds")
fit_A  <- readRDS("output/models/fit_A.rds")
fit_D  <- readRDS("output/models/fit_D.rds")
fit_B  <- readRDS("output/models/fit_B.rds")
fit_C  <- readRDS("output/models/fit_C.rds")

evaluate_state <- function(data, fit_model, state_name, desc) {
  post_probs <- posterior_epred(fit_model)
  true_labels <- as.numeric(data$category == "plain")
  
  acc_per_draw <- apply(post_probs, 1, function(p) {
    pred_class <- ifelse(p > 0.5, 1, 0)
    mean(pred_class == true_labels)
  })
  
  acc_mean <- round(mean(acc_per_draw) * 100, 1)
  acc_ci   <- round(quantile(acc_per_draw, probs = c(0.025, 0.975)) * 100, 1)
  
  p <- ggplot(data, aes(x = f2, y = vot, color = category)) +
    geom_point(size = 1.5) +
    stat_ellipse(data = data, linewidth = 0.8, linetype = "dashed") +
    annotate(
      "text", x = Inf, y = Inf,
      label = paste0("Acc: ", sprintf("%.1f", acc_mean), "%\n[", acc_ci[1], "–", acc_ci[2], "%]"),
      hjust = 1.1, vjust = 1.5, fontface = "bold", size = 4, color = "black"
    ) +
    scale_color_manual(
      values = c("plain" = scales::alpha("#2ca02c", 0.7), "emphatic" = scales::alpha("#d62728", 0.5)),
      labels = c("plain" = "Plain", "emphatic" = "Emphatic")
    ) +
    guides(color = guide_legend(title = "Category:", override.aes = list(size = 3, alpha = 0.75))) +
    labs(title = state_name, subtitle = desc, x = "F2 (Hz)", y = "VOT (ms)") +
    coord_cartesian(ylim = c(0, 115)) +
    theme_bw() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "right",
      plot.title       = element_text(size = 12, face = "bold"),
      plot.subtitle    = element_text(size = 10)
    )
  
  list(accuracy = acc_mean, ci = acc_ci, plot = p, model = fit_model)
}

res_proto  <- evaluate_state(states$df_proto, fit_A, "1. Proto-Qatari", "Front vowel, short VOT")
res_crisis  <- evaluate_state(states$df_crisis, fit_D, "2A. Path A",      "Vowel backs first")
res_hyper  <- evaluate_state(states$df_hyper, fit_B, "2B. Path B",      "Aspiration first")
res_modern <- evaluate_state(states$df_modern, fit_C, "3. Modern Qatari", "Backed vowel, long VOT")

# Assemble multi-panel Figure 3
final_matrix_layout <- guide_area() / (
  (res_proto$plot | res_crisis$plot) /
    (res_hyper$plot | res_modern$plot)
)

final_plot <- final_matrix_layout +
  plot_layout(guides = "collect", heights = unit(c(1, 0.5), c("cm", "null"))) &
  theme(
    legend.position = "top",
    legend.box      = "horizontal",
    legend.margin   = margin(b = 0, t = 0, unit = "pt"),
    legend.title    = element_text(face = "bold", size = 11),
    legend.text     = element_text(size = 10)
  )

final_plot <- final_plot +
  plot_annotation(
    title    = "Four Diachronic Simulation Models",
    subtitle = "Dashed lines are 95% CI",
    theme    = theme(
      plot.title    = element_text(size = 14, face = "bold", margin = margin(b = 4)),
      plot.subtitle = element_text(size = 11, margin = margin(b = 1))
    )
  )

if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE)
ggsave("output/figures/Figure4_4states.png", plot = final_plot, width = 8, height = 9, dpi = 300)

cat("\n--- BAYESIAN POSTERIOR CLASSIFICATION ACCURACIES (Mean & 95% CrI) ---\n")
cat("1. Proto-Qatari:     ", res_proto$accuracy, "% [", res_proto$ci[1], "%, ", res_proto$ci[2], "%]\n", sep = "")
cat("2A. Path A (F2 1st): ", res_crisis$accuracy, "% [", res_crisis$ci[1], "%, ", res_crisis$ci[2], "%]\n", sep = "")
cat("2B. Path B (VOT 1st):", res_hyper$accuracy, "% [", res_hyper$ci[1], "%, ", res_hyper$ci[2], "%]\n", sep = "")
cat("3. Modern Qatari:    ", res_modern$accuracy, "% [", res_modern$ci[1], "%, ", res_modern$ci[2], "%]\n", sep = "")
