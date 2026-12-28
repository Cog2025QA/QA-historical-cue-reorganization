# =========================================================================
# 06_ideal_observer_sim.R
# Ideal Observer continuous trajectory simulation & Figure A3
# =========================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(furrr)
library(ggplot2)

plan(multisession)

study_specs <- readRDS("data/study_specs.rds")

speaker_counts <- c("K21" = 8, "K22" = 10, "K23" = 16, "K25" = 10)

s <- study_specs |>
  mutate(
    cat_short = ifelse(category == "plain", "p", "e"),
    n_spk     = speaker_counts[study]
  ) |>
  dplyr::select(study, n = n_spk, cat_short, v = vot_m, v_sd = vot_sd, f = f2_m, f_sd = f2_sd) |>
  pivot_wider(
    names_from  = cat_short,
    values_from = c(v, v_sd, f, f_sd),
    names_glue  = "{cat_short}{.value}"
  )

N <- 2000
set.seed(42)
z1 <- rnorm(N); z2 <- rnorm(N); z3 <- rnorm(N); z4 <- rnorm(N)
z12_sq <- z1^2 + z2^2
z34_sq <- z3^2 + z4^2

sl <- function(m, sd) sqrt(log1p((sd / m)^2))

accuracy <- function(pv, pv_sd, ev, ev_sd, pf, pf_sd, ef, ef_sd) {
  sp <- sl(pv, pv_sd); mp <- log(pv) - sp^2 / 2
  se <- sl(ev, ev_sd); me <- log(ev) - se^2 / 2
  
  c2 <- 2 * log((se * ef_sd) / (sp * pf_sd))
  dm <- mp - me
  df <- pf - ef
  
  llr_p <- c2 - z12_sq + ((dm + sp * z1) / se)^2 + ((df + pf_sd * z2) / ef_sd)^2
  llr_e <- c2 + z34_sq - ((-dm + se * z3) / sp)^2 - ((-df + ef_sd * z4) / pf_sd)^2
  
  (mean(llr_p > 0) + mean(llr_e <= 0)) / 2
}

t_grid <- seq(0, 1, length.out = 21)
first  <- pmin(2 * t_grid, 1)
second <- pmax(2 * t_grid - 1, 0)

paths <- list(
  "F2 first"     = list(f = first,  v = second),
  "VOT first"    = list(f = second, v = first),
  "Simultaneous" = list(f = t_grid, v = t_grid)
)

d0_vals <- c(0, 5, 10, 15, 20, 25)
n_draws <- 400

traj_grid <- imap_dfr(paths, \(p, nm) {
  tibble(t = t_grid, path = factor(nm, levels = names(paths)), f = p$f, v = p$v)
}) |>
  crossing(d0 = d0_vals)

draws <- map_dfr(seq_len(n_draws), \(d) {
  s |>
    mutate(
      draw = d,
      across(c(pv, ev, pf, ef), \(x) rnorm(n(), x, pick(ends_with("_sd"))[[paste0(cur_column(), "_sd")]] / sqrt(n))),
      shift_f2 = runif(1, 300, 600)
    )
})

df_plot <- cross_join(draws, traj_grid) |>
  mutate(
    acc = future_pmap_dbl(
      list(
        pv    = ev + d0 + v * (pv - ev - d0),
        pv_sd = ev_sd + v * (pv_sd - ev_sd),
        ev    = ev,
        ev_sd = ev_sd,
        pf    = pf + (1 - f) * shift_f2,
        pf_sd = pf_sd,
        ef    = ef,
        ef_sd = ef_sd
      ),
      accuracy
    )
  ) |>
  summarise(acc = weighted.mean(acc, n), .by = c(draw, t, path, d0)) |>
  summarise(
    lo  = quantile(acc, 0.025) * 100,
    mid = median(acc) * 100,
    hi  = quantile(acc, 0.975) * 100,
    .by = c(t, path, d0)
  ) |>
  mutate(d0 = factor(paste0(d0, " ms"), levels = paste0(d0_vals, " ms")))

p_traj <- ggplot(df_plot, aes(x = t, y = mid, color = path, fill = path)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .15, colour = NA) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~d0) +
  scale_color_manual(name = "Trajectory", values = c("F2 first" = "#C0392B", "VOT first" = "#16807A", "Simultaneous" = "orange")) +
  scale_fill_manual(name = "Trajectory", values = c("F2 first" = "#C0392B", "VOT first" = "#16807A", "Simultaneous" = "orange")) +
  labs(title = "Ideal-Listener Accuracy Across Change Trajectories", x = "Degree of Change", y = "Accuracy (%)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", legend.box = "vertical", legend.key.width = unit(1.5, "cm"))

if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("output/figures/FigureA3_Trajectories.png", p_traj, width = 7.5, height = 5.5, dpi = 300)
message("Ideal Observer simulation completed; Figure A3 saved.")
