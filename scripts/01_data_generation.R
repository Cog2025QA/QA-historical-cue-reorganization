# =========================================================================
# 01_data_generation.R
# Generate base synthetic tokens and construct 4 historical states
# =========================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(brms)
library(tidybayes)
library(loo)
library(ggh4x)
library(bayesplot)
library(purrr)
library(furrr)

set.seed(42)

# Balanced target N per category based on original speaker counts (Total = 300/cat)
n_k21 <- 55   # 8 / 44 speakers (~18.2%)
n_k22 <- 68   # 10 / 44 speakers (~22.7%)
n_k23 <- 109  # 16 / 44 speakers (~36.4%)
n_k25 <- 68   # 10 / 44 speakers (~22.7%)

study_specs <- tribble(
  ~study, ~category,  ~n,    ~vot_m, ~vot_sd, ~f2_m,  ~f2_sd,
  "K21",  "plain",    n_k21, 51.2,   17.4,    1748.5, 230.7,
  "K21",  "emphatic", n_k21, 13.9,    3.7,    1330.8, 127.4,
  "K22",  "plain",    n_k22, 60.5,   16.6,    1284.3, 156.2,
  "K22",  "emphatic", n_k22, 21.2,    7.7,    1061.4, 156.4,
  "K23",  "plain",    n_k23, 55.0,   17.8,    1527.6, 358.1,
  "K23",  "emphatic", n_k23, 15.3,    7.1,    1342.9, 406.8,
  "K25",  "plain",    n_k25, 56.0,   20.3,    1229.8, 163.7,
  "K25",  "emphatic", n_k25, 17.4,    7.5,    1108.1, 118.8
)

# Expand to token-level template with shared standard normal draws (z_vot, z_f2)
base_tokens <- study_specs %>%
  uncount(n) %>%
  mutate(
    z_vot = rnorm(n()),
    z_f2  = rnorm(n())
  )

# Lognormal VOT helper (strictly positive, matches exact mean & SD)
r_vot_lnorm <- function(z, m, sd) {
  sl <- sqrt(log1p((sd / m)^2))
  exp(log(m) - sl^2 / 2 + sl * z)
}

# Truncated normal transformer for F2 (enforces physiological lower bound)
trunc_z <- function(z, m, sd, lower = 500) {
  p0 <- pnorm(lower, m, sd)
  # Guard against numerical precision limits at extreme p0
  p0 <- pmin(pmax(p0, 0), 1 - 1e-12)
  qnorm(p0 + pnorm(z) * (1 - p0))
}

# Shift parameters
shift_f2  <- 450   # Undo vowel backing (adds F2 to plain)
shift_vot <- -35   # Undo aspiration (reduces plain VOT mean)

build_state <- function(f2_shift = 0, vot_shift = 0) {
  base_tokens %>%
    mutate(
      m_vot    = ifelse(category == "plain", vot_m + vot_shift, vot_m),
      sd_vot   = ifelse(category == "plain", vot_sd * (m_vot / vot_m), vot_sd),
      m_f2     = ifelse(category == "plain", f2_m  + f2_shift,  f2_m),
      vot      = r_vot_lnorm(z_vot, m_vot, sd_vot),
      # Apply truncated z-score to enforce F2 >= 400 Hz
      f2       = m_f2 + f2_sd * trunc_z(z_f2, m_f2, f2_sd, lower = 500),
      category = factor(category, levels = c("plain", "emphatic")),
      study    = factor(study)
    ) %>%
    dplyr::select(category, vot, f2, study)
}

# Construct the four historical states
states <- list(
  df_proto  = build_state(f2_shift = shift_f2, vot_shift = shift_vot), # State 1: Proto
  df_crisis = build_state(f2_shift = 0,        vot_shift = shift_vot), # State 2A: F2 First
  df_hyper  = build_state(f2_shift = shift_f2, vot_shift = 0),         # State 2B: VOT First
  df_modern = build_state(f2_shift = 0,        vot_shift = 0)          # State 3: Modern
)

if (!dir.exists("data")) dir.create("data")
saveRDS(states, "data/simulated_states.rds")
saveRDS(study_specs, "data/study_specs.rds")
message("Saved 4 simulated historical states to data/simulated_states.rds")
