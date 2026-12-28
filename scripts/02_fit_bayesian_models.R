# =========================================================================
# 02_fit_bayesian_models.R
# Fit brms logistic regression models for all 4 states
# =========================================================================

library(dplyr)
library(brms)

states <- readRDS("data/simulated_states.rds")

# Prepare standardized data (1 = plain, 0 = emphatic)
prepare_bayes_data <- function(df) {
  df %>%
    mutate(
      is_emphatic = ifelse(category == "emphatic", 0, 1),
      vot_scaled  = as.numeric(scale(vot)),
      f2_scaled   = as.numeric(scale(f2))
    )
}

df_proto_b  <- prepare_bayes_data(states$df_proto)
df_crisis_b <- prepare_bayes_data(states$df_crisis)
df_hyper_b  <- prepare_bayes_data(states$df_hyper)
df_modern_b <- prepare_bayes_data(states$df_modern)

bpriors <- c(
  prior(normal(0, 2), class = "b"),
  prior(normal(0, 1), class = "Intercept")
)

mcmc_iter  <- 2000
mcmc_warm  <- 1000
mcmc_cores <- min(4, parallel::detectCores())

cat("\nCompiling and sampling Bayesian models via brms...\n")

fit_brm_state <- function(df) {
  brm(
    formula = is_emphatic ~ vot_scaled + f2_scaled,
    data    = df,
    family  = bernoulli(link = "logit"),
    prior   = bpriors,
    iter    = mcmc_iter,
    warmup  = mcmc_warm,
    chains  = 4,
    cores   = mcmc_cores,
    seed    = 42,
    silent  = 2,
    refresh = 0
  )
}

fit_A <- fit_brm_state(df_proto_b)   # 1. Proto-Qatari
fit_D <- fit_brm_state(df_crisis_b)  # 2A. Path A
fit_B <- fit_brm_state(df_hyper_b)   # 2B. Path B
fit_C <- fit_brm_state(df_modern_b)  # 3. Modern Qatari

if (!dir.exists("output/models")) dir.create("output/models", recursive = TRUE)

saveRDS(fit_A, "output/models/fit_A.rds")
saveRDS(fit_D, "output/models/fit_D.rds")
saveRDS(fit_B, "output/models/fit_B.rds")
saveRDS(fit_C, "output/models/fit_C.rds")

message("All four Bayesian models successfully fitted and saved to output/models/.")