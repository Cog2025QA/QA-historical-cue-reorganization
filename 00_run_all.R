# ==============================================================================
# Master Execution Script
# Reorganization of Voicing and Emphasis in Qatari Arabic
# ==============================================================================

message("Step 1: Generating synthetic phonetic tokens across historical states...")
source("scripts/01_data_generation.R")

message("Step 2: Fitting Bayesian logistic regression models via brms/Stan...")
source("scripts/02_fit_bayesian_models.R")

message("Step 3: Extracting R-hat convergence diagnostics and cue dominance (Delta)...")
source("scripts/03_diagnostics_and_tables.R")

message("Step 4: Generating MCMC trace plots and figures...")
source("scripts/04_visualizations.R")

message("Pipeline completed successfully! Figures and tables saved in /output.")
