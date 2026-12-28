# ==============================================================================
# run_all.R
# Master Execution Pipeline for Qatari Arabic Diachronic Simulation
# ==============================================================================

cat("\n>>> Step 1/6: Generating synthetic phonetic tokens...\n")
source("scripts/01_data_generation.R")

cat("\n>>> Step 2/6: Fitting Bayesian logistic regression models via brms...\n")
source("scripts/02_fit_bayesian_models.R")

cat("\n>>> Step 3/6: Computing posterior classification accuracy (Figure 3)...\n")
source("scripts/03_classification_accuracy.R")

cat("\n>>> Step 4/6: Computing LOOIC, convergence tables, and cue weights (Figure A1)...\n")
source("scripts/04_diagnostics_and_tables.R")

cat("\n>>> Step 5/6: Testing causal pathways & dominance shifts (Figure A2)...\n")
source("scripts/05_hypothesis_testing.R")

cat("\n>>> Step 6/6: Running Ideal Observer trajectory simulations (Figure A3)...\n")
source("scripts/06_ideal_observer_sim.R")

cat("\n==============================================================================\n")
cat("Pipeline finished successfully! Output saved in /output/tables and /output/figures.\n")
cat("==============================================================================\n")
