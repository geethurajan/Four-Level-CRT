################################################################################
# main.R
# Reproduces all figures and tables of
# "Design and Power Considerations for Four-Level Cluster Randomized Trials
#  with Continuous Outcomes and Covariates" (Biometrical Journal, bimj.202600017)
# and its Supporting Information.
#
# Run from the folder that contains this file, on Linux or macOS, e.g. with
# 8 cores (as for the values in the manuscript):
#     NSLOTS=8 Rscript main.R
#
# All figures (PDF) and tables (CSV) are saved to results/.
# The figure scripts and the Section 8 script use closed-form formulas only.
# The table scripts are Monte Carlo simulations; the seed 2026 (random number
# generator "L'Ecuyer-CMRG") is set before each table, so each table can also
# be rerun on its own with the same result.
# The table scripts run their designs in parallel on the number of cores given
# by the environment variable NSLOTS (default 1). To get exactly the values in
# the manuscript, use more than one core: with one core (e.g. on Windows) the
# random numbers are used in a different order, so the values differ slightly
# (by Monte Carlo error).
################################################################################

dir.create("results", showWarnings = FALSE)

# Figures and Section 8 (closed-form formulas, no random numbers)
formula_scripts <- c(
  "figure1_relative_efficiency_level4_vs_level1.R",
  "figure2_relative_efficiency_level2_vs_level1.R",
  "figure3_relative_efficiency_level3_vs_level1.R",
  "figure4_relative_efficiency_R42_R32_R43.R",
  "section8_ATE_vs_HTE_sample_size.R"
)

# Tables (Monte Carlo simulation, 1000 data sets per design)
tables <- c(
  "table1_power_randomization_level4.R",
  "tableS1_type1_error_randomization_level4.R",
  "tableS2_type1_error_randomization_level3.R",
  "tableS3_type1_error_randomization_level2.R",
  "tableS4_type1_error_randomization_level1.R",
  "tableS5_power_randomization_level3.R",
  "tableS6_power_randomization_level2.R",
  "tableS7_power_randomization_level1.R",
  "tableS8_type1_error_covariate.R",
  "tableS9_type1_error_covariate.R",
  "tableS10_type1_error_covariate.R",
  "tableS11_type1_error_covariate.R",
  "tableS12_HTE_power_randomization_level4.R",
  "tableS13_HTE_power_randomization_level3.R",
  "tableS14_HTE_power_randomization_level2.R",
  "tableS15_HTE_power_randomization_level1.R"
)

run_script <- function(s) {
  cat("Running", s, "\n")
  t0 <- Sys.time()
  invisible(capture.output(source(file.path("code", s), local = new.env())))
  cat("   done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

for (s in formula_scripts) run_script(s)

for (s in tables) {
  RNGkind("L'Ecuyer-CMRG")   # random number generator that works in parallel
  set.seed(2026)             # fixed seed, set again before each table
  run_script(s)
}

cat("\nAll figures and tables are in the results/ folder.\n")
