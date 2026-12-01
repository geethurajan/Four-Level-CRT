################################################################################
# main.R
# Reproduces all figures and tables of
# "Design and Power Considerations for Four-Level Cluster Randomized Trials
#  with Continuous Outcomes and Covariates" (Biometrical Journal, bimj.202600017)
#
# Run from the folder that contains this file:
#     Rscript main.R
#
# Each script in code/ saves its figure (PDF) or full table (CSV) to results/.
# No random seed is set (see README.txt).
# The table scripts run their designs in parallel on the number of cores given
# by the environment variable NSLOTS (default 1), e.g. NSLOTS=8 Rscript main.R
################################################################################

dir.create("results", showWarnings = FALSE)

scripts <- c(
  "figure1_relative_efficiency_level4_vs_level1.R",
  "figure2_relative_efficiency_level2_vs_level1.R",
  "figure3_relative_efficiency_level3_vs_level1.R",
  "figure4_relative_efficiency_R42_R32_R43.R",
  "section8_ATE_vs_HTE_sample_size.R",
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

for (s in scripts) {
  cat("Running", s, "\n")
  t0 <- Sys.time()
  invisible(capture.output(source(file.path("code", s), local = new.env())))
  cat("   done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

cat("\nAll results are in the results/ folder.\n")
