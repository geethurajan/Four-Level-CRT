################################################################################
# rerun_with_seed2026.R
# Reruns Table 1 and Tables S1-S15 with the fixed seed 2026, as used for the
# comparison of original and rerun tables in the response letter.
# The table scripts in code/ are the same as those run by main.R; only the seed
# is added here. The seed is set again before each table, so each table can
# also be rerun on its own with the same result.
#
# Run from the folder that contains this file, on Linux or macOS with more than
# one core (as for the values in the response letter: 8 cores):
#     NSLOTS=8 Rscript rerun_with_seed2026.R
# With one core (e.g. on Windows) the random numbers are used in a different
# order, so the values differ slightly (by Monte Carlo error).
#
# Results: results_seed2026/table1.csv, tableS1.csv ... tableS15.csv
################################################################################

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

code_dir <- normalizePath("code")
dir.create("results_seed2026", showWarnings = FALSE)
old_wd <- setwd("results_seed2026")   # the scripts write to results/ in the working directory

for (s in tables) {
  cat("Running", s, "\n")
  t0 <- Sys.time()
  RNGkind("L'Ecuyer-CMRG")   # random number generator that works in parallel
  set.seed(2026)
  invisible(capture.output(source(file.path(code_dir, s), local = new.env())))
  cat("   done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

# move the CSV files from results_seed2026/results/ to results_seed2026/
for (f in list.files("results", full.names = TRUE)) file.rename(f, basename(f))
unlink("results", recursive = TRUE)
setwd(old_wd)

cat("\nAll results are in the results_seed2026/ folder.\n")
