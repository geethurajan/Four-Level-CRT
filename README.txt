This folder contains the R code to reproduce all tables and figures in the
article "Design and Power Considerations for Four-Level Cluster Randomized
Trials with Continuous Outcomes and Covariates" by Geethu Rajan, Priyanka
Majumder and Samiran Ghosh (Biometrical Journal, manuscript bimj.202600017)
and its Supporting Information.
All results come from closed-form formulas and Monte Carlo simulation; no real
data are used.


I. HOW TO RUN

Set the working directory to this folder and run

    Rscript main.R

main.R runs every script in code/ and creates the folder results/. Each
figure script saves its figure to results/ as a PDF (one page per panel).
Each table script runs all designs of its table and saves the full table, in
the same layout as in the manuscript, to results/ as a CSV file.


II. MAIN FILES (code/)

figure1_..._level4_vs_level1.R = Figure 1 (relative efficiency, level 4 vs 1)
figure2_..._level2_vs_level1.R = Figure 2 (level 2 vs 1)
figure3_..._level3_vs_level1.R = Figure 3 (level 3 vs 1)
figure4_..._R42_R32_R43.R      = Figure 4 (a)-(c)
table1_power_randomization_level4.R          = Table 1
tableS1_type1_error_randomization_level4.R   = Table S1
tableS2/S3/S4_type1_error_randomization_level3/2/1.R = Tables S2, S3, S4
tableS5/S6/S7_power_randomization_level3/2/1.R       = Tables S5, S6, S7
tableS8/S9/S10/S11_type1_error_covariate.R           = Tables S8-S11
tableS12/S13/S14/S15_HTE_power_randomization_level4/3/2/1.R = Tables S12-S15
section8_ATE_vs_HTE_sample_size.R = sample sizes in Section 8

The level in a file name is the level at which the script randomizes.
Output files: results/figure1.pdf ... figure4.pdf, results/table1.csv,
results/tableS1.csv ... tableS15.csv, results/section8_ATE_vs_HTE_sample_size.csv.
In the CSV files, phi = theoretical power, phi_hat = empirical power, and
failed_fits = number of simulated data sets for which lme() failed to fit.
Such a data set is skipped, and the empirical power or Type I error is
computed from the remaining data sets (usually failed_fits = 0).


III. RANDOM SEED AND MONTE CARLO ERROR

No random seed was fixed in the simulations, so repeating them gives slightly
different empirical power and Type I error values. Sample sizes, total sample
sizes and theoretical power match the paper exactly. Empirical power and
Type I error in Table 1 and Tables S1-S15 (1000 replicates) can differ from
the published values by Monte Carlo error (one standard error: about 0.013 at
power 0.8, 0.007 at Type I error 0.05).


IV. SOFTWARE, HARDWARE AND RUNTIME

R 4.4.1, nlme 3.1-164. Only package needed: nlme (included with R).
The table scripts run their designs in parallel with parallel::mclapply on
the number of cores given by the environment variable NSLOTS (default 1),
e.g.  NSLOTS=8 Rscript main.R  . On Windows they run on one core.
Runtime: main.R takes about 6-9 hours with 8 cores (about 2-3 days on one
core); the figure scripts take seconds, each table script from about 15
minutes to 2 hours with 8 cores.


V. RERUN WITH A FIXED SEED

rerun_with_seed2026.R reruns Table 1 and Tables S1-S15 with set.seed(2026)
(random number generator "L'Ecuyer-CMRG"), as used for the rerun tables
in the response letter. The seed is set again before each table. Results
are saved to results_seed2026/. The values in the response letter were
obtained with R 4.4.0 and nlme 3.1-164 on Linux with 8 cores:

    NSLOTS=8 Rscript rerun_with_seed2026.R

To get exactly the same values, run it on Linux or macOS with more than one
core. With one core (e.g. on Windows) the values differ slightly, by Monte
Carlo error.
