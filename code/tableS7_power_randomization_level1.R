# ============================================================================
# Produces: Table S7 (sample size, theoretical and empirical power), all rows.
# Runs every design of Table S7 and saves the full table to results/tableS7.csv.
# The calculation for one design is the function run_row() below (unchanged
# simulation code, except that a data set for which lme() fails is skipped
# and counted). The seed is set in main.R (see README.txt).
# Run via main.R, or on its own from the package folder.
# ============================================================================
library(nlme)
library(parallel)
cores <- as.integer(Sys.getenv("NSLOTS", "1"))  # number of cores used
dir.create("results", showWarnings = FALSE)

# Simulation for one design of Table S7
run_row <- function(N2, N3, N1T, N1C, Delta) {
  alpha <- 0.05
  beta <- 0.2
  N1 <-N1T+N1C
  r<-N1C/N1T 
  rho1 <- 0.4
  rho2 <- 0.1
  rho3 <- 0.05
  sigma <- 1
  beta0 <- 0
  zi <- Delta * sigma
  Z_sum <-(qnorm(0.975, 0, 1) + qnorm(0.8, 0, 1))^2

  complex_part1 <-(1-rho1)

  denominator <- (r / (r + 1)) * Delta^2 * N3* N2 * N1T


  N4 <- ceiling((Z_sum * complex_part1) / denominator)

  print(paste("N4 is =",N4))

  psi_2 <- complex_part1  / (N4 * N3 * N2 * N1T)


  # Theoretical power formula
  th_power <-pnorm((Delta / sqrt(psi_2)) * sqrt(r) / sqrt(r + 1) -qnorm(0.975, 0, 1) )

  print(paste("theoretical power is =",th_power))

  sigma_4_sq <- sigma^2 * rho3
  sigma_3_sq <- sigma^2 * (rho2 - rho3)
  sigma_2_sq <- sigma^2 * (rho1 - rho2)
  sigma_e_sq <- sigma^2 - (sigma_2_sq + sigma_3_sq + sigma_4_sq)


  count_Z=0
  n_failed <- 0  # number of data sets where lme() failed

  itr=1000
  for (it in 1:itr)
  {  
    a<- c(rep(0, N1C), rep(1, N1T))
    X<-sample(a,size=N1,replace = FALSE)
    Xl<-rep(X, times=N4*N3*N2)

    ui <- rnorm(N4, mean = 0, sd = sqrt(sigma_4_sq))
    uj_i <- rnorm(N4 * N3, mean = 0, sd = sqrt(sigma_3_sq))
    uk_ij <- rnorm(N4 * N3 * N2, mean = 0, sd = sqrt(sigma_2_sq))
    e_ijkl <- rnorm(N4 * N3 * N2 * N1, mean = 0, sd = sqrt(sigma_e_sq))

    u_i=rep(ui,each=N3*N2*N1)

    u_ji=rep(uj_i,each=N2*N1)

    u_kij=rep(uk_ij,each=N1)
    treat=rep(Xl,each=1)

    y<- beta0 +zi * treat +u_i+u_ji+u_kij+e_ijkl

    hospital<-rep(c(1:(N4)),each=N3*N2*N1)
    clinics<-rep(rep(c(1:N3),each=N2*N1),times=N4)
    physician<-rep(rep(c(1:N2),each=N1),times=N4*N3)
    patient<-rep(rep(c(1:N1),each=1),times=N4*N3*N2)
    treat=rep(Xl,each=1)

    data<-cbind(y,hospital,clinics,physician,patient,treat)
    data<-data.frame(data)
    colnames(data)<-c("y","hospital","clinics","physician","patient","treat")
    rownames(data)<-NULL
    #View(data)

    library(nlme)
    ctrl <- lmeControl(opt='optim');
    model1 <- tryCatch(lme(y ~treat,random= list( hospital=~1, clinics=~1, physician=~1,patient=~1), data=data, method= "REML",control=ctrl),
                       error = function(e) NULL)
    if (is.null(model1)) { n_failed <- n_failed + 1; next }  # skip a failed fit
    summary(model1)
    bb=coef(summary(model1))

    zts<- bb[2, 4]
    pval= 2*(1-pnorm(abs(zts), mean = 0, sd = 1, lower.tail = TRUE, log.p = FALSE))

    if(pval< alpha)
    {
      count_Z= count_Z+1
    }  
  }

  pow_Z= formatC(count_Z/(itr - n_failed), digits = 5, format = "f") # Empirical power for Z test
  pow_Z
  list(N = N4, phi = th_power, phi_hat = as.numeric(pow_Z), failed = n_failed)
}

# All designs of Table S7 (as in the manuscript)
designs <- data.frame(
  N2 = c(5, 5, 5, 5, 5, 5, 5, 5, 5, 8, 8, 8, 8, 8, 8, 8, 8, 8),
  N3 = c(2, 2, 2, 4, 4, 4, 6, 6, 6, 2, 2, 2, 4, 4, 4, 6, 6, 6),
  N1T = c(4, 6, 5, 5, 8, 3, 4, 3, 2, 4, 3, 2, 5, 3, 4, 3, 2, 4),
  N1C = c(3, 5, 4, 1, 3, 1, 2, 2, 2, 2, 1, 2, 1, 1, 1, 2, 1, 1)
)
runs <- designs[rep(seq_len(nrow(designs)), each = 2), ]
runs$Delta <- rep(c(0.4, 0.6), times = nrow(designs))
rownames(runs) <- NULL

# Run all designs (in parallel if NSLOTS > 1)
res <- mclapply(seq_len(nrow(runs)), function(i) do.call(run_row, as.list(runs[i, ])),
                mc.cores = cores, mc.preschedule = FALSE)
failed <- sapply(res, inherits, "try-error")
if (any(failed)) stop("run_row failed for rows: ", paste(which(failed), collapse = ", "), "\n",
                     paste(unique(sapply(res[failed], as.character)), collapse = "\n"))
runs$N <- sapply(res, `[[`, "N")
runs$failed <- sapply(res, `[[`, "failed")
runs$n <- with(runs, (N1T+N1C)*N2*N3*N)
runs$phi <- round(sapply(res, `[[`, "phi"), 3)
runs$phi_hat <- round(sapply(res, `[[`, "phi_hat"), 3)

# Same layout as in the manuscript: design, then Delta = 0.4 and Delta = 0.6
keep <- c("N", "n", "phi", "phi_hat", "failed")
d4 <- runs[runs$Delta == 0.4, keep]; d6 <- runs[runs$Delta == 0.6, keep]
names(d4) <- paste0(c("N4", "n", "phi", "phi_hat", "failed_fits"), "_Delta0.4")
names(d6) <- paste0(c("N4", "n", "phi", "phi_hat", "failed_fits"), "_Delta0.6")
tab <- cbind(designs, d4, d6)
rownames(tab) <- NULL
write.csv(tab, file.path("results", "tableS7.csv"), row.names = FALSE)
cat("Saved results/tableS7.csv\n")
