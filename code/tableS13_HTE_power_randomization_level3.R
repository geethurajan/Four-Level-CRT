# ============================================================================
# Produces: Table S13 (sample size, theoretical and empirical power for the HTE), all rows.
# Runs every design of Table S13 and saves the full table to results/tableS13.csv.
# The calculation for one design is the function run_row() below (unchanged
# simulation code, except that a data set for which lme() fails is skipped
# and counted). The seed is set in main.R (see README.txt).
# Run via main.R, or on its own from the package folder.
# ============================================================================
library(nlme)
library(parallel)
cores <- as.integer(Sys.getenv("NSLOTS", "1"))  # number of cores used
dir.create("results", showWarnings = FALSE)

# Simulation for one design of Table S13
run_row <- function(N1, N2, N3, rho1, rho2, rho3, alpha1, alpha2, alpha3) {
  alpha <- 0.05
  beta <- 0.2

  sigma <- 1
  sigma_w <-1
  beta0 <- 1
  zi<-0.2
  delta<-0.3
  Xbar<-0.5
  muw <-1
  Delta <- 0.1
  tau <- Delta * sigma

  Z_sum <-(qnorm(0.975, 0, 1) + qnorm(0.8, 0, 1))^2

  lamda1 <-1-rho1

  lamda2 <-1+(N1-1)*rho1-N1*rho2

  lamda3 <-1+(N1-1)*rho1+N1*(N2-1)*rho2-N1*N2*rho3

  lamda4 <-1+(N1-1)*rho1+N1*(N2-1)*rho2+N1*N2*(N3-1)*rho3

  l1 <-1-alpha1

  l2 <-1+(N1-1)*alpha1-N1*alpha2

  l3 <-1+(N1-1)*alpha1+N1*(N2-1)*alpha2-N1*N2*alpha3

  l4 <-1+(N1-1)*alpha1+N1*(N2-1)*alpha2+N1*N2*(N3-1)*alpha3

  psi_1<- (lamda1*lamda2*lamda3*lamda4)/(N2*N1*lamda2*lamda3*lamda4-N2*lamda3*lamda4*(lamda2-lamda1)*(l2+N1*alpha2)-lamda1*lamda4*(lamda3-lamda2)*(l3+N1*N2*alpha3))


  N4 <- ceiling((Z_sum * psi_1) / (Delta^2*N3*Xbar*(1-Xbar)*sigma_w^2))

  print(paste("N4 is =",N4))




  psi_2 <- psi_1 / (N3*N4*Xbar*(1-Xbar)*sigma_w^2)


  # Theoretical power formula

  th_power <-pnorm((Delta / sqrt(psi_2)) -qnorm(0.975, 0, 1) )

  print(paste("theoretical power is =",th_power))




  sigma_4_sq <- sigma^2 * rho3
  sigma_3_sq <- sigma^2 * (rho2 - rho3)
  sigma_2_sq <- sigma^2 * (rho1 - rho2)
  sigma_e_sq <- sigma^2 - (sigma_2_sq + sigma_3_sq + sigma_4_sq)




  # Variance components for W

  sigma_4W_sq <- sigma_w^2 * alpha3
  sigma_3W_sq <- sigma_w^2 * (alpha2 - alpha3)
  sigma_2W_sq <- sigma_w^2 * (alpha1 - alpha2)
  sigma_eW_sq <- sigma_w^2 - (sigma_2W_sq + sigma_3W_sq + sigma_4W_sq)


  count_Z=0
  n_failed <- 0  # number of data sets where lme() failed


  itr=1000
  for (it in 1:itr)
  {  
    a<- c(rep(0, N3/2), rep(1, N3/2))
    X<-sample(a,size=N3,replace = FALSE)
    Xj<-rep(X,times=N4)
    ui <- rnorm(N4, mean = 0, sd = sqrt(sigma_4_sq))
    uj_i <- rnorm(N4 * N3, mean = 0, sd = sqrt(sigma_3_sq))
    uk_ij <- rnorm(N4 * N3 * N2, mean = 0, sd = sqrt(sigma_2_sq))
    e_ijkl <- rnorm(N4 * N3 * N2 * N1, mean = 0, sd = sqrt(sigma_e_sq))

    # Initialize Yijkl vector
    u_i=rep(ui,each=N3*N2*N1)

    u_ji=rep(uj_i,each=N2*N1)

    u_kij=rep(uk_ij,each=N1)
    treat=rep(Xj,each=N2*N1)




    ai <- rnorm(N4, mean = 0, sd = sqrt(sigma_4W_sq))
    bj_i <- rnorm(N4 * N3, mean = 0, sd = sqrt(sigma_3W_sq))
    ck_ij <- rnorm(N4 * N3 * N2, mean = 0, sd = sqrt(sigma_2W_sq))
    d_ijkl <- rnorm(N4 * N3 * N2 * N1, mean = 0, sd = sqrt(sigma_eW_sq))


    a_i=rep(ai,each=N3*N2*N1)

    b_ji=rep(bj_i,each=N2*N1)

    c_kij=rep(ck_ij,each=N1)

    w_ijkl <- muw+a_i+b_ji+c_kij+ d_ijkl



    y<- beta0 +zi * treat +delta*w_ijkl+tau*treat*w_ijkl+ u_i+u_ji+u_kij+e_ijkl



    hospital<-rep(c(1:(N4)),each=N3*N2*N1)
    clinics<-rep(rep(c(1:N3),each=N2*N1),times=N4)
    physician<-rep(rep(c(1:N2),each=N1),times=N4*N3)
    patient<-rep(rep(c(1:N1),each=1),times=N4*N3*N2)
    w= w_ijkl
    treat=rep(Xj,each=N2*N1)

    data<-cbind(y,hospital,clinics,physician,patient,treat,w)
    data<-data.frame(data)
    colnames(data)<-c("y","hospital","clinics","physician","patient","treat","w")
    rownames(data)<-NULL
    #View(data)

    library(nlme)
    ctrl <- lmeControl(opt='optim');
    model1 <- tryCatch(lme(y ~   treat + w + treat:w , random= list( hospital=~1, clinics=~1, physician=~1,patient=~1), data=data, method= "REML",control=ctrl),
                       error = function(e) NULL)
    if (is.null(model1)) { n_failed <- n_failed + 1; next }  # skip a failed fit
    summary(model1)
    bb=coef(summary(model1))

    zts<- bb[4, 4]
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

# All designs of Table S13 (as in the manuscript)
designs <- data.frame(
  N1 = c(7, 7),
  N2 = c(8, 8),
  N3 = c(4, 8)
)
icc <- data.frame(
  rho1 = c(0.4, 0.4, 0.4, 0.35, 0.35, 0.35),
  rho2 = c(0.1, 0.1, 0.1, 0.05, 0.05, 0.05),
  rho3 = c(0.05, 0.05, 0.05, 0.01, 0.01, 0.01),
  alpha1 = c(0.5, 0.3, 0.2, 0.5, 0.3, 0.2),
  alpha2 = c(0.3, 0.15, 0.1, 0.3, 0.15, 0.1),
  alpha3 = c(0.1, 0.05, 0.01, 0.1, 0.05, 0.01)
)
runs <- cbind(designs[rep(seq_len(nrow(designs)), each = nrow(icc)), ],
              icc[rep(seq_len(nrow(icc)), times = nrow(designs)), ])
rownames(runs) <- NULL

# Run all designs (in parallel if NSLOTS > 1)
res <- mclapply(seq_len(nrow(runs)), function(i) do.call(run_row, as.list(runs[i, ])),
                mc.cores = cores, mc.preschedule = FALSE)
failed <- sapply(res, inherits, "try-error")
if (any(failed)) stop("run_row failed for rows: ", paste(which(failed), collapse = ", "), "\n",
                     paste(unique(sapply(res[failed], as.character)), collapse = "\n"))
runs$N <- sapply(res, `[[`, "N")
runs$failed <- sapply(res, `[[`, "failed")
runs$n <- with(runs, N1*N2*N3*N)
runs$phi <- round(sapply(res, `[[`, "phi"), 3)
runs$phi_hat <- round(sapply(res, `[[`, "phi_hat"), 3)

# Same layout as in the manuscript
tab <- data.frame(runs[, c("N1", "N2", "N3", "rho1", "rho2", "rho3", "alpha1", "alpha2", "alpha3")],
                  N4 = runs$N, n = runs$n, phi = runs$phi, phi_hat = runs$phi_hat,
                  failed_fits = runs$failed)
rownames(tab) <- NULL
write.csv(tab, file.path("results", "tableS13.csv"), row.names = FALSE)
cat("Saved results/tableS13.csv\n")
