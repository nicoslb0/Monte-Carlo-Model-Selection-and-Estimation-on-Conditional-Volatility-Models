rm(list = ls())
set.seed(123)

################################
# Task 1: Simulation
################################

# Parameters
n <- 6000
mu0   <- 0.0078
phi   <- 0.0290
omega <- 0.13
alpha <- 0.03654
beta  <- 0.90

# Storage
y      <- numeric(n)
eps    <- numeric(n)
sigma2 <- numeric(n)
z      <- rnorm(n)

# Initial values
y[1]      <- mu0 / (1 - phi)
sigma2[1] <- omega / (1 - alpha - beta)
eps[1]    <- sqrt(sigma2[1]) * z[1]
y[1]      <- mu0 + phi * y[1] + eps[1]

# Simulation
for (t in 2:n) {
  sigma2[t] <- omega + alpha * eps[t - 1]^2 + beta * sigma2[t - 1]
  eps[t]    <- sqrt(sigma2[t]) * z[t]
  y[t]      <- mu0 + phi * y[t - 1] + eps[t]
}

# Plots
par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
plot(y, type = "l", main = expression("Simulated " * y[t] * " Series"),
     xlab = "Time", ylab = expression(y[t]))
plot(sigma2, type = "l", main = expression("Simulated " * sigma[t]^2 * " Series"),
     xlab = "Time", ylab = expression(sigma[t]^2))
par(mfrow = c(1, 1))

################################
# Task 2: MLE AR(1)-GARCH(1,1)
################################

y_data      <- as.numeric(y)
sigma2_true <- as.numeric(sigma2)

true_par <- c(
  mu    = 0.0078,
  phi   = 0.0290,
  omega = 0.13,
  alpha = 0.03654,
  beta  = 0.90
)

unpack_par <- function(theta) {
  ea <- exp(theta[4])
  eb <- exp(theta[5])
  d  <- 1 + ea + eb
  
  c(
    mu    = theta[1],
    phi   = tanh(theta[2]),
    omega = exp(theta[3]),
    alpha = ea / d,
    beta  = eb / d
  )
}

filter_ar1_garch11 <- function(y, par) {
  n <- length(y)
  eps    <- numeric(n)
  sigma2 <- numeric(n)
  
  sigma2[1] <- par["omega"] / (1 - par["alpha"] - par["beta"])
  sigma2[1] <- max(sigma2[1], 1e-8)
  eps[1]    <- y[1] - par["mu"] / (1 - par["phi"])
  
  for (t in 2:n) {
    sigma2[t] <- par["omega"] +
      par["alpha"] * eps[t - 1]^2 +
      par["beta"]  * sigma2[t - 1]
    sigma2[t] <- max(sigma2[t], 1e-8)
    eps[t]    <- y[t] - par["mu"] - par["phi"] * y[t - 1]
  }
  
  list(eps = eps, sigma2 = sigma2)
}

negloglik_ar1_garch11_norm <- function(theta, y) {
  par  <- unpack_par(theta)
  filt <- filter_ar1_garch11(y, par)
  eps    <- filt$eps
  sigma2 <- pmax(filt$sigma2, 1e-8)
  -sum(dnorm(eps, mean = 0, sd = sqrt(sigma2), log = TRUE))
}

n <- length(y_data)

# Starting values
ar_ols    <- lm(y_data[-1] ~ y_data[-n])
mu_start  <- unname(coef(ar_ols)[1])
phi_start <- unname(coef(ar_ols)[2])

if (!is.finite(mu_start))  mu_start  <- mean(y_data)
if (!is.finite(phi_start)) phi_start <- 0.05
phi_start <- max(min(phi_start, 0.95), -0.95)

eps_start <- residuals(ar_ols)
var_eps   <- var(eps_start, na.rm = TRUE)

alpha_start <- 0.05
beta_start  <- 0.90
omega_start <- max(var_eps * (1 - alpha_start - beta_start), 1e-6)

theta_start <- c(
  mu_start,
  atanh(phi_start),
  log(omega_start),
  log(alpha_start / (1 - alpha_start - beta_start)),
  log(beta_start  / (1 - alpha_start - beta_start))
)

opt <- optim(
  par     = theta_start,
  fn      = negloglik_ar1_garch11_norm,
  y       = y_data,
  method  = "BFGS",
  hessian = TRUE,
  control = list(maxit = 5000, reltol = 1e-12)
)

est_par      <- unpack_par(opt$par)
logLik_value <- -opt$value

# Covariance (transformed)
cov_transformed <- tryCatch(
  solve(opt$hessian),
  error = function(e) qr.solve(opt$hessian)
)

# Jacobian for delta method
J <- matrix(0, nrow = 5, ncol = 5)
rownames(J) <- names(est_par)
colnames(J) <- c("mu_t", "phi_t", "log_omega", "a", "b")

J["mu",    "mu_t"]      <- 1
J["phi",   "phi_t"]     <- 1 - est_par["phi"]^2
J["omega", "log_omega"] <- est_par["omega"]
J["alpha", "a"]         <- est_par["alpha"] * (1 - est_par["alpha"])
J["alpha", "b"]         <- -est_par["alpha"] * est_par["beta"]
J["beta",  "a"]         <- -est_par["alpha"] * est_par["beta"]
J["beta",  "b"]         <- est_par["beta"] * (1 - est_par["beta"])

cov_original <- J %*% cov_transformed %*% t(J)
std_errors   <- sqrt(pmax(diag(cov_original), 0))
names(std_errors) <- names(est_par)

z_stats  <- est_par / std_errors
p_values <- 2 * (1 - pnorm(abs(z_stats)))

results_table <- data.frame(
  True      = true_par,
  Estimate  = est_par,
  Std.Error = std_errors,
  Bias      = est_par - true_par,
  z.value   = z_stats,
  p.value   = p_values,
  row.names = names(true_par)
)

filt_hat    <- filter_ar1_garch11(y_data, est_par)
sigma2_hat  <- filt_hat$sigma2

sigma2_comparison <- c(
  Correlation = cor(sigma2_true, sigma2_hat),
  RMSE        = sqrt(mean((sigma2_true - sigma2_hat)^2)),
  MAE         = mean(abs(sigma2_true - sigma2_hat))
)

cat("\n========== MLE RESULTS: AR(1)-GARCH(1,1)-Normal ==========\n")
cat("Convergence code:", opt$convergence, "\n")
cat("Log-likelihood  :", round(logLik_value, 6), "\n\n")

# Safe rounding/printing
results_table_print <- results_table
num_cols_rt <- sapply(results_table_print, is.numeric)
results_table_print[num_cols_rt] <- lapply(results_table_print[num_cols_rt], round, 6)
print(results_table_print)

cat("\n========== SIGMA^2 COMPARISON ==========\n")
sigma2_comparison_print <- sigma2_comparison
sigma2_comparison_print[] <- round(sigma2_comparison_print, 6)
print(sigma2_comparison_print)

cat("\n========== DISCUSSION ==========\n")
cat("Οι MLE εκτιμήσεις πρέπει να είναι κοντά στις true τιμές λόγω μεγάλου δείγματος (n = 6000).\n")
cat("Μικρές αποκλίσεις είναι αναμενόμενες λόγω sample randomness και numerical optimization.\n")
cat("Η σύγκριση της estimated sigma2_t με την true sigma2_t γίνεται με correlation, RMSE, MAE και το overlay plot.\n")

# Plots for Task 2
par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
plot(
  y_data, type = "l",
  main = expression("Simulated " * y[t]),
  xlab = "Time", ylab = expression(y[t])
)
plot(
  sigma2_true, type = "l", lwd = 1.5,
  main = expression("True vs Estimated " * sigma[t]^2),
  xlab = "Time", ylab = expression(sigma[t]^2)
)
lines(sigma2_hat, lty = 2, lwd = 1.5)
legend(
  "topright",
  legend = c("True sigma^2", "Estimated sigma^2"),
  lty = c(1, 2), lwd = 1.5, bty = "n"
)
par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))

plot(
  sigma2_true, sigma2_hat,
  pch = 16, cex = 0.4,
  xlab = expression("True " * sigma[t]^2),
  ylab = expression("Estimated " * hat(sigma)[t]^2),
  main = expression(hat(sigma)[t]^2 * " vs True " * sigma[t]^2)
)
abline(0, 1, lty = 2, lwd = 2)

################################
# Task 3: 1-step VaR 99%
################################

alpha_conf <- 0.99
p_tail     <- 1 - alpha_conf      # 0.01
z_alpha    <- qnorm(p_tail)       # 1% left-tail quantile

Tn      <- length(y_data)
eps_T   <- filt_hat$eps[Tn]
sigma2_T <- filt_hat$sigma2[Tn]

mu_T1     <- est_par["mu"] + est_par["phi"] * y_data[Tn]
sigma2_T1 <- est_par["omega"] +
  est_par["alpha"] * eps_T^2 +
  est_par["beta"]  * sigma2_T
sigma_T1 <- sqrt(sigma2_T1)

VaR_return_99 <- mu_T1 + z_alpha * sigma_T1
VaR_loss_99   <- -(mu_T1 + z_alpha * sigma_T1)

cat("\n========== 1-STEP AHEAD VaR (99%) ==========\n")
cat("Forecasted conditional mean     :", round(mu_T1, 6), "\n")
cat("Forecasted conditional variance :", round(sigma2_T1, 6), "\n")
cat("Forecasted conditional sd       :", round(sigma_T1, 6), "\n")
cat("z_(0.01)                       :", round(z_alpha, 6), "\n")
cat("VaR return threshold (1%)      :", round(VaR_return_99, 6), "\n")
cat("VaR loss (99% confidence)      :", round(VaR_loss_99, 6), "\n\n")

################################
# Task 4: EGARCH & GJR-GARCH
################################

true_par_gjr <- c(
  mu    = 0.0078,
  phi   = 0.0290,
  omega = 0.13,
  alpha = 0.03654,
  gamma = 0.0000,
  beta  = 0.90
)

true_par_egarch_ref <- c(
  mu    = 0.0078,
  phi   = 0.0290,
  omega = NA,
  alpha = NA,
  gamma = 0.0000,
  beta  = NA
)

safe_solve <- function(M) {
  out <- tryCatch(solve(M), error = function(e) NULL)
  if (is.null(out)) {
    out <- tryCatch(qr.solve(M), error = function(e) NULL)
  }
  if (is.null(out)) stop("Δεν ήταν δυνατός ο υπολογισμός του inverse Hessian.")
  out
}

compare_sigma2 <- function(true_sigma2, est_sigma2) {
  c(
    Correlation = cor(true_sigma2, est_sigma2),
    RMSE        = sqrt(mean((true_sigma2 - est_sigma2)^2)),
    MAE         = mean(abs(true_sigma2 - est_sigma2))
  )
}

inv_logit <- function(x) 1 / (1 + exp(-x))

### EGARCH(1,1)

unpack_egarch <- function(theta) {
  c(
    mu    = theta[1],
    phi   = tanh(theta[2]),
    omega = theta[3],
    alpha = theta[4],
    gamma = theta[5],
    beta  = inv_logit(theta[6])
  )
}

filter_egarch11 <- function(y, par) {
  n      <- length(y)
  eps    <- numeric(n)
  sigma2 <- numeric(n)
  z      <- numeric(n)
  
  Ez_abs <- sqrt(2 / pi)
  beta   <- min(max(par["beta"], 1e-6), 0.999)
  
  log_sigma2_1 <- par["omega"] / (1 - beta)
  log_sigma2_1 <- max(min(log_sigma2_1, 50), -50)
  
  sigma2[1] <- exp(log_sigma2_1)
  sigma2[1] <- max(sigma2[1], 1e-8)
  
  eps[1] <- y[1] - par["mu"] / (1 - par["phi"])
  z[1]   <- eps[1] / sqrt(sigma2[1])
  
  for (t in 2:n) {
    log_sigma2_t <- par["omega"] +
      par["beta"] * log(sigma2[t - 1]) +
      par["alpha"] * (abs(z[t - 1]) - Ez_abs) +
      par["gamma"] * z[t - 1]
    log_sigma2_t <- max(min(log_sigma2_t, 50), -50)
    sigma2[t]    <- exp(log_sigma2_t)
    sigma2[t]    <- max(sigma2[t], 1e-8)
    
    eps[t] <- y[t] - par["mu"] - par["phi"] * y[t - 1]
    z[t]   <- eps[t] / sqrt(sigma2[t])
  }
  
  list(eps = eps, sigma2 = sigma2, z = z)
}

negloglik_egarch11_norm <- function(theta, y) {
  par  <- unpack_egarch(theta)
  filt <- filter_egarch11(y, par)
  eps    <- filt$eps
  sigma2 <- pmax(filt$sigma2, 1e-8)
  -sum(dnorm(eps, mean = 0, sd = sqrt(sigma2), log = TRUE))
}

### GJR-GARCH(1,1)

unpack_gjr <- function(theta) {
  ea <- exp(theta[4])
  eg <- exp(theta[5])
  eb <- exp(theta[6])
  d  <- 1 + ea + eg + eb
  
  c(
    mu    = theta[1],
    phi   = tanh(theta[2]),
    omega = exp(theta[3]),
    alpha = ea / d,
    gamma = eg / d,
    beta  = eb / d
  )
}

filter_gjr11 <- function(y, par) {
  n      <- length(y)
  eps    <- numeric(n)
  sigma2 <- numeric(n)
  
  denom <- 1 - par["alpha"] - 0.5 * par["gamma"] - par["beta"]
  denom <- max(denom, 1e-6)
  sigma2[1] <- par["omega"] / denom
  sigma2[1] <- max(sigma2[1], 1e-8)
  
  eps[1] <- y[1] - par["mu"] / (1 - par["phi"])
  
  for (t in 2:n) {
    Ineg <- as.numeric(eps[t - 1] < 0)
    sigma2[t] <- par["omega"] +
      par["alpha"] * eps[t - 1]^2 +
      par["gamma"] * Ineg * eps[t - 1]^2 +
      par["beta"]  * sigma2[t - 1]
    sigma2[t] <- max(sigma2[t], 1e-8)
    eps[t]    <- y[t] - par["mu"] - par["phi"] * y[t - 1]
  }
  
  list(eps = eps, sigma2 = sigma2)
}

negloglik_gjr11_norm <- function(theta, y) {
  par  <- unpack_gjr(theta)
  filt <- filter_gjr11(y, par)
  eps    <- filt$eps
  sigma2 <- pmax(filt$sigma2, 1e-8)
  -sum(dnorm(eps, mean = 0, sd = sqrt(sigma2), log = TRUE))
}

### Starting values

if (exists("est_par")) {
  mu0_garch    <- unname(est_par["mu"])
  phi0_garch   <- unname(est_par["phi"])
  omega0_garch <- unname(est_par["omega"])
  alpha0_garch <- unname(est_par["alpha"])
  beta0_garch  <- unname(est_par["beta"])
} else {
  ar_ols        <- lm(y_data[-1] ~ y_data[-n])
  mu0_garch     <- unname(coef(ar_ols)[1])
  phi0_garch    <- unname(coef(ar_ols)[2])
  eps0          <- residuals(ar_ols)
  v0            <- var(eps0, na.rm = TRUE)
  alpha0_garch  <- 0.05
  beta0_garch   <- 0.90
  omega0_garch  <- max(v0 * (1 - alpha0_garch - beta0_garch), 1e-6)
}
phi0_garch <- max(min(phi0_garch, 0.95), -0.95)

# EGARCH starts
beta0_eg  <- min(max(beta0_garch, 0.80), 0.98)
omega0_eg <- (1 - beta0_eg) * mean(log(pmax(sigma2_true, 1e-6)))
alpha0_eg <- 0.10
gamma0_eg <- 0.00

theta0_egarch <- c(
  mu0_garch,
  atanh(phi0_garch),
  omega0_eg,
  alpha0_eg,
  gamma0_eg,
  qlogis(beta0_eg)
)

# GJR starts
alpha0_gjr <- 0.03
gamma0_gjr <- 0.02
beta0_gjr  <- 0.88
omega0_gjr <- max(omega0_garch, 1e-6)

rest0 <- 1 - alpha0_gjr - gamma0_gjr - beta0_gjr
if (rest0 <= 0) {
  alpha0_gjr <- 0.03
  gamma0_gjr <- 0.02
  beta0_gjr  <- 0.85
  rest0      <- 1 - alpha0_gjr - gamma0_gjr - beta0_gjr
}

theta0_gjr <- c(
  mu0_garch,
  atanh(phi0_garch),
  log(omega0_gjr),
  log(alpha0_gjr / rest0),
  log(gamma0_gjr / rest0),
  log(beta0_gjr / rest0)
)

### Estimation

opt_egarch <- optim(
  par     = theta0_egarch,
  fn      = negloglik_egarch11_norm,
  y       = y_data,
  method  = "BFGS",
  hessian = TRUE,
  control = list(maxit = 5000, reltol = 1e-12)
)

opt_gjr <- optim(
  par     = theta0_gjr,
  fn      = negloglik_gjr11_norm,
  y       = y_data,
  method  = "BFGS",
  hessian = TRUE,
  control = list(maxit = 5000, reltol = 1e-12)
)

est_par_egarch <- unpack_egarch(opt_egarch$par)
est_par_gjr    <- unpack_gjr(opt_gjr$par)

logLik_egarch <- -opt_egarch$value
logLik_gjr    <- -opt_gjr$value

### Standard errors via Hessian

# EGARCH
cov_t_egarch <- safe_solve(opt_egarch$hessian)

J_egarch <- matrix(0, nrow = 6, ncol = 6)
rownames(J_egarch) <- names(est_par_egarch)
colnames(J_egarch) <- c("mu_t", "phi_t", "omega_t", "alpha_t", "gamma_t", "beta_t")

J_egarch["mu",    "mu_t"]    <- 1
J_egarch["phi",   "phi_t"]   <- 1 - est_par_egarch["phi"]^2
J_egarch["omega", "omega_t"] <- 1
J_egarch["alpha", "alpha_t"] <- 1
J_egarch["gamma", "gamma_t"] <- 1
J_egarch["beta",  "beta_t"]  <- est_par_egarch["beta"] * (1 - est_par_egarch["beta"])

cov_egarch <- J_egarch %*% cov_t_egarch %*% t(J_egarch)
se_egarch  <- sqrt(pmax(diag(cov_egarch), 0))
names(se_egarch) <- names(est_par_egarch)

z_egarch <- est_par_egarch / se_egarch
p_egarch <- 2 * (1 - pnorm(abs(z_egarch)))

# GJR
cov_t_gjr <- safe_solve(opt_gjr$hessian)

J_gjr <- matrix(0, nrow = 6, ncol = 6)
rownames(J_gjr) <- names(est_par_gjr)
colnames(J_gjr) <- c("mu_t", "phi_t", "log_omega", "a", "g", "b")

J_gjr["mu",    "mu_t"]      <- 1
J_gjr["phi",   "phi_t"]     <- 1 - est_par_gjr["phi"]^2
J_gjr["omega", "log_omega"] <- est_par_gjr["omega"]

J_gjr["alpha", "a"] <- est_par_gjr["alpha"] * (1 - est_par_gjr["alpha"])
J_gjr["alpha", "g"] <- -est_par_gjr["alpha"] * est_par_gjr["gamma"]
J_gjr["alpha", "b"] <- -est_par_gjr["alpha"] * est_par_gjr["beta"]

J_gjr["gamma", "a"] <- -est_par_gjr["alpha"] * est_par_gjr["gamma"]
J_gjr["gamma", "g"] <- est_par_gjr["gamma"] * (1 - est_par_gjr["gamma"])
J_gjr["gamma", "b"] <- -est_par_gjr["gamma"] * est_par_gjr["beta"]

J_gjr["beta", "a"] <- -est_par_gjr["alpha"] * est_par_gjr["beta"]
J_gjr["beta", "g"] <- -est_par_gjr["gamma"] * est_par_gjr["beta"]
J_gjr["beta", "b"] <- est_par_gjr["beta"] * (1 - est_par_gjr["beta"])

cov_gjr <- J_gjr %*% cov_t_gjr %*% t(J_gjr)
se_gjr  <- sqrt(pmax(diag(cov_gjr), 0))
names(se_gjr) <- names(est_par_gjr)

z_gjr <- est_par_gjr / se_gjr
p_gjr <- 2 * (1 - pnorm(abs(z_gjr)))

### Fitted variances

filt_egarch <- filter_egarch11(y_data, est_par_egarch)
filt_gjr    <- filter_gjr11(y_data, est_par_gjr)

sigma2_hat_egarch <- filt_egarch$sigma2
sigma2_hat_gjr    <- filt_gjr$sigma2

sigma2_cmp_egarch <- compare_sigma2(sigma2_true, sigma2_hat_egarch)
sigma2_cmp_gjr    <- compare_sigma2(sigma2_true, sigma2_hat_gjr)

### Tables

results_table_egarch <- data.frame(
  Reference  = true_par_egarch_ref,
  Estimate   = est_par_egarch,
  Std.Error  = se_egarch,
  Difference = est_par_egarch - true_par_egarch_ref,
  z.value    = z_egarch,
  p.value    = p_egarch,
  row.names  = names(est_par_egarch)
)

results_table_gjr <- data.frame(
  True      = true_par_gjr,
  Estimate  = est_par_gjr,
  Std.Error = se_gjr,
  Bias      = est_par_gjr - true_par_gjr,
  z.value   = z_gjr,
  p.value   = p_gjr,
  row.names = names(est_par_gjr)
)

k_egarch <- length(opt_egarch$par)
k_gjr    <- length(opt_gjr$par)

IC_task4 <- data.frame(
  Model  = c("EGARCH(1,1)", "GJR-GARCH(1,1)"),
  LogLik = c(logLik_egarch, logLik_gjr),
  AIC    = c(-2 * logLik_egarch + 2 * k_egarch,
             -2 * logLik_gjr    + 2 * k_gjr),
  BIC    = c(-2 * logLik_egarch + log(n) * k_egarch,
             -2 * logLik_gjr    + log(n) * k_gjr)
)

if (exists("logLik_value")) {
  IC_task4 <- rbind(
    data.frame(
      Model  = "GARCH(1,1)",
      LogLik = logLik_value,
      AIC    = -2 * logLik_value + 2 * 5,
      BIC    = -2 * logLik_value + log(n) * 5
    ),
    IC_task4
  )
}

### Output with safe printing

cat("\n================ EGARCH(1,1)-NORMAL =================\n")
cat("Convergence code:", opt_egarch$convergence, "\n")
cat("Log-likelihood  :", round(logLik_egarch, 6), "\n\n")

results_table_egarch_print <- results_table_egarch
num_cols_eg <- sapply(results_table_egarch_print, is.numeric)
results_table_egarch_print[num_cols_eg] <- lapply(results_table_egarch_print[num_cols_eg], round, 6)
print(results_table_egarch_print)

cat("\nSigma^2 comparison: EGARCH vs True\n")
sigma2_cmp_egarch_print <- sigma2_cmp_egarch
sigma2_cmp_egarch_print[] <- round(sigma2_cmp_egarch_print, 6)
print(sigma2_cmp_egarch_print)

cat("\n================ GJR-GARCH(1,1)-NORMAL ==============\n")
cat("Convergence code:", opt_gjr$convergence, "\n")
cat("Log-likelihood  :", round(logLik_gjr, 6), "\n\n")

results_table_gjr_print <- results_table_gjr
num_cols_gjr <- sapply(results_table_gjr_print, is.numeric)
results_table_gjr_print[num_cols_gjr] <- lapply(results_table_gjr_print[num_cols_gjr], round, 6)
print(results_table_gjr_print)

cat("\nSigma^2 comparison: GJR-GARCH vs True\n")
sigma2_cmp_gjr_print <- sigma2_cmp_gjr
sigma2_cmp_gjr_print[] <- round(sigma2_cmp_gjr_print, 6)
print(sigma2_cmp_gjr_print)

cat("\n================ INFORMATION CRITERIA ================\n")
IC_task4_print <- IC_task4
num_cols_ic <- sapply(IC_task4_print, is.numeric)
IC_task4_print[num_cols_ic] <- lapply(IC_task4_print[num_cols_ic], round, 6)
print(IC_task4_print)

cat("\n================ DISCUSSION ==========================\n")
cat("EGARCH είναι misspecified σε σχέση με το true symmetric GARCH DGP, άρα οι variance parameters δεν είναι άμεσα συγκρίσιμοι με τους true GARCH parameters.\n")
cat("Στο GJR-GARCH η leverage parameter gamma θα πρέπει ιδανικά να είναι κοντά στο 0, αφού το DGP δεν έχει ασυμμετρία.\n")
cat("Η σύγκριση της fitted sigma^2_t με την true sigma^2_t γίνεται με correlation, RMSE, MAE και τα plots.\n")

### Plots

par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

plot(
  sigma2_true, type = "l", lwd = 1.5,
  main = expression("True vs EGARCH " * sigma[t]^2),
  xlab = "Time", ylab = expression(sigma[t]^2)
)
lines(sigma2_hat_egarch, lty = 2, lwd = 1.5)
legend(
  "topright",
  legend = c("True sigma^2", "EGARCH sigma^2"),
  lty = c(1, 2), lwd = 1.5, bty = "n"
)

plot(
  sigma2_true, sigma2_hat_egarch,
  pch = 16, cex = 0.35,
  xlab = expression("True " * sigma[t]^2),
  ylab = expression("EGARCH " * hat(sigma)[t]^2),
  main = expression("EGARCH " * hat(sigma)[t]^2 * " vs True " * sigma[t]^2)
)
abline(0, 1, lty = 2, lwd = 2)

plot(
  sigma2_true, type = "l", lwd = 1.5,
  main = expression("True vs GJR-GARCH " * sigma[t]^2),
  xlab = "Time", ylab = expression(sigma[t]^2)
)
lines(sigma2_hat_gjr, lty = 2, lwd = 1.5)
legend(
  "topright",
  legend = c("True sigma^2", "GJR-GARCH sigma^2"),
  lty = c(1, 2), lwd = 1.5, bty = "n"
)

plot(
  sigma2_true, sigma2_hat_gjr,
  pch = 16, cex = 0.35,
  xlab = expression("True " * sigma[t]^2),
  ylab = expression("GJR " * hat(sigma)[t]^2),
  main = expression("GJR-GARCH " * hat(sigma)[t]^2 * " vs True " * sigma[t]^2)
)
abline(0, 1, lty = 2, lwd = 2)

par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))







############################################
# Task 5: Model Selection and VaR Backtest
############################################

## Goal:
## 1. Use Information Criteria (AIC/BIC) to select the best volatility model
##    among GARCH(1,1), EGARCH(1,1), GJR-GARCH(1,1).
## 2. Compare their VaR performance out-of-sample (simple backtesting).

#--------------------------------------------------
# 5.1. IC-based model choice (already computed)
#--------------------------------------------------

# IC_task4 already contains: Model, LogLik, AIC, BIC for
# GARCH(1,1), EGARCH(1,1), GJR-GARCH(1,1)

cat("\n========== TASK 5: MODEL SELECTION BY IC ==========\n")

IC_task5_print <- IC_task4
num_cols_ic5 <- sapply(IC_task5_print, is.numeric)
IC_task5_print[num_cols_ic5] <- lapply(IC_task5_print[num_cols_ic5], round, 6)
print(IC_task5_print)

# Identify best by AIC and BIC
best_AIC_model <- IC_task4$Model[which.min(IC_task4$AIC)]
best_BIC_model <- IC_task4$Model[which.min(IC_task4$BIC)]

cat("\nBest model by AIC:", best_AIC_model, "\n")
cat("Best model by BIC:", best_BIC_model, "\n")

#--------------------------------------------------
# 5.2. Helper: 1-step-ahead VaR for each model
#--------------------------------------------------

## We define small forecast functions for each model, given estimated parameters.
## These functions compute the 1-step-ahead (t+1) conditional mean and variance
## using information up to time t.

# (a) AR(1)-GARCH(1,1)-Normal: using est_par and filter_ar1_garch11
forecast_ar1_garch_1step <- function(y, par, filt) {
  # y: full series
  # par: named vector (mu, phi, omega, alpha, beta)
  # filt: output from filter_ar1_garch11(y, par) for in-sample
  Tn      <- length(y)
  eps_T   <- filt$eps[Tn]
  sigma2_T <- filt$sigma2[Tn]
  
  mu_T1     <- par["mu"] + par["phi"] * y[Tn]
  sigma2_T1 <- par["omega"] +
    par["alpha"] * eps_T^2 +
    par["beta"]  * sigma2_T
  
  list(mu_next = mu_T1, sigma2_next = sigma2_T1)
}

# (b) AR(1)-EGARCH(1,1)-Normal: using est_par_egarch and filter_egarch11
forecast_egarch_1step <- function(y, par, filt) {
  # y: full series
  # par: named vector (mu, phi, omega, alpha, gamma, beta)
  # filt: output from filter_egarch11(y, par)
  Tn      <- length(y)
  eps     <- filt$eps
  sigma2  <- filt$sigma2
  z       <- eps / sqrt(sigma2)
  
  Ez_abs  <- sqrt(2 / pi)
  beta    <- par["beta"]
  
  # last log variance
  log_sigma2_T <- log(sigma2[Tn])
  
  # next log variance under EGARCH dynamics
  log_sigma2_T1 <- par["omega"] +
    beta * log_sigma2_T +
    par["alpha"] * (abs(z[Tn]) - Ez_abs) +
    par["gamma"] * z[Tn]
  
  # guardrails
  log_sigma2_T1 <- max(min(log_sigma2_T1, 50), -50)
  sigma2_T1     <- exp(log_sigma2_T1)
  
  mu_T1 <- par["mu"] + par["phi"] * y[Tn]
  
  list(mu_next = mu_T1, sigma2_next = sigma2_T1)
}

# (c) AR(1)-GJR-GARCH(1,1)-Normal: using est_par_gjr and filter_gjr11
forecast_gjr_1step <- function(y, par, filt) {
  # y: full series
  # par: named vector (mu, phi, omega, alpha, gamma, beta)
  # filt: output from filter_gjr11(y, par)
  Tn      <- length(y)
  eps     <- filt$eps
  sigma2  <- filt$sigma2
  
  eps_T   <- eps[Tn]
  sigma2_T <- sigma2[Tn]
  Ineg_T  <- as.numeric(eps_T < 0)
  
  sigma2_T1 <- par["omega"] +
    par["alpha"] * eps_T^2 +
    par["gamma"] * Ineg_T * eps_T^2 +
    par["beta"]  * sigma2_T
  
  mu_T1 <- par["mu"] + par["phi"] * y[Tn]
  
  list(mu_next = mu_T1, sigma2_next = sigma2_T1)
}

#--------------------------------------------------
# 5.3. Simple VaR backtest on a hold-out sample
#--------------------------------------------------

## We will:
## - Split the sample (in-sample vs hold-out).
## - Fit models once on the in-sample (you already did for full sample; here
##   we re-filter in-sample only, using the estimated parameters).
## - For t in hold-out, treat parameters as fixed and update conditional variance
##   recursively while computing 1-step-ahead VaR.
## - Count violations of 99% VaR.

cat("\n========== TASK 5: VaR BACKTEST (SIMPLE) ==========\n")

# Confidence level and left-tail quantile
alpha_conf <- 0.99
p_tail     <- 1 - alpha_conf   # 0.01
z_alpha    <- qnorm(p_tail)    # 1% left-tail quantile

# Choose split point: e.g. 80% in-sample, 20% hold-out
T_total <- length(y_data)
T_ins   <- floor(0.8 * T_total)
T_ho    <- T_total - T_ins

cat("Total observations:", T_total, "\n")
cat("In-sample size     :", T_ins, "\n")
cat("Hold-out size      :", T_ho, "\n\n")

# In-sample and hold-out slices
y_ins <- y_data[1:T_ins]
y_ho  <- y_data[(T_ins + 1):T_total]

#--------------------------------------------------
# 5.3.1. Initialize filters on in-sample only
#--------------------------------------------------

# GARCH(1,1)
filt_garch_ins <- filter_ar1_garch11(y_ins, est_par)

# EGARCH(1,1)
filt_egarch_ins <- filter_egarch11(y_ins, est_par_egarch)

# GJR-GARCH(1,1)
filt_gjr_ins <- filter_gjr11(y_ins, est_par_gjr)

#--------------------------------------------------
# 5.3.2. Recursive VaR forecasts over hold-out
#--------------------------------------------------

## We will expand the series step-by-step:
## At each hold-out step h (1,...,T_ho):
## - Use data up to time T_ins + h - 1.
## - Predict VaR for time T_ins + h.
## - Compare predicted VaR to realized y_data[T_ins + h].

VaR_garch <- numeric(T_ho)
VaR_egarch <- numeric(T_ho)
VaR_gjr <- numeric(T_ho)

# To propagate GARCH states beyond in-sample, we maintain eps/sigma2 sequences
eps_garch <- filt_garch_ins$eps
sigma2_garch <- filt_garch_ins$sigma2

eps_egarch <- filt_egarch_ins$eps
sigma2_egarch <- filt_egarch_ins$sigma2
z_egarch <- eps_egarch / sqrt(sigma2_egarch)

eps_gjr <- filt_gjr_ins$eps
sigma2_gjr <- filt_gjr_ins$sigma2

for (h in 1:T_ho) {
  t_full <- T_ins + h  # index in full sample
  
  # (1) GARCH(1,1)
  # Use the last in the sequences as time t_full - 1
  eps_T   <- eps_garch[length(eps_garch)]
  sigma2_T <- sigma2_garch[length(sigma2_garch)]
  y_T     <- y_data[t_full - 1]
  
  mu_T1_g <- est_par["mu"] + est_par["phi"] * y_T
  sigma2_T1_g <- est_par["omega"] +
    est_par["alpha"] * eps_T^2 +
    est_par["beta"]  * sigma2_T
  
  VaR_garch[h] <- mu_T1_g + z_alpha * sqrt(sigma2_T1_g)
  
  # Update state with realized y_t
  eps_next <- y_data[t_full] - mu_T1_g
  eps_garch   <- c(eps_garch, eps_next)
  sigma2_garch <- c(sigma2_garch, sigma2_T1_g)
  
  # (2) EGARCH(1,1)
  eps_Te   <- eps_egarch[length(eps_egarch)]
  sigma2_Te <- sigma2_egarch[length(sigma2_egarch)]
  z_Te     <- z_egarch[length(z_egarch)]
  
  y_Te     <- y_data[t_full - 1]
  mu_T1_e  <- est_par_egarch["mu"] + est_par_egarch["phi"] * y_Te
  
  Ez_abs <- sqrt(2 / pi)
  beta_e <- est_par_egarch["beta"]
  
  log_sigma2_Te <- log(sigma2_Te)
  log_sigma2_T1_e <- est_par_egarch["omega"] +
    beta_e * log_sigma2_Te +
    est_par_egarch["alpha"] * (abs(z_Te) - Ez_abs) +
    est_par_egarch["gamma"] * z_Te
  log_sigma2_T1_e <- max(min(log_sigma2_T1_e, 50), -50)
  sigma2_T1_e <- exp(log_sigma2_T1_e)
  
  VaR_egarch[h] <- mu_T1_e + z_alpha * sqrt(sigma2_T1_e)
  
  # Update EGARCH state with realized y_t
  eps_next_e <- y_data[t_full] - mu_T1_e
  eps_egarch    <- c(eps_egarch, eps_next_e)
  sigma2_egarch <- c(sigma2_egarch, sigma2_T1_e)
  z_egarch      <- c(z_egarch, eps_next_e / sqrt(sigma2_T1_e))
  
  # (3) GJR-GARCH(1,1)
  eps_Tg   <- eps_gjr[length(eps_gjr)]
  sigma2_Tg <- sigma2_gjr[length(sigma2_gjr)]
  y_Tg     <- y_data[t_full - 1]
  
  mu_T1_j <- est_par_gjr["mu"] + est_par_gjr["phi"] * y_Tg
  Ineg_Tg <- as.numeric(eps_Tg < 0)
  sigma2_T1_j <- est_par_gjr["omega"] +
    est_par_gjr["alpha"] * eps_Tg^2 +
    est_par_gjr["gamma"] * Ineg_Tg * eps_Tg^2 +
    est_par_gjr["beta"]  * sigma2_Tg
  
  VaR_gjr[h] <- mu_T1_j + z_alpha * sqrt(sigma2_T1_j)
  
  # Update GJR state with realized y_t
  eps_next_gj <- y_data[t_full] - mu_T1_j
  eps_gjr     <- c(eps_gjr, eps_next_gj)
  sigma2_gjr  <- c(sigma2_gjr, sigma2_T1_j)
}

#--------------------------------------------------
# 5.3.3. VaR violation counts and summary
#--------------------------------------------------

# Realized hold-out returns
y_ho_realized <- y_ho  # length T_ho

# For 99% left-tail VaR, violation if y_t < VaR_t (return threshold)
viol_garch  <- (y_ho_realized < VaR_garch)
viol_egarch <- (y_ho_realized < VaR_egarch)
viol_gjr    <- (y_ho_realized < VaR_gjr)

n_viol_garch  <- sum(viol_garch, na.rm = TRUE)
n_viol_egarch <- sum(viol_egarch, na.rm = TRUE)
n_viol_gjr    <- sum(viol_gjr, na.rm = TRUE)

rate_garch  <- n_viol_garch  / T_ho
rate_egarch <- n_viol_egarch / T_ho
rate_gjr    <- n_viol_gjr    / T_ho

VaR_backtest <- data.frame(
  Model          = c("GARCH(1,1)", "EGARCH(1,1)", "GJR-GARCH(1,1)"),
  N_obs          = T_ho,
  N_violations   = c(n_viol_garch, n_viol_egarch, n_viol_gjr),
  Violation_rate = c(rate_garch, rate_egarch, rate_gjr),
  Expected_rate  = rep(0.01, 3)   # target 1% for 99% VaR
)

cat("Summary of VaR violations (hold-out):\n")
VaR_backtest_print <- VaR_backtest
num_cols_vb <- sapply(VaR_backtest_print, is.numeric)
VaR_backtest_print[num_cols_vb] <- lapply(VaR_backtest_print[num_cols_vb], round, 6)
print(VaR_backtest_print)

cat("\nInterpretation:\n")
cat("- For a 99% VaR, the expected violation rate is about 1%.\n")
cat("- Compare the empirical violation rates across GARCH/EGARCH/GJR.\n")
cat("- A model with violation rate closer to 1% (and without systematic underestimation) is preferred for VaR.\n")







############################################
# Task 6: Early Stopping for VaR Prediction
############################################

## Goal:
## - Estimate AR(1)-GARCH(1,1) and AR(1)-EGARCH(1,1) with EARLY STOPPING
##   (fewer optimizer iterations / looser tolerance).
## - Compare their VaR backtest to the full MLE models (from Task 5).

cat("\n========== TASK 6: EARLY-STOP FITS ==========\n")

#--------------------------------------------------
# 6.1. Early-stopped GARCH(1,1) estimation
#--------------------------------------------------

# Use the same transformed parameterization and starting values theta_start
# from Task 2, but with smaller maxit and looser reltol.

opt_garch_early <- optim(
  par     = theta_start,
  fn      = negloglik_ar1_garch11_norm,
  y       = y_data,
  method  = "BFGS",
  hessian = FALSE,              # no Hessian for speed
  control = list(maxit = 200,   # MUCH lower than 5000
                 reltol = 1e-5) # looser tolerance
)

est_par_garch_early <- unpack_par(opt_garch_early$par)
logLik_garch_early  <- -opt_garch_early$value

cat("Early-stopped GARCH(1,1):\n")
cat("  Convergence code:", opt_garch_early$convergence, "\n")
cat("  Log-likelihood  :", round(logLik_garch_early, 6), "\n\n")

#--------------------------------------------------
# 6.2. Early-stopped EGARCH(1,1) estimation
#--------------------------------------------------

# Use the same theta0_egarch from Task 4 but with fewer iterations.

opt_egarch_early <- optim(
  par     = theta0_egarch,
  fn      = negloglik_egarch11_norm,
  y       = y_data,
  method  = "BFGS",
  hessian = FALSE,              # no Hessian for speed
  control = list(maxit = 200,
                 reltol = 1e-5)
)

est_par_egarch_early <- unpack_egarch(opt_egarch_early$par)
logLik_egarch_early  <- -opt_egarch_early$value

cat("Early-stopped EGARCH(1,1):\n")
cat("  Convergence code:", opt_egarch_early$convergence, "\n")
cat("  Log-likelihood  :", round(logLik_egarch_early, 6), "\n\n")

#--------------------------------------------------
# 6.3. VaR backtest with early-stopped models
#--------------------------------------------------

cat("\n========== TASK 6: VaR BACKTEST (EARLY-STOP) ==========\n")



############################################################
# REPLACE YOUR CURRENT VALIDATION-BASED TASK 6 SECTION
# (from: cat("\n========== TASK 6: EARLY STOPPING (VALIDATION-BASED) ==========\n"))
# (up to just before Task 7)
############################################################

cat("\n========== TASK 6: EARLY STOPPING (VALIDATION-BASED) ==========\n")

#--------------------------------------------------
# 6.1. Split data: train / validation / test
#--------------------------------------------------
T_total <- length(y_data)
T_train <- floor(0.70 * T_total)
T_val   <- floor(0.15 * T_total)
T_test  <- T_total - T_train - T_val

y_train <- y_data[1:T_train]
y_val   <- y_data[(T_train + 1):(T_train + T_val)]
y_test  <- y_data[(T_train + T_val + 1):T_total]

cat("Train size:", T_train, "\n")
cat("Val size  :", T_val, "\n")
cat("Test size :", T_test, "\n\n")

#--------------------------------------------------
# 6.2. Helper: validation loss (negative log-likelihood)
#--------------------------------------------------
val_loss_garch <- function(theta, y_train, y_val) {
  par <- unpack_par(theta)
  filt_train <- filter_ar1_garch11(y_train, par)
  n_val <- length(y_val)
  eps_val <- numeric(n_val)
  sigma2_val <- numeric(n_val)
  
  eps_prev <- filt_train$eps[length(filt_train$eps)]
  sigma2_prev <- filt_train$sigma2[length(filt_train$sigma2)]
  y_prev <- y_train[length(y_train)]
  
  for (t in 1:n_val) {
    mu_t <- par["mu"] + par["phi"] * y_prev
    sigma2_t <- par["omega"] + par["alpha"] * eps_prev^2 + par["beta"] * sigma2_prev
    sigma2_t <- max(sigma2_t, 1e-8)
    eps_t <- y_val[t] - mu_t
    eps_val[t] <- eps_t
    sigma2_val[t] <- sigma2_t
    eps_prev <- eps_t
    sigma2_prev <- sigma2_t
    y_prev <- y_val[t]
  }
  
  -sum(dnorm(eps_val, mean = 0, sd = sqrt(sigma2_val), log = TRUE))
}

val_loss_egarch <- function(theta, y_train, y_val) {
  par <- unpack_egarch(theta)
  filt_train <- filter_egarch11(y_train, par)
  n_val <- length(y_val)
  eps_val <- numeric(n_val)
  sigma2_val <- numeric(n_val)
  
  eps_prev <- filt_train$eps[length(filt_train$eps)]
  sigma2_prev <- filt_train$sigma2[length(filt_train$sigma2)]
  z_prev <- eps_prev / sqrt(sigma2_prev)
  log_sigma2_prev <- log(sigma2_prev)
  y_prev <- y_train[length(y_train)]
  Ez_abs <- sqrt(2 / pi)
  
  for (t in 1:n_val) {
    mu_t <- par["mu"] + par["phi"] * y_prev
    log_sigma2_t <- par["omega"] +
      par["beta"] * log_sigma2_prev +
      par["alpha"] * (abs(z_prev) - Ez_abs) +
      par["gamma"] * z_prev
    log_sigma2_t <- max(min(log_sigma2_t, 50), -50)
    sigma2_t <- exp(log_sigma2_t)
    sigma2_t <- max(sigma2_t, 1e-8)
    eps_t <- y_val[t] - mu_t
    eps_val[t] <- eps_t
    sigma2_val[t] <- sigma2_t
    z_t <- eps_t / sqrt(sigma2_t)
    eps_prev <- eps_t
    sigma2_prev <- sigma2_t
    log_sigma2_prev <- log_sigma2_t
    z_prev <- z_t
    y_prev <- y_val[t]
  }
  
  -sum(dnorm(eps_val, mean = 0, sd = sqrt(sigma2_val), log = TRUE))
}

#--------------------------------------------------
# 6.3. Early stopping training for GARCH(1,1)
#--------------------------------------------------
n_train <- length(y_train)
ar_ols_train <- lm(y_train[-1] ~ y_train[-n_train])
mu_start_train  <- unname(coef(ar_ols_train)[1])
phi_start_train <- unname(coef(ar_ols_train)[2])

if (!is.finite(mu_start_train)) mu_start_train <- mean(y_train)
if (!is.finite(phi_start_train)) phi_start_train <- 0.05
phi_start_train <- max(min(phi_start_train, 0.95), -0.95)

eps_start_train <- residuals(ar_ols_train)
var_eps_train <- var(eps_start_train, na.rm = TRUE)
alpha_start <- 0.05
beta_start <- 0.90
omega_start <- max(var_eps_train * (1 - alpha_start - beta_start), 1e-6)

theta_start_garch <- c(
  mu_start_train,
  atanh(phi_start_train),
  log(omega_start),
  log(alpha_start / (1 - alpha_start - beta_start)),
  log(beta_start  / (1 - alpha_start - beta_start))
)

max_iters <- 500
patience <- 10
iter_check <- 5
best_val_loss <- Inf
best_theta <- theta_start_garch
no_improve_count <- 0
current_theta <- theta_start_garch

for (i in 1:floor(max_iters / iter_check)) {
  opt_garch_val <- optim(
    par = current_theta,
    fn = function(theta, y) negloglik_ar1_garch11_norm(theta, y),
    y = y_train,
    method = "BFGS",
    control = list(maxit = iter_check, reltol = 1e-12)
  )
  current_theta <- opt_garch_val$par
  val_loss <- val_loss_garch(current_theta, y_train, y_val)
  
  if (val_loss < best_val_loss) {
    best_val_loss <- val_loss
    best_theta <- current_theta
    no_improve_count <- 0
    cat(sprintf("GARCH: iter %d, val loss = %.6f (improved)\n", i * iter_check, val_loss))
  } else {
    no_improve_count <- no_improve_count + 1
    cat(sprintf("GARCH: iter %d, val loss = %.6f (no improvement, count=%d)\n",
                i * iter_check, val_loss, no_improve_count))
    if (no_improve_count >= patience) {
      cat("Early stopping triggered.\n")
      break
    }
  }
}

est_par_garch_early <- unpack_par(best_theta)
logLik_garch_early <- -negloglik_ar1_garch11_norm(best_theta, y_train)

cat("\nEarly-stopped GARCH(1,1) parameters:\n")
print(est_par_garch_early)

#--------------------------------------------------
# 6.4. Early stopping training for EGARCH(1,1)
#--------------------------------------------------
ar_ols_train_eg <- lm(y_train[-1] ~ y_train[-n_train])
mu0_train <- unname(coef(ar_ols_train_eg)[1])
phi0_train <- unname(coef(ar_ols_train_eg)[2])

if (!is.finite(mu0_train)) mu0_train <- mean(y_train)
if (!is.finite(phi0_train)) phi0_train <- 0.05
phi0_train <- max(min(phi0_train, 0.95), -0.95)

beta0_eg_train  <- 0.90
omega0_eg_train <- (1 - beta0_eg_train) * log(var(y_train))
alpha0_eg_train <- 0.10
gamma0_eg_train <- 0.00

theta0_egarch_train <- c(
  mu0_train,
  atanh(phi0_train),
  omega0_eg_train,
  alpha0_eg_train,
  gamma0_eg_train,
  qlogis(beta0_eg_train)
)

best_val_loss_eg <- Inf
best_theta_eg <- theta0_egarch_train
no_improve_count_eg <- 0
current_theta_eg <- theta0_egarch_train

for (i in 1:floor(max_iters / iter_check)) {
  opt_egarch_val <- optim(
    par = current_theta_eg,
    fn = function(theta, y) negloglik_egarch11_norm(theta, y),
    y = y_train,
    method = "BFGS",
    control = list(maxit = iter_check, reltol = 1e-12)
  )
  current_theta_eg <- opt_egarch_val$par
  val_loss <- val_loss_egarch(current_theta_eg, y_train, y_val)
  
  if (val_loss < best_val_loss_eg) {
    best_val_loss_eg <- val_loss
    best_theta_eg <- current_theta_eg
    no_improve_count_eg <- 0
    cat(sprintf("EGARCH: iter %d, val loss = %.6f (improved)\n", i * iter_check, val_loss))
  } else {
    no_improve_count_eg <- no_improve_count_eg + 1
    cat(sprintf("EGARCH: iter %d, val loss = %.6f (no improvement, count=%d)\n",
                i * iter_check, val_loss, no_improve_count_eg))
    if (no_improve_count_eg >= patience) {
      cat("Early stopping triggered.\n")
      break
    }
  }
}

est_par_egarch_early <- unpack_egarch(best_theta_eg)
logLik_egarch_early <- -negloglik_egarch11_norm(best_theta_eg, y_train)

cat("\nEarly-stopped EGARCH(1,1) parameters:\n")
print(est_par_egarch_early)

#--------------------------------------------------
# 6.5. Helper: strict out-of-sample VaR recursion on test set
#      (separate histories for each model -> no data leakage)
#--------------------------------------------------
roll_var_test_garch <- function(y_hist, y_test, par, alpha_tail = 0.01) {
  filt_hist <- filter_ar1_garch11(y_hist, par)
  eps_hist <- filt_hist$eps
  sigma2_hist <- filt_hist$sigma2
  history_y <- y_hist
  VaR <- numeric(length(y_test))
  
  for (h in seq_along(y_test)) {
    eps_T <- eps_hist[length(eps_hist)]
    sigma2_T <- sigma2_hist[length(sigma2_hist)]
    y_T <- history_y[length(history_y)]
    
    mu_T1 <- par["mu"] + par["phi"] * y_T
    sigma2_T1 <- par["omega"] + par["alpha"] * eps_T^2 + par["beta"] * sigma2_T
    VaR[h] <- mu_T1 + qnorm(alpha_tail) * sqrt(sigma2_T1)
    
    eps_next <- y_test[h] - mu_T1
    eps_hist <- c(eps_hist, eps_next)
    sigma2_hist <- c(sigma2_hist, sigma2_T1)
    history_y <- c(history_y, y_test[h])
  }
  
  list(VaR = VaR, Violations = as.numeric(y_test < VaR))
}

roll_var_test_egarch <- function(y_hist, y_test, par, alpha_tail = 0.01) {
  filt_hist <- filter_egarch11(y_hist, par)
  eps_hist <- filt_hist$eps
  sigma2_hist <- filt_hist$sigma2
  z_hist <- eps_hist / sqrt(sigma2_hist)
  history_y <- y_hist
  Ez_abs <- sqrt(2 / pi)
  VaR <- numeric(length(y_test))
  
  for (h in seq_along(y_test)) {
    sigma2_T <- sigma2_hist[length(sigma2_hist)]
    z_T <- z_hist[length(z_hist)]
    y_T <- history_y[length(history_y)]
    
    mu_T1 <- par["mu"] + par["phi"] * y_T
    log_sigma2_T1 <- par["omega"] +
      par["beta"] * log(sigma2_T) +
      par["alpha"] * (abs(z_T) - Ez_abs) +
      par["gamma"] * z_T
    log_sigma2_T1 <- max(min(log_sigma2_T1, 50), -50)
    sigma2_T1 <- exp(log_sigma2_T1)
    VaR[h] <- mu_T1 + qnorm(alpha_tail) * sqrt(sigma2_T1)
    
    eps_next <- y_test[h] - mu_T1
    z_next <- eps_next / sqrt(sigma2_T1)
    eps_hist <- c(eps_hist, eps_next)
    sigma2_hist <- c(sigma2_hist, sigma2_T1)
    z_hist <- c(z_hist, z_next)
    history_y <- c(history_y, y_test[h])
  }
  
  list(VaR = VaR, Violations = as.numeric(y_test < VaR))
}

#--------------------------------------------------
# 6.6. VaR backtest on test set: early-stop vs full MLE
#--------------------------------------------------
cat("\n========== VaR BACKTEST ON TEST SET ==========\n")

y_hist_base <- c(y_train, y_val)

res_garch_early <- roll_var_test_garch(
  y_hist = y_hist_base,
  y_test = y_test,
  par = est_par_garch_early,
  alpha_tail = 0.01
)

res_egarch_early <- roll_var_test_egarch(
  y_hist = y_hist_base,
  y_test = y_test,
  par = est_par_egarch_early,
  alpha_tail = 0.01
)

res_garch_full <- roll_var_test_garch(
  y_hist = y_hist_base,
  y_test = y_test,
  par = est_par,
  alpha_tail = 0.01
)

res_egarch_full <- roll_var_test_egarch(
  y_hist = y_hist_base,
  y_test = y_test,
  par = est_par_egarch,
  alpha_tail = 0.01
)

VaR_garch_early <- res_garch_early$VaR
VaR_egarch_early <- res_egarch_early$VaR
VaR_garch_full <- res_garch_full$VaR
VaR_egarch_full <- res_egarch_full$VaR

n_garch_full  <- sum(res_garch_full$Violations)
n_egarch_full <- sum(res_egarch_full$Violations)
n_garch_early <- sum(res_garch_early$Violations)
n_egarch_early <- sum(res_egarch_early$Violations)

rate_garch_full  <- n_garch_full / T_test
rate_egarch_full <- n_egarch_full / T_test
rate_garch_early <- n_garch_early / T_test
rate_egarch_early <- n_egarch_early / T_test

comparison_table <- data.frame(
  Model = c("GARCH full MLE", "GARCH early-stop", "EGARCH full MLE", "EGARCH early-stop"),
  N_test = T_test,
  Violations = c(n_garch_full, n_garch_early, n_egarch_full, n_egarch_early),
  Violation_rate = c(rate_garch_full, rate_garch_early, rate_egarch_full, rate_egarch_early),
  Expected_rate = 0.01
)

VaR_early_compare <- data.frame(
  Model = c("GARCH full MLE", "GARCH early-stop", "EGARCH full MLE", "EGARCH early-stop"),
  N_obs = T_test,
  N_violations = c(n_garch_full, n_garch_early, n_egarch_full, n_egarch_early),
  Violation_rate = c(rate_garch_full, rate_garch_early, rate_egarch_full, rate_egarch_early),
  Expected_rate = 0.01
)

print(comparison_table, digits = 6)

cat("\nInterpretation:\n")
cat("- Early stopping aims to prevent overfitting. If the early-stopped models yield violation rates closer to 1% than full MLE, that suggests improved out-of-sample VaR prediction.\n")
cat("- Compare the two rows for each model family.\n")





######################################################
# TASK 7: AR(1)-GARCH(1,1) – SKEWED-t MLE
#          (διορθωμένος, συνεχής με Tasks 1‑6)
######################################################

cat("\n========== TASK 7: AR(1)-GARCH(1,1) SKEWED-t ==========\n")

# ------------------------------------------------------
# 7.1. Βοηθητικές συναρτήσεις για skewed‑t (Hansen 1994)
# ------------------------------------------------------
dst_log <- function(z, nu) {
  # Standardized Student-t log-density (variance = 1)
  lgamma((nu + 1) / 2) - lgamma(nu / 2) -
    0.5 * log(pi * (nu - 2)) -
    ((nu + 1) / 2) * log(1 + z^2 / (nu - 2))
}

dskewt_log <- function(z, nu, lambda) {
  # Hansen (1994) skewed-t log-density
  c_const <- exp(lgamma((nu + 1) / 2) - lgamma(nu / 2) - 0.5 * log(pi * (nu - 2)))
  a <- 4 * lambda * c_const * (nu - 2) / (nu - 1)
  b <- sqrt(1 + 3 * lambda^2 - a^2)
  bza <- b * z + a
  den <- ifelse(bza >= 0, 1 - lambda, 1 + lambda)
  log(b) + log(c_const) - ((nu + 1) / 2) * log(1 + (bza / den)^2 / (nu - 2))
}

# ------------------------------------------------------
# 7.2. Μετασχηματισμός παραμέτρων (7 διαστάσεις)
# ------------------------------------------------------
unpack_par_skt <- function(theta) {
  ea <- exp(theta[4])
  eb <- exp(theta[5])
  d  <- 1 + ea + eb
  c(
    mu     = theta[1],
    phi    = tanh(theta[2]),
    omega  = exp(theta[3]),
    alpha  = ea / d,
    beta   = eb / d,
    nu     = exp(theta[6]) + 2,    # nu > 2
    lambda = tanh(theta[7])        # lambda ∈ (-1,1)
  )
}

# ------------------------------------------------------
# 7.3. Αρνητική λογοπιθανοφάνεια
# ------------------------------------------------------
negloglik_ar1_garch11_skt <- function(theta, y) {
  par <- unpack_par_skt(theta)
  filt <- filter_ar1_garch11(y, par[c("mu","phi","omega","alpha","beta")])
  eps    <- filt$eps
  sigma2 <- pmax(filt$sigma2, 1e-8)
  z_std  <- eps / sqrt(sigma2)
  ll <- -0.5 * log(sigma2) + dskewt_log(z_std, par["nu"], par["lambda"])
  -sum(ll, na.rm = TRUE)
}

# ------------------------------------------------------
# 7.4. Αρχικές τιμές (από το Task 2)
# ------------------------------------------------------
if (!exists("opt")) stop("Πρέπει πρώτα να τρέξεις το Task 2 για να έχεις το opt (Normal MLE).")
theta_start_skt <- c(
  opt$par[1],          # mu
  opt$par[2],          # atanh(phi)
  opt$par[3],          # log(omega)
  opt$par[4],          # a_alpha
  opt$par[5],          # b_beta
  log(30 - 2),         # log(nu-2) -> nu=30
  atanh(0)             # lambda=0
)

# ------------------------------------------------------
# 7.5. Βελτιστοποίηση MLE
# ------------------------------------------------------
opt_skt <- optim(
  par     = theta_start_skt,
  fn      = negloglik_ar1_garch11_skt,
  y       = y_data,
  method  = "BFGS",
  hessian = TRUE,
  control = list(maxit = 5000, reltol = 1e-12)
)

est_par_skt <- unpack_par_skt(opt_skt$par)
logLik_skt  <- -opt_skt$value

cat("Convergence code:", opt_skt$convergence, "\n")
cat("Log-likelihood  :", round(logLik_skt, 6), "\n")
cat("Estimated nu    :", round(est_par_skt["nu"], 4), "\n")
cat("Estimated lambda:", round(est_par_skt["lambda"], 4), "\n\n")

# ------------------------------------------------------
# 7.6. Τυπικά σφάλματα (Hessian + Delta method)
# ------------------------------------------------------
cov_t_skt <- tryCatch(solve(opt_skt$hessian), error = function(e) qr.solve(opt_skt$hessian))
J_skt <- matrix(0, nrow = 7, ncol = 7)
rownames(J_skt) <- names(est_par_skt)
colnames(J_skt) <- c("mu_t","phi_t","log_omega","a","b","log_nu2","atanh_lam")

J_skt["mu",     "mu_t"]      <- 1
J_skt["phi",    "phi_t"]     <- 1 - est_par_skt["phi"]^2
J_skt["omega",  "log_omega"] <- est_par_skt["omega"]

J_skt["alpha",  "a"] <- est_par_skt["alpha"] * (1 - est_par_skt["alpha"])
J_skt["alpha",  "b"] <- -est_par_skt["alpha"] * est_par_skt["beta"]
J_skt["beta",   "a"] <- -est_par_skt["alpha"] * est_par_skt["beta"]
J_skt["beta",   "b"] <- est_par_skt["beta"] * (1 - est_par_skt["beta"])

J_skt["nu",     "log_nu2"]   <- est_par_skt["nu"] - 2
J_skt["lambda", "atanh_lam"] <- 1 - est_par_skt["lambda"]^2

cov_skt <- J_skt %*% cov_t_skt %*% t(J_skt)
se_skt  <- sqrt(pmax(diag(cov_skt), 0))
names(se_skt) <- names(est_par_skt)

z_skt <- est_par_skt / se_skt
p_skt <- 2 * (1 - pnorm(abs(z_skt)))

# ------------------------------------------------------
# 7.7. Πίνακας αποτελεσμάτων
# ------------------------------------------------------
true_par_skt <- c(
  mu     = 0.0078,
  phi    = 0.0290,
  omega  = 0.13,
  alpha  = 0.03654,
  beta   = 0.90,
  nu     = Inf,
  lambda = 0
)

results_table_skt <- data.frame(
  True      = true_par_skt,
  Estimate  = est_par_skt,
  Std.Error = se_skt,
  Bias      = est_par_skt - true_par_skt,
  z.value   = z_skt,
  p.value   = p_skt,
  row.names = names(est_par_skt)
)
# Αντικατάσταση Inf με NA για εμφάνιση
results_table_skt$True[!is.finite(results_table_skt$True)] <- NA
results_table_skt$Bias[!is.finite(results_table_skt$Bias)] <- NA

cat("\n========== PARAMETER ESTIMATES (Skewed-t) ==========\n")
print(results_table_skt, digits = 6)

# ------------------------------------------------------
# 7.8. Σύγκριση διακύμανσης
# ------------------------------------------------------
filt_skt <- filter_ar1_garch11(y_data, est_par_skt[c("mu","phi","omega","alpha","beta")])
sigma2_hat_skt <- filt_skt$sigma2
sigma2_cmp_skt <- c(
  Cor = cor(sigma2_true, sigma2_hat_skt),
  RMSE = sqrt(mean((sigma2_true - sigma2_hat_skt)^2)),
  MAE = mean(abs(sigma2_true - sigma2_hat_skt))
)
cat("\n========== SIGMA^2 COMPARISON ==========\n")
print(round(sigma2_cmp_skt, 6))

# ------------------------------------------------------
# 7.9. Information Criteria (σύγκριση με Normal)
# ------------------------------------------------------
if (exists("logLik_value")) {
  IC_task7 <- data.frame(
    Model = c("Normal (Task 2)", "Skewed-t (Task 7)"),
    LogLik = c(logLik_value, logLik_skt),
    k = c(5, 7),
    AIC = c(-2*logLik_value + 2*5, -2*logLik_skt + 2*7),
    BIC = c(-2*logLik_value + log(length(y_data))*5, -2*logLik_skt + log(length(y_data))*7)
  )
  cat("\n========== INFORMATION CRITERIA ==========\n")
  # Εκτύπωση χωρίς round για να μην πέσει σε character στήλες
  print(IC_task7, digits = 6)
}

# ------------------------------------------------------
# 7.10. Διαγνωστικά γραφήματα
# ------------------------------------------------------
z_hat_skt <- filt_skt$eps / sqrt(filt_skt$sigma2)
par(mfrow = c(1,2), mar = c(4,4,2,1))
hist(z_hat_skt, breaks = 50, probability = TRUE,
     main = expression("Std. residuals " * hat(Z)[t] * " (Skewed-t)"),
     xlab = expression(hat(Z)[t]))
curve(dnorm(x), add = TRUE, lwd = 2, lty = 2)
legend("topright", legend = "Normal", lty = 2, lwd = 2, bty = "n")

qqnorm(z_hat_skt, main = "QQ-plot of Std. Residuals", pch = 16, cex = 0.4)
qqline(z_hat_skt, lwd = 2)
par(mfrow = c(1,1))

cat("\n========== DISCUSSION ==========\n")
cat("Το αληθινό DGP έχει κανονικά σφάλματα. Αναμένουμε:\n")
cat("- Εκτιμώμενο ν μεγάλο (>30), κοντά σε κανονική κατανομή.\n")
cat("- Εκτιμώμενο λ κοντά στο 0 (συμμετρία).\n")
cat("- Τα AIC/BIC να προτιμούν το Normal μοντέλο (λιγότερες παράμετροι).\n")
cat("- Οι εκτιμώμενες διακυμάνσεις σ^2_t σχεδόν ταυτόσημες με του Task 2.\n")














############################################################
# REPLACE YOUR CURRENT TASK 8 + TASK 9 SECTION
# (from: cat("\n========== TASK 8: DCC(1,1) AND GMV PORTFOLIO ==========\n"))
# (up to just before: cat("\n========== PLOTS FOR PRESENTATION ==========\n"))
############################################################

cat("\n========== TASK 8: DCC(1,1) AND GMV PORTFOLIO ==========\n")

#-----------------------------------------------
# 8.1. Φόρτωση πακέτων και λήψη δεδομένων
#-----------------------------------------------
required_pkgs <- c("rugarch", "rmgarch", "quantmod")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(rugarch)
library(rmgarch)
library(quantmod)

symbols <- c("AAPL", "MSFT", "GOOGL", "AMZN", "META")
start_date <- "2019-01-01"
end_date   <- "2021-12-31"

cat("Downloading data for:", paste(symbols, collapse = ", "), "\n")
cat("Period:", start_date, "to", end_date, "\n")

getSymbols(symbols, from = start_date, to = end_date, auto.assign = TRUE)

prices <- do.call(cbind, lapply(symbols, function(sym) Ad(get(sym))))
colnames(prices) <- symbols

rets_xts <- na.omit(diff(log(prices)))
rets <- rets_xts
Tn <- nrow(rets)
k  <- ncol(rets)
dates <- as.Date(index(rets_xts))

cat("Observations (Tn):", Tn, "\n")
cat("Number of assets (k):", k, "\n\n")

#-----------------------------------------------
# 8.2. Προδιαγραφή και εκτίμηση DCC(1,1)
#-----------------------------------------------
uspec <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model     = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "norm"
)

multispec <- multispec(replicate(k, uspec))

dcc_spec <- dccspec(
  uspec     = multispec,
  dccOrder  = c(1, 1),
  distribution = "mvnorm"
)

dcc_fit <- dccfit(dcc_spec, data = rets, fit.control = list(eval.se = FALSE))
cat("DCC model fitted successfully.\n\n")

#-----------------------------------------------
# 8.3. Εξαγωγή πινάκων υπό συνθήκη συνδιακύμανσης H_t
#-----------------------------------------------
H_array <- rcov(dcc_fit)
dim_H <- dim(H_array)
cat("Dimensions of H_array (k x k x T):", paste(dim_H, collapse = " x "), "\n\n")

safe_inverse <- function(M) {
  out <- tryCatch(solve(M), error = function(e) NULL)
  if (is.null(out)) out <- qr.solve(M)
  out
}

gmv_weights_fun <- function(Sigma) {
  ones <- rep(1, ncol(Sigma))
  invS <- safe_inverse(Sigma)
  w <- invS %*% ones
  as.numeric(w / as.numeric(t(ones) %*% invS %*% ones))
}

#-----------------------------------------------
# 8.4. Χρονικά μεταβαλλόμενα βάρη GMV από DCC
#-----------------------------------------------
cat("Computing time-varying GMV weights from DCC...\n")
W_dcc <- matrix(NA, nrow = Tn, ncol = k)
colnames(W_dcc) <- symbols

for (t in 1:Tn) {
  W_dcc[t, ] <- gmv_weights_fun(H_array[, , t])
}

cat("DCC GMV weights computed.\n\n")

#-----------------------------------------------
# 8.5. Στατικό GMV (full-sample covariance)
#-----------------------------------------------
cat("Computing static GMV weights from full-sample covariance...\n")
Sigma_static <- cov(rets)
w_static <- gmv_weights_fun(Sigma_static)
names(w_static) <- symbols

cat("Static GMV weights:\n")
print(round(w_static, 6))

#-----------------------------------------------
# 8.6. Αποδόσεις χαρτοφυλακίων και σύγκριση μεταβλητότητας
#-----------------------------------------------
ret_dcc <- rowSums(rets * W_dcc)
ret_static <- as.numeric(rets %*% w_static)

sd_dcc <- sd(ret_dcc)
sd_static <- sd(ret_static)

vol_df <- data.frame(
  Model = c("DCC GMV", "Static GMV"),
  Realized_SD = c(sd_dcc, sd_static)
)
vol_full <- vol_df

cat("\nFull-sample realized volatility (standard deviation of returns):\n")
print(vol_df, digits = 6)

#-----------------------------------------------
# 8.7. Γραφήματα (πιο καθαρά / ακαδημαϊκά)
#-----------------------------------------------
line_cols <- c("black", "steelblue4", "firebrick3", "darkgreen", "goldenrod3")

par(mfrow = c(3, 2), mar = c(3.5, 4, 2, 1), oma = c(0, 0, 2, 0))
for (j in 1:k) {
  plot(
    dates, W_dcc[, j],
    type = "l", lwd = 2, col = line_cols[j],
    main = symbols[j],
    xlab = "Date", ylab = "Weight"
  )
  abline(h = w_static[j], lty = 2, lwd = 1.5, col = "gray40")
  box()
}
plot.new()
legend(
  "center",
  legend = c("DCC weight", "Static GMV weight"),
  lty = c(1, 2), lwd = c(2, 1.5),
  col = c("black", "gray40"),
  bty = "n", cex = 1
)
mtext("Time-Varying DCC GMV Weights by Asset", outer = TRUE, cex = 1.1, font = 2)
par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))

cum_dcc <- cumsum(ret_dcc)
cum_static <- cumsum(ret_static)

plot(
  dates, cum_dcc,
  type = "l", lwd = 2, col = "black",
  main = "Cumulative Returns: DCC GMV vs Static GMV",
  xlab = "Date", ylab = "Cumulative Log Return"
)
lines(dates, cum_static, lwd = 2, lty = 2, col = "gray40")
legend(
  "topleft",
  legend = c("DCC GMV", "Static GMV"),
  lty = c(1, 2), lwd = c(2, 2),
  col = c("black", "gray40"),
  bty = "n"
)
box()

#-----------------------------------------------
# 8.8. Σύνοψη αποτελεσμάτων
#-----------------------------------------------
cat("\n========== TASK 8: KEY OUTPUT ==========\n")
cat("\n-- DCC model coefficients --\n")
print(round(dcc_fit@mfit$coef, 6))

cat("\n-- Static GMV weights (full-sample) --\n")
print(round(w_static, 6))

cat("\n-- Realized volatility (full sample) --\n")
print(vol_df, digits = 6)

cat("\n-- First 5 rows of DCC GMV weights --\n")
print(round(head(W_dcc, 5), 6))

cat("\n-- Interpretation --\n")
cat("Η χρονικά μεταβαλλόμενη GMV από DCC προσαρμόζεται στις μεταβολές των συνδιακυμάνσεων,\n")
cat("ενώ η στατική GMV χρησιμοποιεί σταθερό πίνακα. Στο Task 8 η σύγκριση είναι περιγραφική/in-sample.\n")
cat("Το αυστηρό out-of-sample backtesting γίνεται στο Task 9 με expanding-window επανεκτίμηση.\n")

###########################################
# Task 9: Backtesting DCC vs Static GMV
###########################################

cat("\n========== TASK 9: BACKTEST (DCC vs Static) ==========\n")

#-----------------------------------------------
# 9.1. Έλεγχος ύπαρξης μεταβλητών από Task 8
#-----------------------------------------------
if (!exists("rets")) stop("Τρέξε πρώτα το Task 8 για να οριστεί το rets")
if (!exists("dcc_spec")) stop("Τρέξε πρώτα το Task 8 για να οριστεί το dcc_spec")
if (!exists("Tn")) stop("Το Tn (αριθμός παρατηρήσεων) λείπει από το Task 8")

#-----------------------------------------------
# 9.2. Ορισμός hold-out περιόδου
#-----------------------------------------------
ho <- min(250, Tn - 50)
idx_ho <- (Tn - ho + 1):Tn
idx_ins <- 1:(Tn - ho)
T_ins0 <- length(idx_ins)
dates_ho <- as.Date(index(rets_xts)[idx_ho])

cat("Out-of-sample (hold-out) length:", ho, "\n")
cat("In-sample length:", T_ins0, "\n\n")

rets_ins0 <- rets[idx_ins, ]
rets_ho <- rets[idx_ho, ]

#-----------------------------------------------
# 9.3. In-sample portfolio returns (for VaR threshold only)
#-----------------------------------------------
dcc_fit_ins <- dccfit(dcc_spec, data = rets_ins0, fit.control = list(eval.se = FALSE))
H_array_ins <- rcov(dcc_fit_ins)

W_dcc_ins <- matrix(NA, nrow = nrow(rets_ins0), ncol = k)
colnames(W_dcc_ins) <- symbols
for (t in 1:nrow(rets_ins0)) {
  W_dcc_ins[t, ] <- gmv_weights_fun(H_array_ins[, , t])
}
ret_dcc_ins <- rowSums(rets_ins0 * W_dcc_ins)

w_static_ins <- gmv_weights_fun(cov(rets_ins0))
names(w_static_ins) <- symbols
ret_static_ins <- as.numeric(rets_ins0 %*% w_static_ins)

#-----------------------------------------------
# 9.4. Strict out-of-sample backtest with expanding window
#-----------------------------------------------
cat("Running strict expanding-window backtest...\n")

W_dcc_ho <- matrix(NA, nrow = ho, ncol = k)
W_static_ho <- matrix(NA, nrow = ho, ncol = k)
colnames(W_dcc_ho) <- symbols
colnames(W_static_ho) <- symbols

ret_dcc_ho <- numeric(ho)
ret_static_ho <- numeric(ho)

for (h in 1:ho) {
  idx_end <- T_ins0 + h - 1
  rets_est <- rets[1:idx_end, ]
  
  dcc_fit_bt <- dccfit(dcc_spec, data = rets_est, fit.control = list(eval.se = FALSE))
  H_last <- rcov(dcc_fit_bt)[, , dim(rcov(dcc_fit_bt))[3]]
  w_dcc_t <- gmv_weights_fun(H_last)
  W_dcc_ho[h, ] <- w_dcc_t
  
  Sigma_static_bt <- cov(rets_est)
  w_static_t <- gmv_weights_fun(Sigma_static_bt)
  W_static_ho[h, ] <- w_static_t
  
  r_next <- as.numeric(rets[idx_end + 1, ])
  ret_dcc_ho[h] <- sum(w_dcc_t * r_next)
  ret_static_ho[h] <- sum(w_static_t * r_next)
  
  cat(sprintf("Backtest step %d / %d completed\n", h, ho))
}

#-----------------------------------------------
# 9.5. Σύγκριση πραγματοποιηθείσας μεταβλητότητας στο hold-out
#-----------------------------------------------
sd_dcc_ho <- sd(ret_dcc_ho)
sd_static_ho <- sd(ret_static_ho)

backtest_vol <- data.frame(
  Model = c("DCC GMV", "Static GMV"),
  N_obs = ho,
  Realized_SD = c(sd_dcc_ho, sd_static_ho)
)

cat("Hold-out realized volatility (standard deviation of returns):\n")
print(backtest_vol, digits = 6)

#-----------------------------------------------
# 9.6. VaR 99% backtesting (threshold from in-sample strategy returns)
#-----------------------------------------------
cat("\nComputing simple 1-day VaR(99%) for portfolios (Normal assumption)...\n")

alpha_conf <- 0.99
p_tail <- 1 - alpha_conf
z_alpha <- qnorm(p_tail)

mu_dcc_ins <- mean(ret_dcc_ins)
sd_dcc_ins <- sd(ret_dcc_ins)
mu_static_ins <- mean(ret_static_ins)
sd_static_ins <- sd(ret_static_ins)

VaR_dcc_99 <- mu_dcc_ins + z_alpha * sd_dcc_ins
VaR_static_99 <- mu_static_ins + z_alpha * sd_static_ins

viol_dcc <- (ret_dcc_ho < VaR_dcc_99)
viol_static <- (ret_static_ho < VaR_static_99)

n_viol_dcc <- sum(viol_dcc, na.rm = TRUE)
n_viol_static <- sum(viol_static, na.rm = TRUE)
rate_viol_dcc <- n_viol_dcc / ho
rate_viol_static <- n_viol_static / ho

backtest_VaR <- data.frame(
  Model = c("DCC GMV", "Static GMV"),
  N_obs = ho,
  N_violations = c(n_viol_dcc, n_viol_static),
  Violation_rate = c(rate_viol_dcc, rate_viol_static),
  Expected_rate = 0.01
)

cat("\nHold-out VaR 99% violation summary:\n")
print(backtest_VaR, digits = 6)

#-----------------------------------------------
# 9.7. Γραφήματα hold-out (πιο καθαρά)
#-----------------------------------------------
par(mfrow = c(3, 2), mar = c(3.5, 4, 2, 1), oma = c(0, 0, 2, 0))
for (j in 1:k) {
  plot(
    dates_ho, W_dcc_ho[, j],
    type = "l", lwd = 2, col = line_cols[j],
    main = paste0(symbols[j], " (hold-out)"),
    xlab = "Date", ylab = "Weight"
  )
  lines(dates_ho, W_static_ho[, j], lwd = 1.5, lty = 2, col = "gray40")
  box()
}
plot.new()
legend(
  "center",
  legend = c("DCC GMV", "Static GMV"),
  lty = c(1, 2), lwd = c(2, 1.5),
  col = c("black", "gray40"),
  bty = "n", cex = 1
)
mtext("Hold-Out Portfolio Weights by Asset", outer = TRUE, cex = 1.1, font = 2)
par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))

cum_dcc_ho <- cumsum(ret_dcc_ho)
cum_static_ho <- cumsum(ret_static_ho)

plot(
  dates_ho, cum_dcc_ho,
  type = "l", lwd = 2, col = "black",
  main = "Hold-Out Cumulative Returns: DCC GMV vs Static GMV",
  xlab = "Date", ylab = "Cumulative Log Return"
)
lines(dates_ho, cum_static_ho, lwd = 2, lty = 2, col = "gray40")
legend(
  "topleft",
  legend = c("DCC GMV", "Static GMV"),
  lty = c(1, 2), lwd = c(2, 2),
  col = c("black", "gray40"),
  bty = "n"
)
box()

#-----------------------------------------------
# 9.8. Συμπεράσματα
#-----------------------------------------------
cat("\n========== INTERPRETATION ==========\n")
cat("1. Σύγκριση πραγματοποιηθείσας μεταβλητότητας (Realized_SD):\n")
cat("   - Το μοντέλο με τη μικρότερη τιμή είναι προτιμότερο (ελαχιστοποίηση ρίσκου).\n")
cat("2. Σύγκριση ποσοστού παραβιάσεων VaR:\n")
cat("   - Ιδανικά κοντά στο 1% (Expected_rate).\n")
cat("   - Πολύ χαμηλό ποσοστό → υπερσυντηρητικό μοντέλο (υπερεκτίμηση ρίσκου).\n")
cat("   - Πολύ υψηλό ποσοστό → υποεκτίμηση ρίσκου (επικίνδυνο).\n")
cat("3. Επιλογή καλύτερου μοντέλου:\n")
if (sd_dcc_ho < sd_static_ho) {
  cat("   - Το DCC GMV πετυχαίνει χαμηλότερη μεταβλητότητα out-of-sample.\n")
} else {
  cat("   - Το Static GMV πετυχαίνει χαμηλότερη μεταβλητότητα out-of-sample.\n")
}

############################################
# Presentation Block: Summary Tables & Plots
# (διορθωμένο – χωρίς σφάλματα)
############################################

cat("\n========== SUMMARY: UNIVARIATE (Tasks 2–7) ==========\n")

if (exists("results_table")) {
  cat("\n1) AR(1)-GARCH(1,1) parameters (True vs MLE):\n")
  print(results_table, digits = 6)
} else {
  cat("results_table not found. Run Task 2 first.\n")
}

if (exists("IC_task4")) {
  cat("\n2) Information criteria: GARCH vs EGARCH vs GJR (Normal errors):\n")
  print(IC_task4, digits = 6)
} else {
  cat("IC_task4 not found. Run Task 4 first.\n")
}

if (exists("sigma2_comparison") && exists("sigma2_cmp_egarch") && exists("sigma2_cmp_gjr")) {
  vol_fit_summary <- rbind(
    "GARCH(1,1)"     = sigma2_comparison,
    "EGARCH(1,1)"    = sigma2_cmp_egarch,
    "GJR-GARCH(1,1)" = sigma2_cmp_gjr
  )
  cat("\n3) Fit to true sigma^2 (correlation, RMSE, MAE):\n")
  print(vol_fit_summary, digits = 6)
} else {
  cat("Sigma^2 comparison objects not found.\n")
}

if (exists("IC_task7_manual")) {
  cat("\n4) IC comparison: Normal vs Skewed-t (Task 7):\n")
  print(IC_task7_manual, digits = 6)
} else if (exists("IC_task7")) {
  cat("\n4) IC comparison: Normal vs Skewed-t (Task 7):\n")
  print(IC_task7, digits = 6)
} else {
  cat("IC_task7 not found.\n")
}

cat("\n========== SUMMARY: VaR & Early Stopping (Tasks 5–6) ==========\n")

if (exists("VaR_backtest")) {
  cat("\n5) VaR(99%) violations: GARCH vs EGARCH vs GJR (Task 5):\n")
  print(VaR_backtest, digits = 6)
} else {
  cat("VaR_backtest not found.\n")
}

if (exists("VaR_early_compare")) {
  cat("\n6) VaR(99%) violations: Full vs Early-stopped (Task 6):\n")
  print(VaR_early_compare, digits = 6)
} else if (exists("comparison_table")) {
  cat("\n6) VaR(99%) violations: Full vs Early-stopped (Task 6):\n")
  print(comparison_table, digits = 6)
} else {
  cat("VaR early stopping results not found.\n")
}

cat("\n========== SUMMARY: MULTIVARIATE (Tasks 8–9) ==========\n")

if (exists("vol_full")) {
  cat("\n7) Full-sample realized volatility of portfolios (Task 8):\n")
  print(vol_full, digits = 6)
} else {
  cat("vol_full not found.\n")
}

if (exists("backtest_vol")) {
  cat("\n8) Hold-out realized volatility of portfolios (Task 9):\n")
  print(backtest_vol, digits = 6)
} else {
  cat("backtest_vol not found.\n")
}

if (exists("backtest_VaR")) {
  cat("\n9) Hold-out VaR(99%) violations: DCC vs Static GMV (Task 9):\n")
  print(backtest_VaR, digits = 6)
} else {
  cat("backtest_VaR not found.\n")
}

############################################################
# REPLACE YOUR CURRENT PLOTS-FOR-PRESENTATION SECTION
# (from: cat("\n========== PLOTS FOR PRESENTATION ==========\n"))
# (to the end of file)
############################################################

cat("\n========== PLOTS FOR PRESENTATION ==========\n")

# Plot A: True vs Estimated sigma^2 (Task 2)
if (exists("sigma2_true") && exists("sigma2_hat")) {
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  plot(
    sigma2_true,
    type = "l", lwd = 1.8,
    main = "True vs Estimated sigma^2 (AR(1)-GARCH)",
    xlab = "Time", ylab = expression(sigma[t]^2)
  )
  lines(sigma2_hat, lty = 2, lwd = 1.8, col = "gray40")
  legend(
    "topright",
    legend = c("True", "Estimated"),
    col = c("black", "gray40"),
    lty = c(1, 2), lwd = 1.8,
    bty = "n"
  )
  box()
  
  plot(
    sigma2_true, sigma2_hat,
    pch = 16, cex = 0.35,
    xlab = expression("True " * sigma[t]^2),
    ylab = expression("Estimated " * hat(sigma)[t]^2),
    main = "Estimated vs True sigma^2"
  )
  abline(0, 1, lty = 2, lwd = 1.8, col = "gray40")
  box()
  par(mfrow = c(1, 1))
} else {
  cat("Sigma2 objects missing – skip plot A.\n")
}

# Plot B: GMV weights by asset (all 5 assets in small multiples)
if (exists("W_dcc") && exists("w_static") && exists("dates")) {
  if (!exists("line_cols")) {
    line_cols <- c("black", "steelblue4", "firebrick3", "darkgreen", "goldenrod3")
  }
  
  par(mfrow = c(3, 2), mar = c(3.5, 4, 2, 1), oma = c(0, 0, 2, 0))
  for (j in 1:ncol(W_dcc)) {
    plot(
      dates, W_dcc[, j],
      type = "l", lwd = 2, col = line_cols[j],
      main = colnames(W_dcc)[j],
      xlab = "Date", ylab = "Weight"
    )
    abline(h = w_static[j], lty = 2, lwd = 1.5, col = "gray40")
    box()
  }
  plot.new()
  legend(
    "center",
    legend = c("DCC weight", "Static weight"),
    lty = c(1, 2), lwd = c(2, 1.5),
    col = c("black", "gray40"),
    bty = "n"
  )
  mtext("GMV Weights by Asset", outer = TRUE, cex = 1.1, font = 2)
  par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))
} else {
  cat("W_dcc or w_static or dates missing – skip plot B.\n")
}

cat("\nSummary tables and plots created. Use them in your slides/report.\n")

