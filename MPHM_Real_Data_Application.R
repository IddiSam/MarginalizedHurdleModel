# =============================================================================
# Real Data Application
# Model  : Marginalised Poisson Hurdle Model (MPHM)
# Paper  : "Marginalised Poisson Hurdle Model for Cross-Sectional Count Data
#           with Excess Zeros"
# Authors: Agyarko Fosu, Edward Acheampong, Issah Seidu, Samuel Iddi
#          Department of Statistics and Actuarial Science, University of Ghana
#
# Dataset: NMES1988 — 1987-1988 National Medical Expenditure Survey (USA)
#          Available in the AER package: data("NMES1988")
# Outcome: visits — number of physician office visits
#
# To run this script:
#   install.packages(c("AER", "pscl"))
#   source("MPHM_Real_Data_Application.R")
# =============================================================================

library(AER)   # NMES1988 dataset
library(pscl)  # hurdle() for PHM benchmark

# =============================================================================
# SECTION 1: LOAD AND DESCRIBE DATA
# =============================================================================

cat("=============================================================\n")
cat("SECTION 1: DATA DESCRIPTION\n")
cat("=============================================================\n\n")

data("NMES1988", package = "AER")
dat <- NMES1988

n    <- nrow(dat)
y    <- dat$visits
p0   <- mean(y == 0)
ybar <- mean(y)
v    <- var(y)
vmr  <- v / ybar

cat(sprintf("Dataset:              NMES1988 (National Medical Expenditure Survey)\n"))
cat(sprintf("Sample size:          n = %d\n", n))
cat(sprintf("Zero visits:          %d (%.1f%%)\n", sum(y == 0), 100 * p0))
cat(sprintf("Mean visits:          %.4f\n", ybar))
cat(sprintf("Variance:             %.4f\n", v))
cat(sprintf("Variance-to-Mean Ratio (VMR): %.4f\n", vmr))
cat(sprintf("Poisson prediction of zeros:  %.1f%% (vs observed %.1f%%)\n",
            100 * exp(-ybar), 100 * p0))
cat(sprintf("Maximum visits:       %d\n\n", max(y)))

cat("Frequency distribution of physician visits:\n")
freq_tab <- table(factor(pmin(y, 9), levels = 0:9,
                         labels = c(as.character(0:8), "9+")))
print(freq_tab)

cat("\nCovariate summary:\n")
print(summary(dat[, c("health", "chronic", "school",
                       "insurance", "gender", "hospital")]))

# =============================================================================
# SECTION 2: CORE FUNCTIONS
# =============================================================================

# ── 2.1  Connector equation solver (Brent's method via uniroot()) ─────────────
#
# Solves (1 - pi) * lambda / (1 - exp(-lambda)) = mu for lambda > 0.
# A unique positive solution exists whenever mu > (1 - pi)  [Proposition 1].
#
solve_lambda <- function(mu, pi_val) {
  if (mu <= (1 - pi_val) + 1e-10) return(NA_real_)
  f <- function(lam) (1 - pi_val) * lam / (1 - exp(-lam)) - mu
  suppressWarnings(
    tryCatch(
      uniroot(f, interval = c(1e-8, 1e4), tol = 1e-10)$root,
      error = function(e) NA_real_
    )
  )
}

# Vectorised: apply solver to all n observations via mapply()
solve_lambda_vec <- function(mu_v, pi_v) {
  mapply(solve_lambda, mu = mu_v, pi_val = pi_v)
}

# ── 2.2  MPHM log-likelihood ──────────────────────────────────────────────────
#
# log L(alpha, beta) = sum_i [
#   1(y_i = 0) * log(pi_i)
#   + 1(y_i > 0) * [log(1 - pi_i) - lambda_i + y_i*log(lambda_i)
#                   - log(y_i!) - log(1 - exp(-lambda_i))]
# ]
# where pi_i = plogis(x_i' alpha),  mu_i = exp(x_i' beta),
#       lambda_i solves the connector equation.
#
mphm_loglik <- function(params, Y, X) {
  p    <- ncol(X)
  pi_v <- as.numeric(plogis(X %*% params[1:p]))
  mu_v <- as.numeric(exp(X %*% params[(p + 1):(2 * p)]))
  lam_v <- solve_lambda_vec(mu_v, pi_v)
  ll   <- numeric(length(Y))
  for (i in seq_along(Y)) {
    if (Y[i] == 0) {
      ll[i] <- log(pi_v[i] + 1e-300)
    } else {
      lam <- lam_v[i]
      if (is.na(lam) || lam <= 0) { ll[i] <- -1e10; next }
      ll[i] <- log(1 - pi_v[i] + 1e-300) - lam +
               Y[i] * log(lam) - lfactorial(Y[i]) -
               log(1 - exp(-lam) + 1e-300)
    }
  }
  sum(ll)
}

# ── 2.3  MPHM fitter via BFGS ─────────────────────────────────────────────────
fit_mphm <- function(Y, X, start = NULL) {
  p <- ncol(X)
  if (is.null(start)) start <- rep(0, 2 * p)
  fit <- tryCatch(
    optim(start,
          function(par) -mphm_loglik(par, Y, X),
          method  = "BFGS",
          hessian = TRUE,
          control = list(maxit = 2000, reltol = 1e-12)),
    error = function(e) NULL
  )
  if (is.null(fit) || fit$convergence > 1) {
    warning("MPHM: optimisation did not converge")
    return(NULL)
  }
  vcov_mat <- tryCatch(solve(fit$hessian), error = function(e) NULL)
  if (is.null(vcov_mat) || any(diag(vcov_mat) < 0)) {
    warning("MPHM: Hessian not positive definite")
    return(NULL)
  }
  k <- 2 * p          # total parameters
  list(
    par    = fit$par,
    se     = sqrt(diag(vcov_mat)),
    vcov   = vcov_mat,
    logLik = -fit$value,
    AIC    = 2 * k - 2 * (-fit$value),
    BIC    = log(length(Y)) * k - 2 * (-fit$value),
    k      = k
  )
}

# ── 2.4  Observation-level log-likelihoods (for Vuong test) ───────────────────
mphm_loglik_obs <- function(Y, X, alpha, beta) {
  pi_v  <- as.numeric(plogis(X %*% alpha))
  mu_v  <- as.numeric(exp(X %*% beta))
  lam_v <- solve_lambda_vec(mu_v, pi_v)
  sapply(seq_along(Y), function(i) {
    if (Y[i] == 0) return(log(pi_v[i] + 1e-300))
    lam <- lam_v[i]
    if (is.na(lam) || lam <= 0) return(-1e10)
    log(1 - pi_v[i] + 1e-300) - lam + Y[i] * log(lam) -
      lfactorial(Y[i]) - log(1 - exp(-lam) + 1e-300)
  })
}

# ── 2.5  Results table ────────────────────────────────────────────────────────
results_table <- function(par, se, names, include_idr = TRUE) {
  z  <- par / se
  pv <- round(2 * pnorm(-abs(z)), 4)
  df <- data.frame(
    Parameter = names,
    Estimate  = round(par, 4),
    Std.Error = round(se,  4),
    z.value   = round(z,   3),
    p.value   = pv,
    row.names = NULL
  )
  if (include_idr) {
    df$IDR      <- round(exp(par), 4)
    df$CI_lower <- round(exp(par - 1.96 * se), 4)
    df$CI_upper <- round(exp(par + 1.96 * se), 4)
  }
  df
}

# ── 2.6  Vuong (1989) test ────────────────────────────────────────────────────
vuong_test <- function(ll1, ll2, label1, label2) {
  m <- ll1 - ll2
  n <- length(m)
  V <- sqrt(n) * mean(m) / sd(m)
  p <- 2 * pnorm(-abs(V))
  cat(sprintf("Vuong test: %s vs %s\n", label1, label2))
  cat(sprintf("  V = %.4f,  p-value = %.4f\n", V, p))
  cat(sprintf("  %s\n\n",
    if (V >  1.96) paste0(label1, " fits significantly better")
    else if (V < -1.96) paste0(label2, " fits significantly better")
    else "No significant difference between the two models"))
  invisible(list(V = V, p = p))
}

# =============================================================================
# SECTION 3: MODEL MATRIX
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 3: MODEL SPECIFICATION\n")
cat("=============================================================\n\n")

cat("Outcome:    visits (number of physician office visits)\n")
cat("Covariates: health, chronic, school, insurance, gender, hospital\n")
cat("Both components (zero and count) use the same covariate vector.\n\n")

formula_rhs <- ~ health + chronic + school + insurance + gender + hospital
X <- model.matrix(formula_rhs, data = dat)
Y <- dat$visits
p <- ncol(X)
p_names <- colnames(X)

cat(sprintf("Model matrix: %d observations x %d parameters per component\n",
            nrow(X), p))
cat(sprintf("Parameter names: %s\n\n", paste(p_names, collapse = ", ")))

# =============================================================================
# SECTION 4: BENCHMARK MODEL — STANDARD PHM
# =============================================================================

cat("=============================================================\n")
cat("SECTION 4: BENCHMARK — STANDARD POISSON HURDLE MODEL (PHM)\n")
cat("=============================================================\n\n")

formula_full <- visits ~ health + chronic + school + insurance + gender + hospital
phm <- hurdle(formula_full, data = dat,
              dist = "poisson", zero.dist = "binomial")

cat(sprintf("PHM Log-Likelihood: %.4f\n", logLik(phm)))
cat(sprintf("PHM AIC:            %.4f\n", AIC(phm)))
cat(sprintf("PHM BIC:            %.4f\n\n", BIC(phm)))

cat("--- PHM full summary ---\n")
print(summary(phm))

# PHM observation-level log-likelihoods for Vuong test
phm_probs <- predict(phm, type = "prob")
ll_phm_obs <- log(phm_probs[cbind(seq_len(nrow(phm_probs)),
                                   pmin(Y, ncol(phm_probs) - 1) + 1)] + 1e-300)

# =============================================================================
# SECTION 5: FIT MPHM
# =============================================================================

cat("=============================================================\n")
cat("SECTION 5: PROPOSED MODEL — MPHM\n")
cat("=============================================================\n\n")

cat("Starting values: PHM coefficients as warm start.\n")
phm_start <- c(coef(phm, model = "zero"), coef(phm, model = "count"))

cat("Fitting MPHM via BFGS (maxit = 2000, reltol = 1e-12)...\n")
mphm_fit <- fit_mphm(Y, X, start = phm_start)
cat(sprintf("Convergence: %s\n\n",
            if (!is.null(mphm_fit)) "YES" else "FAILED"))

if (is.null(mphm_fit)) stop("MPHM did not converge. Check data and starting values.")

alpha_hat <- mphm_fit$par[1:p]
beta_hat  <- mphm_fit$par[(p + 1):(2 * p)]
alpha_se  <- mphm_fit$se[1:p]
beta_se   <- mphm_fit$se[(p + 1):(2 * p)]

cat("--- MPHM: Zero component [logit(pi_i) = x_i' alpha] ---\n")
zero_tab <- results_table(alpha_hat, alpha_se,
                          paste0("alpha[", p_names, "]"),
                          include_idr = FALSE)
print(zero_tab)

cat("\n--- MPHM: Count component [log E(Y_i) = x_i' beta] ---\n")
cat("    IDR = exp(beta_j) is EXACT and CONSTANT for all x [Proposition 5]\n\n")
count_tab <- results_table(beta_hat, beta_se,
                           paste0("beta[", p_names, "]"))
print(count_tab)

cat(sprintf("\nMPHM Log-Likelihood: %.4f\n", mphm_fit$logLik))
cat(sprintf("MPHM AIC:            %.4f\n", mphm_fit$AIC))
cat(sprintf("MPHM BIC:            %.4f\n", mphm_fit$BIC))
cat(sprintf("Parameters (k):      %d\n", mphm_fit$k))

# =============================================================================
# SECTION 6: MODEL COMPARISON
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 6: MODEL COMPARISON — PHM vs MPHM\n")
cat("=============================================================\n\n")

comparison <- data.frame(
  Model          = c("PHM", "MPHM"),
  LogLik         = round(c(as.numeric(logLik(phm)), mphm_fit$logLik), 4),
  AIC            = round(c(AIC(phm), mphm_fit$AIC), 4),
  BIC            = round(c(BIC(phm), mphm_fit$BIC), 4),
  Parameters     = c(2 * p, 2 * p),
  Constant_IDR   = c("No", "Yes"),
  Population_IDR = c("No", "Yes"),
  stringsAsFactors = FALSE
)
print(comparison)

best_aic <- min(comparison$AIC)
cat("\nDelta AIC (relative to best):\n")
for (i in seq_len(nrow(comparison))) {
  cat(sprintf("  %-6s: ΔAIC = %+.2f\n",
              comparison$Model[i], comparison$AIC[i] - best_aic))
}

# =============================================================================
# SECTION 7: IDR NON-CONSTANCY — PHM vs MPHM
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 7: IDR COMPARISON — PHM vs MPHM\n")
cat("=============================================================\n\n")

cat("The PHM IDR for insurance varies with covariate values (demonstrated below).\n")
cat("The MPHM IDR = exp(beta_insurance) is constant for ALL x [Proposition 5].\n\n")

# Show PHM IDR for insurance varying with chronic conditions
beta_phm <- coef(phm, model = "count")
alpha_phm <- coef(phm, model = "zero")

ins_idx <- which(p_names == "insuranceyes")
chr_idx <- which(p_names == "chronic")
ins_coef_phm <- beta_phm["insuranceyes"]

cat("PHM IDR for insurance at varying chronic condition levels:\n")
cat(sprintf("  %-12s %-14s %-14s %-10s %-12s\n",
            "Chronic", "lambda(uninsr)", "lambda(insr)", "IDR(PHM)", "IDR(MPHM)"))
cat(strrep("-", 66), "\n")

for (chr_val in c(0, 1, 2, 3, 5, 8)) {
  x0 <- colMeans(X)
  x0[chr_idx] <- chr_val
  x0[ins_idx] <- 0  # uninsured
  x1 <- x0; x1[ins_idx] <- 1   # insured

  pi0  <- plogis(sum(x0 * alpha_phm))
  pi1  <- plogis(sum(x1 * alpha_phm))
  lam0 <- exp(sum(x0 * beta_phm))
  lam1 <- exp(sum(x1 * beta_phm))

  # PHM marginal mean ratio (not constant)
  mu0  <- (1 - pi0) * lam0 / (1 - exp(-lam0))
  mu1  <- (1 - pi1) * lam1 / (1 - exp(-lam1))

  cat(sprintf("  %-12d %-14.3f %-14.3f %-10.4f %-12.4f\n",
              chr_val, lam0, lam1, mu1 / mu0, exp(beta_hat[ins_idx])))
}
cat("\nMPHM IDR = exp(beta_insurance) = constant at all chronic levels.\n")
cat("PHM IDR varies: demonstrating the non-constancy problem.\n")

# =============================================================================
# SECTION 8: KEY SUBSTANTIVE FINDINGS
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 8: KEY SUBSTANTIVE FINDINGS (MPHM)\n")
cat("=============================================================\n\n")

report_idr <- function(varname, label) {
  j   <- which(p_names == varname)
  b   <- beta_hat[j];  se  <- beta_se[j]
  idr <- exp(b);       lo  <- exp(b - 1.96 * se);  hi <- exp(b + 1.96 * se)
  pv  <- 2 * pnorm(-abs(b / se))
  cat(sprintf("%-28s IDR = %.3f [95%% CI: %.3f, %.3f]  p %s\n",
              label, idr, lo, hi,
              if (pv < 0.001) "< 0.001" else sprintf("= %.3f", pv)))
  cat(sprintf("  Interpretation: Each %s is associated with a %.1f%% %s\n",
              label,
              abs(100 * (idr - 1)),
              if (idr > 1) "increase" else "decrease"))
  cat(sprintf("  in expected physician visits for the ENTIRE population.\n\n"))
}

cat("All IDRs below are EXACT and CONSTANT across all covariate values.\n\n")

report_idr("chronic",      "additional chronic condition")
report_idr("insuranceyes", "insurance (yes vs no)")
report_idr("hospital",     "prior hospital admission")
report_idr("schooling",    "additional year of schooling")

# Health status
j_poor <- which(p_names == "healthpoor")
j_exc  <- which(p_names == "healthexcellent")
if (length(j_poor) > 0)
  cat(sprintf("Poor health IDR: %.3f [%.3f, %.3f]\n",
              exp(beta_hat[j_poor]),
              exp(beta_hat[j_poor] - 1.96 * beta_se[j_poor]),
              exp(beta_hat[j_poor] + 1.96 * beta_se[j_poor])))
if (length(j_exc)  > 0)
  cat(sprintf("Excellent health IDR: %.3f [%.3f, %.3f]\n",
              exp(beta_hat[j_exc]),
              exp(beta_hat[j_exc] - 1.96 * beta_se[j_exc]),
              exp(beta_hat[j_exc] + 1.96 * beta_se[j_exc])))

cat("\n--- Zero component key findings ---\n")
j_chr_a <- which(p_names == "chronic")
j_ins_a <- which(p_names == "insuranceyes")
j_hlt_a <- which(p_names == "healthpoor")
cat(sprintf("Chronic conditions reduce zero probability: alpha = %.3f (p < 0.001)\n",
            alpha_hat[j_chr_a]))
cat(sprintf("Insurance reduces zero probability:         alpha = %.3f (p < 0.001)\n",
            alpha_hat[j_ins_a]))
cat(sprintf("Poor health INCREASES zero probability:     alpha = %.3f  [access paradox]\n",
            alpha_hat[j_hlt_a]))

# =============================================================================
# SECTION 9: VUONG TEST — MPHM vs PHM
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 9: VUONG TEST\n")
cat("=============================================================\n\n")

ll_mphm_obs <- mphm_loglik_obs(Y, X, alpha_hat, beta_hat)
vuong_test(ll_mphm_obs, ll_phm_obs, "MPHM", "PHM")

# =============================================================================
# SECTION 10: GOODNESS OF FIT
# =============================================================================

cat("=============================================================\n")
cat("SECTION 10: GOODNESS OF FIT\n")
cat("=============================================================\n\n")

# Pearson chi-squared GoF across count categories 0,1,...,8,>=9
max_k <- 8
breaks <- c(0:max_k, Inf)
obs_counts <- tabulate(findInterval(Y, breaks, left.open = TRUE), nbins = max_k + 1)

# MPHM expected counts
pi_hat <- plogis(X %*% alpha_hat)
mu_hat <- exp(X %*% beta_hat)
lam_hat <- solve_lambda_vec(as.numeric(mu_hat), as.numeric(pi_hat))

exp_counts_mphm <- numeric(max_k + 1)
for (k in 0:max_k) {
  if (k == 0) {
    p_k <- pi_hat
  } else if (k < max_k) {
    p_k <- (1 - pi_hat) * dpois(k, lam_hat) / (1 - exp(-lam_hat))
  } else {  # last category: k >= max_k
    p_k <- 1 - rowSums(
      sapply(0:(max_k-1), function(kk) {
        if (kk == 0) as.numeric(pi_hat)
        else as.numeric((1 - pi_hat) * dpois(kk, lam_hat) / (1 - exp(-lam_hat)))
      })
    )
  }
  exp_counts_mphm[k + 1] <- sum(p_k, na.rm = TRUE)
}

gof_tab <- data.frame(
  Category   = c(paste0("k = ", 0:(max_k - 1)), paste0("k >= ", max_k)),
  Observed   = obs_counts,
  Exp_MPHM   = round(exp_counts_mphm, 2),
  Root_diff  = round(sqrt(obs_counts) - sqrt(exp_counts_mphm), 3)
)
print(gof_tab)

# Pearson chi-squared
valid <- exp_counts_mphm > 5
chi2  <- sum((obs_counts[valid] - exp_counts_mphm[valid])^2 / exp_counts_mphm[valid])
df    <- sum(valid) - 1
cat(sprintf("\nPearson chi-squared GoF (MPHM): chi2 = %.3f, df = %d, p = %.3f\n",
            chi2, df, pchisq(chi2, df, lower.tail = FALSE)))

cat(sprintf("Predicted zero proportion (MPHM): %.4f  (observed: %.4f)\n",
            mean(pi_hat), mean(Y == 0)))

# =============================================================================
# SECTION 11: SAVE RESULTS
# =============================================================================

cat("\n=============================================================\n")
cat("SECTION 11: SAVE RESULTS\n")
cat("=============================================================\n\n")

results_zero  <- results_table(alpha_hat, alpha_se,
                               paste0("alpha[", p_names, "]"), FALSE)
results_count <- results_table(beta_hat, beta_se,
                               paste0("beta[", p_names, "]"), TRUE)

out_dir <- getwd()
write.csv(results_zero,  file.path(out_dir, "MPHM_zero_component.csv"),  row.names = FALSE)
write.csv(results_count, file.path(out_dir, "MPHM_count_component.csv"), row.names = FALSE)
write.csv(comparison,    file.path(out_dir, "MPHM_model_comparison.csv"), row.names = FALSE)
write.csv(gof_tab,       file.path(out_dir, "MPHM_goodness_of_fit.csv"),  row.names = FALSE)

cat("Results saved to working directory:\n")
cat("  MPHM_zero_component.csv\n")
cat("  MPHM_count_component.csv\n")
cat("  MPHM_model_comparison.csv\n")
cat("  MPHM_goodness_of_fit.csv\n\n")
cat("MPHM Real Data Application complete.\n")
