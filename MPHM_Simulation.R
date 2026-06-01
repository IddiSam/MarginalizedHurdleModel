# =============================================================================
# Standalone Simulation Study
# Model  : Marginalised Poisson Hurdle Model (MPHM)
# Paper  : "Marginalised Poisson Hurdle Model for Cross-Sectional Count Data
#           with Excess Zeros"
# Author : Fred Fosu Agyarko
#          Department of Statistics and Actuarial Science, University of Ghana
#
# Simulation Design:
#   n      in {100, 250, 500, 1000}
#   pi     in {0.2, 0.4, 0.6, 0.8}   (structural zero probability)
#   R      = 200 replications per scenario
#   Seed   = 2024
#
# True parameters (fixed across all scenarios):
#   alpha  = (qlogis(pi), 0.4)        [zero component]
#   beta   = (1.2, 0.3)               [count component]
#
# Metrics: Bias, Variance, RMSE, Coverage (95% Wald CI), SE Ratio
#
# Connector equation (eq. 11*):
#   mu = (1 - pi) * lambda / (1 - exp(-lambda))
#   lambda is recovered numerically via uniroot() at each evaluation.
# =============================================================================


# =============================================================================
# SECTION 1: Connector equation
# Solve lambda > 0 given (mu, pi) from:
#   (1 - pi) * lambda / (1 - exp(-lambda)) = mu
# =============================================================================

solve_lambda <- function(mu, pi_val) {
  # A solution exists if and only if mu > (1 - pi_val).
  # The RHS approaches (1 - pi) as lambda -> 0+ and grows without bound,
  # so the equation has a unique positive root whenever the constraint holds.
  if (mu <= (1 - pi_val) + 1e-10) return(NA_real_)

  f <- function(lam) (1 - pi_val) * lam / (1 - exp(-lam)) - mu

  suppressWarnings(
    tryCatch(
      uniroot(f, interval = c(1e-8, 1e4), tol = 1e-10)$root,
      error = function(e) NA_real_
    )
  )
}


# =============================================================================
# SECTION 2: Log-likelihood
#
# Model links:
#   logit(pi_i) = x_i' alpha   =>  pi_i = plogis(x_i' alpha)
#   log(mu_i)   = x_i' beta    =>  mu_i = exp(x_i' beta)
#   lambda_i    recovered from connector (Section 1)
#
# PMF:
#   P(Y = 0)  = pi_i
#   P(Y = y)  = (1-pi_i) * exp(-lam)*lam^y / (y! * (1-exp(-lam))),  y >= 1
# =============================================================================

mphm_loglik <- function(params, Y, X) {
  p    <- ncol(X)
  pi_v <- as.numeric(plogis(X %*% params[1:p]))
  mu_v <- as.numeric(exp(X %*% params[(p + 1):(2 * p)]))
  ll   <- numeric(length(Y))

  for (i in seq_along(Y)) {
    if (Y[i] == 0) {
      ll[i] <- log(pi_v[i] + 1e-300)
    } else {
      lam <- solve_lambda(mu_v[i], pi_v[i])
      if (is.na(lam) || lam <= 0) { ll[i] <- -1e10; next }
      ll[i] <- log(1 - pi_v[i] + 1e-300) - lam +
               Y[i] * log(lam) - lfactorial(Y[i]) -
               log(1 - exp(-lam) + 1e-300)
    }
  }
  sum(ll)
}


# =============================================================================
# SECTION 3: MLE fitting via BFGS
# Returns NULL if optimisation fails or Hessian is not positive definite.
# =============================================================================

fit_mphm <- function(Y, X, start = NULL) {
  p <- ncol(X)
  if (is.null(start)) start <- rep(0, 2 * p)

  fit <- tryCatch(
    optim(
      start,
      function(par) -mphm_loglik(par, Y, X),
      method  = "BFGS",
      hessian = TRUE,
      control = list(maxit = 2000, reltol = 1e-12)
    ),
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

  p_names <- if (!is.null(colnames(X))) colnames(X) else paste0("X", seq_len(p))

  estimates <- data.frame(
    Parameter = c(paste0("alpha[", p_names, "]"),
                  paste0("beta[",  p_names, "]")),
    Estimate  = fit$par,
    Std.Error = sqrt(diag(vcov_mat)),
    z.value   = fit$par / sqrt(diag(vcov_mat)),
    p.value   = 2 * pnorm(-abs(fit$par / sqrt(diag(vcov_mat)))),
    row.names = NULL
  )

  list(
    estimates = estimates,
    logLik    = -fit$value,
    AIC       = 2 * (2 * p) - 2 * (-fit$value),
    vcov      = vcov_mat,
    fit       = fit
  )
}


# =============================================================================
# SECTION 4: Simulation study
#
# For each (pi, n) combination:
#   1. Generate R = 200 datasets from the MPHM with true parameters.
#   2. Fit the MPHM to each dataset via BFGS MLE.
#   3. Compute Bias, Variance, RMSE, 95% Wald coverage, SE Ratio.
# =============================================================================

run_mphm_simulation <- function(
    n_vec     = c(100, 250, 500, 1000),
    pi_vec    = c(0.2, 0.4, 0.6, 0.8),
    R         = 200,
    beta_true = c(1.2, 0.3),
    alpha1    = 0.4,
    seed      = 2024
) {
  set.seed(seed)

  pnames  <- c("alpha0", "alpha1", "beta0", "beta1")
  results <- list()
  idx     <- 0
  total   <- length(pi_vec) * length(n_vec)

  cat(sprintf("\n%s\n", strrep("=", 60)))
  cat(sprintf("MPHM Simulation Study  |  R = %d  |  seed = %d\n", R, seed))
  cat(sprintf("True beta:   (%s)\n", paste(beta_true, collapse = ", ")))
  cat(sprintf("True alpha1: %s\n",   alpha1))
  cat(sprintf("%s\n\n", strrep("=", 60)))

  for (pi_t in pi_vec) {
    # alpha0 chosen so that plogis(alpha0) = pi_t
    alpha_true <- c(qlogis(pi_t), alpha1)
    theta_true <- c(alpha_true, beta_true)

    for (n in n_vec) {
      idx <- idx + 1
      cat(sprintf("  [%2d/%d]  pi = %.1f  |  n = %4d  ...",
                  idx, total, pi_t, n))

      est_mat <- matrix(NA_real_, R, 4)
      se_mat  <- matrix(NA_real_, R, 4)

      for (r in seq_len(R)) {

        # -- Generate data --------------------------------------------------
        x    <- rnorm(n)
        X    <- cbind(1, x)
        pi_v <- as.numeric(plogis(X %*% alpha_true))
        mu_v <- as.numeric(exp(X %*% beta_true))

        # Invert connector to get lambda_i for every observation
        lam_v <- as.numeric(
          mapply(solve_lambda, mu = mu_v, pi_val = pi_v)
        )

        # Hurdle Poisson:
        #   Y_i = 0             with probability pi_i
        #   Y_i ~ ZTP(lambda_i) otherwise  [inverse-CDF method]
        Y <- ifelse(
          runif(n) < pi_v,
          0L,
          sapply(lam_v, function(lam) {
            lam <- max(lam, 1e-6)
            qpois(runif(1, exp(-lam), 1), lam)
          })
        )

        # -- Fit MPHM -------------------------------------------------------
        fit <- fit_mphm(Y, X)
        if (!is.null(fit)) {
          est_mat[r, ] <- fit$estimates$Estimate
          se_mat[r,  ] <- fit$estimates$Std.Error
        }

      }  # end replications

      # -- Compute metrics --------------------------------------------------
      keep <- complete.cases(est_mat)
      em   <- est_mat[keep, , drop = FALSE]
      sm   <- se_mat[keep,  , drop = FALSE]
      cat(sprintf("  converged %d/%d\n", sum(keep), R))

      rows <- lapply(seq_along(pnames), function(j) {
        bias <- mean(em[, j]) - theta_true[j]
        vv   <- var(em[, j])
        lo   <- em[, j] - 1.96 * sm[, j]
        hi   <- em[, j] + 1.96 * sm[, j]
        data.frame(
          n        = n,
          pi       = pi_t,
          param    = pnames[j],
          true     = theta_true[j],
          bias     = round(bias, 5),
          variance = round(vv, 5),
          rmse     = round(sqrt(bias^2 + vv), 5),
          coverage = round(mean(lo <= theta_true[j] & theta_true[j] <= hi), 4),
          se_ratio = round(mean(sm[, j]) / sd(em[, j]), 4),
          n_conv   = sum(keep),
          stringsAsFactors = FALSE
        )
      })
      results[[idx]] <- do.call(rbind, rows)

    }  # end n loop
  }    # end pi loop

  res <- do.call(rbind, results)

  # -- Print formatted summary tables ---------------------------------------
  for (metric in c("bias", "rmse", "coverage", "se_ratio")) {
    label <- switch(metric,
      bias     = "BIAS  (ideal -> 0)",
      rmse     = "RMSE  (decreases with n, confirming consistency)",
      coverage = "COVERAGE PROBABILITY  (nominal = 0.95)",
      se_ratio = "SE RATIO  mean(SE) / sd(estimates)  (ideal = 1.00)"
    )
    cat(sprintf("\n%s\n-- %s --\n%s\n",
                strrep("-", 60), label, strrep("-", 60)))
    cat(sprintf("%-6s  %-8s", "pi", "param"))
    for (n in n_vec) cat(sprintf("  n=%-6d", n))
    cat("\n")
    for (pi_t in pi_vec) {
      for (param in pnames) {
        sub <- res[res$pi == pi_t & res$param == param, ]
        cat(sprintf("%-6.1f  %-8s", pi_t, param))
        for (n in n_vec) {
          v <- sub[[metric]][sub$n == n]
          if (metric == "bias") cat(sprintf("  %+8.4f", v))
          else                  cat(sprintf("  %8.4f",  v))
        }
        cat("\n")
      }
    }
  }

  # sqrt(n) x RMSE confirms sqrt(n)-consistency of the estimator
  cat(sprintf("\n%s\n-- sqrt(n) x RMSE  (stabilises to a constant -> sqrt(n)-consistent) --\n%s\n",
              strrep("-", 60), strrep("-", 60)))
  cat(sprintf("%-6s  %-8s", "pi", "param"))
  for (n in n_vec) cat(sprintf("  n=%-6d", n))
  cat("\n")
  for (pi_t in pi_vec) {
    for (param in pnames) {
      sub <- res[res$pi == pi_t & res$param == param, ]
      cat(sprintf("%-6.1f  %-8s", pi_t, param))
      for (n in n_vec) cat(sprintf("  %8.4f", sub$rmse[sub$n == n] * sqrt(n)))
      cat("\n")
    }
  }

  invisible(res)
}


# =============================================================================
# SECTION 5: Run simulation and save results
# =============================================================================

sim_results <- run_mphm_simulation(
  n_vec     = c(100, 250, 500, 1000),
  pi_vec    = c(0.2, 0.4, 0.6, 0.8),
  R         = 200,
  beta_true = c(1.2, 0.3),
  alpha1    = 0.4,
  seed      = 2024
)

write.csv(sim_results, "simulation_results_MPHM.csv", row.names = FALSE)

cat("\n\nResults saved to simulation_results_MPHM.csv\n")
cat(sprintf("Scenarios  : %d\n",
            length(unique(paste(sim_results$pi, sim_results$n)))))
cat(sprintf("Total rows : %d  (%d params x %d scenarios)\n",
            nrow(sim_results),
            length(unique(sim_results$param)),
            length(unique(paste(sim_results$pi, sim_results$n)))))
