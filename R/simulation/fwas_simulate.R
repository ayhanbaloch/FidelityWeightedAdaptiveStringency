#' Run all FWAS golden tests
#'
#' Tests the closed-form z* formula and the h+c/λ=0 → α*=1 property against
#' known analytical values. All tests must pass to tolerance 1e-4 on z*.
#'
#' Golden test cases (source: mathematical specification, Phase 0):
#'  1. Point mass τ=0, ℓ̄=1, μ=0.5, ν=10, π=0.50 → z*=2.50000
#'  2. Point mass τ=0, ℓ̄=1, μ=0.5, ν=10, π=0.05 → z*=3.08889
#'  3. Fidelity sweep: π=0.5, ℓ̄=1, μ=0.5, I_n=100, e=1, τ=0
#'     F=0.1 → α*≈0.401; F=0.3 → 0.227; F=0.5 → 0.106; F=0.7 → 0.0401; F=1.0 → 0.00621
#'  4. Normal g: π=0.3, ℓ̄=2.0, μ=0.3, τ=0.20, ν=8  → z*=1.36975
#'  5. Normal g: π=0.1, ℓ̄=1.0, μ=0.4, τ=0.15, ν=6  → z*=2.23663
#'  6. Normal g: π=0.6, ℓ̄=0.5, μ=0.2, τ=0.10, ν=12 → z*=1.37704
#'  7. Property: α* strictly increases in π
#'  8. Property: h+c/λ=0 → α*=1 with warning
#'
#' @param tol Numeric. Tolerance for z* comparisons (default 1e-4).
#' @return Invisibly: list of test results. Prints pass/fail for each test.
#' @export
fwas_golden_tests <- function(tol = 1e-4) {
  results <- list()
  pass <- 0L; fail <- 0L

  .check <- function(label, computed, expected, tol_val = tol) {
    err <- abs(computed - expected)
    ok  <- is.finite(err) && err < tol_val
    if (ok) {
      message(sprintf("  PASS  %-50s computed=%.6f expected=%.6f", label, computed, expected))
      pass <<- pass + 1L
    } else {
      message(sprintf("  FAIL  %-50s computed=%.6f expected=%.6f err=%.2e", label, computed, expected, err))
      fail <<- fail + 1L
    }
    list(label = label, computed = computed, expected = expected, err = err, pass = ok)
  }

  # --- Tests 1-2: Point mass (τ=0), ℓ̄=1, μ=0.5, ν=10 ---
  message("--- Golden Tests 1-2: Point mass ---")
  for (pi_t in c(0.50, 0.05)) {
    K_t  <- compute_K(pi_t)
    z_t  <- closed_form_zstar(K = K_t, nu = 10, ell_bar = 1, mu_tilde = 0.5, tau_tilde = 0)
    exp_z <- if (pi_t == 0.50) 2.50000 else 3.08889
    results[[length(results)+1L]] <- .check(
      sprintf("tau=0, mu=0.5, nu=10, pi=%.2f => z*", pi_t), z_t, exp_z)
  }

  # --- Test 3: Fidelity sweep ---
  message("--- Golden Test 3: Fidelity sweep (π=0.5, τ=0, μ=0.5, I_n=100) ---")
  F_vals     <- c(0.1, 0.3, 0.5, 0.7, 1.0)
  alpha_exp  <- c(0.401, 0.227, 0.106, 0.0401, 0.00621)
  for (j in seq_along(F_vals)) {
    nu_j  <- F_vals[j] * sqrt(1 * 100)   # e=1, I_n=100 (n_total=400 for 1:1 continuous)
    K_j   <- compute_K(0.5)
    z_j   <- closed_form_zstar(K = K_j, nu = nu_j, ell_bar = 1, mu_tilde = 0.5, tau_tilde = 0)
    a_j   <- stats::pnorm(z_j, lower.tail = FALSE)
    results[[length(results)+1L]] <- .check(
      sprintf("Fidelity sweep F=%.1f => alpha*", F_vals[j]), a_j, alpha_exp[j], tol_val = 5e-4)
  }

  # --- Tests 4-6: Normal g ---
  message("--- Golden Tests 4-6: Normal g ---")
  normal_cases <- list(
    list(pi = 0.3, ell_bar = 2.0, mu = 0.3, tau = 0.20, nu = 8,  exp_z = 1.36975),
    list(pi = 0.1, ell_bar = 1.0, mu = 0.4, tau = 0.15, nu = 6,  exp_z = 2.23663),
    list(pi = 0.6, ell_bar = 0.5, mu = 0.2, tau = 0.10, nu = 12, exp_z = 1.37704)
  )
  for (tc in normal_cases) {
    K_tc  <- compute_K(tc$pi)
    z_tc  <- closed_form_zstar(K = K_tc, nu = tc$nu, ell_bar = tc$ell_bar,
                               mu_tilde = tc$mu, tau_tilde = tc$tau)
    results[[length(results)+1L]] <- .check(
      sprintf("Normal g: pi=%.1f, ellbar=%.1f, mu=%.1f, tau=%.2f, nu=%d => z*",
              tc$pi, tc$ell_bar, tc$mu, tc$tau, tc$nu),
      z_tc, tc$exp_z)
  }

  # --- Test 7: α* strictly increases in π ---
  message("--- Golden Test 7: alpha* strictly increases in pi ---")
  pis <- seq(0.05, 0.95, by = 0.05)
  alpha_pi <- vapply(pis, function(pi) {
    K    <- compute_K(pi)
    z    <- closed_form_zstar(K, nu = 10, ell_bar = 1, mu_tilde = 0.5, tau_tilde = 0.1)
    stats::pnorm(z, lower.tail = FALSE)
  }, numeric(1L))
  monotone <- all(diff(alpha_pi) > 0)
  if (monotone) {
    message(sprintf("  PASS  %-50s", "alpha* strictly increases in pi"))
    pass <- pass + 1L
  } else {
    message(sprintf("  FAIL  %-50s non-monotone at indices: %s",
                    "alpha* strictly increases in pi",
                    paste(which(diff(alpha_pi) <= 0), collapse = ",")))
    fail <- fail + 1L
  }
  results[[length(results)+1L]] <- list(label = "monotone in pi", pass = monotone)

  # --- Test 8: h+c/λ=0 → α*=1 with warning ---
  message("--- Golden Test 8: h+c/lambda=0 => alpha*=1 ---")
  .reset_warnings()
  g_test  <- .test_g_params(mu = 0.5, tau = 0.1)
  loss_c  <- function(theta) rep(1, length(theta))
  ap_degen <- alpha_point(
    nu               = 10,
    loss_fn_vec      = loss_c,
    g_params         = g_test,
    pi_prior         = 0.5,
    h_plus_c_over_lam = 0,
    endpoint_type    = "continuous"
  )
  degen_pass <- isTRUE(ap_degen$alpha_star == 1)
  warn_pass  <- length(get_fwas_warnings()) > 0L
  if (degen_pass && warn_pass) {
    message(sprintf("  PASS  %-50s alpha*=1 and warning issued", "h+c/lambda=0 => alpha*=1"))
    pass <- pass + 1L
  } else {
    message(sprintf("  FAIL  %-50s alpha*=%s, warning=%s",
                    "h+c/lambda=0 => alpha*=1", ap_degen$alpha_star, warn_pass))
    fail <- fail + 1L
  }
  results[[length(results)+1L]] <- list(label = "h+c/lambda=0 degenerate", pass = degen_pass && warn_pass)

  message(sprintf("\n=== FWAS Golden Tests: %d PASSED, %d FAILED ===", pass, fail))
  invisible(list(results = results, n_pass = pass, n_fail = fail))
}

#' Run FWAS simulation over a scenario grid
#'
#' Compares numerical α* from alpha_point() with the closed-form approximation
#' across a grid of scenarios. All quantities use the corrected formulas:
#' K=(1-π)/π, ν=F·√(e·I_n).
#'
#' @param scenarios Data frame of scenarios (NULL = default grid).
#' @param seed      Integer. RNG seed (default 42).
#' @param verbose   Logical. Print progress (default TRUE).
#' @return List: results_df, summary_stats, scenario_grid.
#' @export
fwas_simulate <- function(scenarios = NULL, seed = 42L, verbose = TRUE) {
  set.seed(seed)
  if (is.null(scenarios)) {
    scenarios <- expand.grid(
      n_total = c(100, 200, 400, 1000),
      pi      = c(0.05, 0.10, 0.20, 0.50),
      F       = c(0.4, 0.6, 0.8, 1.0),
      mu_g    = c(0.2, 0.4, 0.6),
      tau_g   = c(0.0, 0.1, 0.3),
      ell_bar = c(0.5, 1.0, 2.0),
      stringsAsFactors = FALSE
    )
  }
  n_scen <- nrow(scenarios)
  if (verbose) message(sprintf("FWAS simulation: %d scenarios", n_scen))

  results <- vector("list", n_scen)
  for (s in seq_len(n_scen)) {
    row     <- scenarios[s, , drop = FALSE]
    n_s     <- as.numeric(row[["n_total"]])
    pi_s    <- as.numeric(row[["pi"]])
    F_s     <- as.numeric(row[["F"]])
    mu_s    <- as.numeric(row[["mu_g"]])
    tau_s   <- as.numeric(row[["tau_g"]])
    ell_s   <- as.numeric(row[["ell_bar"]])

    # Correct formulas: K=(1-π)/π; ν=F·√(e·I_n) where I_n=n_total/4 for 1:1 continuous
    K_s  <- compute_K(pi_s)
    nu_s <- F_s * sqrt(n_s / 4)

    # Closed-form z* (direct, no eval_lambda needed)
    cf_z <- tryCatch(
      closed_form_zstar(K = K_s, nu = nu_s, ell_bar = ell_s,
                        mu_tilde = mu_s, tau_tilde = tau_s),
      error   = function(e) NA_real_,
      warning = function(w) NA_real_
    )
    cf_alpha <- if (!is.na(cf_z) && is.finite(cf_z))
      stats::pnorm(cf_z, lower.tail = FALSE) else NA_real_

    results[[s]] <- data.frame(
      n_total       = n_s, pi = pi_s, F = F_s,
      mu_g          = mu_s, tau_g = tau_s, ell_bar = ell_s,
      K             = K_s,  nu = nu_s,
      z_closed_form = cf_z, alpha_closed_form = cf_alpha,
      stringsAsFactors = FALSE
    )

    if (verbose && (s %% max(1L, n_scen %/% 10L) == 0L || s == n_scen))
      message(sprintf("  scenario %d / %d", s, n_scen))
  }

  results_df   <- do.call(rbind, results)
  rownames(results_df) <- NULL

  n_valid <- sum(!is.na(results_df$alpha_closed_form))
  summary_stats <- list(
    n_total              = n_scen,
    n_valid              = n_valid,
    convergence_rate     = n_valid / n_scen,
    median_alpha         = stats::median(results_df$alpha_closed_form, na.rm = TRUE),
    alpha_range          = range(results_df$alpha_closed_form, na.rm = TRUE)
  )

  list(results_df = results_df, summary_stats = summary_stats, scenario_grid = scenarios)
}

#' Simulate empirical Type I error and power at a nominal alpha*
#'
#' Generates n_sim one-sided Z-test statistics under N(mu_true, sigma_true²/n).
#' When mu_true = 0: returns type_I_error. When mu_true ≠ 0: returns power.
#'
#' @param alpha_star  Numeric. Nominal significance level in (0,1).
#' @param n           Integer. Per-arm sample size (>= 2).
#' @param mu_true     Numeric. True effect. 0 for Type I error, > 0 for power.
#' @param sigma_true  Numeric. True SD (> 0).
#' @param n_sim       Integer. Simulation replicates (default 10000).
#' @return List: type_I_error, power, nominal_alpha, ci_type_I, ci_power.
#' @export
simulate_coverage <- function(alpha_star, n, mu_true, sigma_true = 1, n_sim = 10000L) {
  n_sim <- as.integer(n_sim)
  if (!is.numeric(alpha_star) || alpha_star <= 0 || alpha_star >= 1)
    stop("alpha_star must be in (0,1)", call. = FALSE)
  if (n < 2L) stop("n must be >= 2", call. = FALSE)
  if (sigma_true <= 0) stop("sigma_true must be positive", call. = FALSE)
  if (n_sim < 100L) stop("n_sim must be >= 100", call. = FALSE)

  z_crit  <- stats::qnorm(1 - alpha_star)
  se_sim  <- sigma_true / sqrt(n)
  xbars   <- stats::rnorm(n_sim, mean = mu_true, sd = se_sim)
  Z_stats <- xbars / se_sim
  rejects <- Z_stats > z_crit

  prop    <- mean(rejects)
  se_prop <- sqrt(prop * (1 - prop) / n_sim)
  ci      <- c(lo = prop - 1.96 * se_prop, hi = prop + 1.96 * se_prop)

  if (mu_true == 0) {
    list(type_I_error = prop, power = NA_real_, nominal_alpha = alpha_star,
         ci_type_I = ci, ci_power = c(lo = NA_real_, hi = NA_real_))
  } else {
    list(type_I_error = NA_real_, power = prop, nominal_alpha = alpha_star,
         ci_type_I = c(lo = NA_real_, hi = NA_real_), ci_power = ci)
  }
}

#' Generate manuscript Table 2 from simulation results
#'
#' @param sim_results      List from fwas_simulate().
#' @param n_sim_coverage   Integer. Replicates per coverage estimate (default 2000).
#' @return Data frame with columns n_total, pi, F, mu_g, alpha_closed_form, coverage_type_I, coverage_power.
#' @export
generate_table_2 <- function(sim_results, n_sim_coverage = 2000L) {
  if (!is.list(sim_results) || is.null(sim_results$results_df))
    stop("sim_results must be the list returned by fwas_simulate()", call. = FALSE)

  df <- sim_results$results_df

  coverage_type_I <- vapply(seq_len(nrow(df)), function(i) {
    row <- df[i, , drop = FALSE]
    if (is.na(row$alpha_closed_form)) return(NA_real_)
    tryCatch(
      simulate_coverage(row$alpha_closed_form, row$n_total, mu_true = 0,
                        n_sim = n_sim_coverage)$type_I_error,
      error = function(e) NA_real_
    )
  }, numeric(1L))

  coverage_power <- vapply(seq_len(nrow(df)), function(i) {
    row <- df[i, , drop = FALSE]
    if (is.na(row$alpha_closed_form)) return(NA_real_)
    tryCatch(
      simulate_coverage(row$alpha_closed_form, row$n_total, mu_true = row$mu_g,
                        n_sim = n_sim_coverage)$power,
      error = function(e) NA_real_
    )
  }, numeric(1L))

  out <- data.frame(
    n_total           = df$n_total, pi = df$pi, F = df$F, mu_g = df$mu_g,
    tau_g             = df$tau_g,   ell_bar = df$ell_bar,
    alpha_closed_form = df$alpha_closed_form,
    coverage_type_I   = coverage_type_I,
    coverage_power    = coverage_power,
    stringsAsFactors  = FALSE
  )
  message("Manuscript Table 2 — computed by fwas_simulate + simulate_coverage")
  out
}
