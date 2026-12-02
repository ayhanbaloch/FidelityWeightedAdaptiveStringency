# test-field-equation.R
# Mathematical engine tests for the FWAS package.
# testthat edition 3.
#
# GOLDEN TESTS: tolerance 1e-4 on z* as specified in the Phase 0 constraints.
# All expected values are analytically verified in the Phase 0 specification.

# =============================================================================
# GH quadrature internals
# =============================================================================

test_that("GH40: 40 nodes and weights", {
  expect_length(.GH40$nodes,   40L)
  expect_length(.GH40$weights, 40L)
})

test_that("GH40: weights sum to 1 (probabilist's convention)", {
  expect_equal(sum(.GH40$weights), 1, tolerance = 1e-12)
})

test_that("GH40: integral of 1 * phi(x) = 1 (w_k sum)", {
  expect_equal(sum(.GH40$weights * 1), 1, tolerance = 1e-10)
})

test_that("GH40: integral of x*phi(x) = 0 (mean of N(0,1))", {
  expect_equal(sum(.GH40$weights * .GH40$nodes), 0, tolerance = 1e-10)
})

test_that("GH40: integral of x^2*phi(x) = 1 (variance of N(0,1))", {
  expect_equal(sum(.GH40$weights * .GH40$nodes^2), 1, tolerance = 1e-8)
})

test_that("GH40: integral of exp(x)*phi(x) = exp(1/2) [MGF at t=1 for N(0,1)]", {
  mgf_1 <- sum(.GH40$weights * exp(.GH40$nodes))
  expect_equal(mgf_1, exp(0.5), tolerance = 1e-8)
})

# =============================================================================
# compute_K: K = (1 - pi) / pi
# =============================================================================

test_that("compute_K: pi=0.5 -> K=1", {
  expect_equal(compute_K(0.5), 1.0, tolerance = 1e-14)
})

test_that("compute_K: pi=0.05 -> K=19", {
  expect_equal(compute_K(0.05), 19.0, tolerance = 1e-12)
})

test_that("compute_K: pi=0.3 -> K = 7/3", {
  expect_equal(compute_K(0.3), 7/3, tolerance = 1e-12)
})

test_that("compute_K: K strictly decreasing in pi", {
  pi_vals <- c(0.1, 0.2, 0.4, 0.6, 0.8)
  K_vals  <- vapply(pi_vals, compute_K, numeric(1L))
  expect_true(all(diff(K_vals) < 0))
})

# =============================================================================
# closed_form_zstar
# =============================================================================

test_that("GOLDEN: closed_form_zstar tau=0, mu=0.5, nu=10, pi=0.50 -> z*=2.50000", {
  z_cf <- closed_form_zstar(K = 1.0, nu = 10, ell_bar = 1.0,
                             mu_tilde = 0.5, tau_tilde = 0.0)
  expect_equal(z_cf, 2.5, tolerance = 1e-4)
})

test_that("GOLDEN: closed_form_zstar tau=0, mu=0.5, nu=10, pi=0.05 -> z*=3.08889", {
  z_cf <- closed_form_zstar(K = 19.0, nu = 10, ell_bar = 1.0,
                             mu_tilde = 0.5, tau_tilde = 0.0)
  expect_equal(z_cf, 3.08889, tolerance = 1e-4)
})

test_that("GOLDEN: closed_form_zstar normal-g, pi=0.3, ell_bar=2.0, mu=0.3, tau=0.20, nu=8 -> z*=1.36975", {
  z_cf <- closed_form_zstar(K = compute_K(0.3), nu = 8, ell_bar = 2.0,
                             mu_tilde = 0.3, tau_tilde = 0.20)
  expect_equal(z_cf, 1.36975, tolerance = 1e-4)
})

test_that("GOLDEN: closed_form_zstar normal-g, pi=0.1, ell_bar=1.0, mu=0.4, tau=0.15, nu=6 -> z*=2.23663", {
  z_cf <- closed_form_zstar(K = compute_K(0.1), nu = 6, ell_bar = 1.0,
                             mu_tilde = 0.4, tau_tilde = 0.15)
  expect_equal(z_cf, 2.23663, tolerance = 1e-4)
})

test_that("GOLDEN: closed_form_zstar normal-g, pi=0.6, ell_bar=0.5, mu=0.2, tau=0.10, nu=12 -> z*=1.37704", {
  z_cf <- closed_form_zstar(K = compute_K(0.6), nu = 12, ell_bar = 0.5,
                             mu_tilde = 0.2, tau_tilde = 0.10)
  expect_equal(z_cf, 1.37704, tolerance = 1e-4)
})

# =============================================================================
# eval_lambda + find_zstar: numerical golden tests
# .test_g_params() builds a minimal g_params: pure MAP (eta=1), tiny gref atom.
# =============================================================================

test_that("GOLDEN NUMERICAL: tau=0, const L=1, nu=10, pi=0.50 -> z*=2.50000", {
  g    <- .test_g_params(mu = 0.5, tau = 0.0)
  loss <- function(theta) rep(1.0, length(theta))
  K    <- compute_K(0.50)
  res  <- find_zstar(K, function(z) eval_lambda(z, 10, loss, g))
  expect_true(res$converged)
  expect_equal(res$zstar, 2.5, tolerance = 1e-4)
  expect_equal(res$alpha_star, stats::pnorm(2.5, lower.tail = FALSE), tolerance = 1e-4)
})

test_that("GOLDEN NUMERICAL: tau=0, const L=1, nu=10, pi=0.05 -> z*=3.08889", {
  g    <- .test_g_params(mu = 0.5, tau = 0.0)
  loss <- function(theta) rep(1.0, length(theta))
  K    <- compute_K(0.05)
  res  <- find_zstar(K, function(z) eval_lambda(z, 10, loss, g))
  expect_true(res$converged)
  expect_equal(res$zstar, 3.08889, tolerance = 1e-4)
})

test_that("GOLDEN NUMERICAL: normal-g, pi=0.3, ell_bar=2.0, mu=0.3, tau=0.20, nu=8 -> z*=1.36975", {
  g    <- .test_g_params(mu = 0.3, tau = 0.20)
  loss <- function(theta) rep(2.0, length(theta))
  K    <- compute_K(0.3)
  res  <- find_zstar(K, function(z) eval_lambda(z, 8, loss, g))
  expect_true(res$converged)
  expect_equal(res$zstar, 1.36975, tolerance = 1e-4)
})

test_that("GOLDEN NUMERICAL: normal-g, pi=0.1, ell_bar=1.0, mu=0.4, tau=0.15, nu=6 -> z*=2.23663", {
  g    <- .test_g_params(mu = 0.4, tau = 0.15)
  loss <- function(theta) rep(1.0, length(theta))
  K    <- compute_K(0.1)
  res  <- find_zstar(K, function(z) eval_lambda(z, 6, loss, g))
  expect_true(res$converged)
  expect_equal(res$zstar, 2.23663, tolerance = 1e-4)
})

test_that("GOLDEN NUMERICAL: normal-g, pi=0.6, ell_bar=0.5, mu=0.2, tau=0.10, nu=12 -> z*=1.37704", {
  g    <- .test_g_params(mu = 0.2, tau = 0.10)
  loss <- function(theta) rep(0.5, length(theta))
  K    <- compute_K(0.6)
  res  <- find_zstar(K, function(z) eval_lambda(z, 12, loss, g))
  expect_true(res$converged)
  expect_equal(res$zstar, 1.37704, tolerance = 1e-4)
})

# =============================================================================
# Closed-form vs numerical agreement
# =============================================================================

test_that("Closed-form and numerical z* agree <0.1% for normal g, constant loss", {
  cases <- list(
    list(mu = 0.3, tau = 0.20, nu = 8,  pi = 0.3, c = 2.0),
    list(mu = 0.4, tau = 0.15, nu = 6,  pi = 0.1, c = 1.0),
    list(mu = 0.2, tau = 0.10, nu = 12, pi = 0.6, c = 0.5)
  )
  for (cs in cases) {
    g    <- .test_g_params(mu = cs$mu, tau = cs$tau)
    cc   <- cs$c
    loss <- function(theta) rep(cc, length(theta))
    K    <- compute_K(cs$pi)
    num  <- find_zstar(K, function(z) eval_lambda(z, cs$nu, loss, g))
    cf   <- closed_form_zstar(K, cs$nu, cs$c, cs$mu, cs$tau)
    expect_true(num$converged)
    rel_diff <- abs(cf - num$zstar) / max(abs(num$zstar), 1e-6)
    expect_lt(rel_diff, 0.001,
              label = sprintf("rel_diff mu=%.2f tau=%.2f pi=%.2f", cs$mu, cs$tau, cs$pi))
  }
})

# =============================================================================
# Fidelity sweep
# =============================================================================

test_that("GOLDEN FIDELITY SWEEP: alpha* decreases in F (pi=0.5, mu=0.5, I_n=100, tau=0)", {
  F_vals         <- c(0.1, 0.3, 0.5, 0.7, 1.0)
  alpha_expected <- c(0.401, 0.227, 0.106, 0.0401, 0.00621)
  g    <- .test_g_params(mu = 0.5, tau = 0.0)
  loss <- function(theta) rep(1.0, length(theta))
  K    <- compute_K(0.5)

  alpha_got <- vapply(F_vals, function(F) {
    nu  <- nu_compute(F = F, n_total = 400L, endpoint = "continuous", efficiency = 1.0)
    res <- find_zstar(K, function(z) eval_lambda(z, nu, loss, g))
    if (!res$converged) return(NA_real_)
    res$alpha_star
  }, numeric(1L))

  for (i in seq_along(F_vals)) {
    expect_equal(alpha_got[i], alpha_expected[i], tolerance = 5e-3,
                 label = sprintf("alpha*(F=%.1f)", F_vals[i]))
  }
  expect_true(all(diff(alpha_got) < 0),
              info = "alpha* must strictly decrease as F increases")
})

# =============================================================================
# Property tests
# =============================================================================

test_that("PROPERTY: alpha* strictly increases in pi", {
  g    <- .test_g_params(mu = 0.4, tau = 0.1)
  loss <- function(theta) rep(1.0, length(theta))
  nu   <- 8
  pi_vals    <- c(0.05, 0.10, 0.20, 0.35, 0.50, 0.65)
  alpha_vals <- vapply(pi_vals, function(pi) {
    K   <- compute_K(pi)
    res <- find_zstar(K, function(z) eval_lambda(z, nu, loss, g))
    if (!res$converged) NA_real_ else res$alpha_star
  }, numeric(1L))
  expect_false(anyNA(alpha_vals))
  expect_true(all(diff(alpha_vals) > 0),
              info = "alpha* must strictly increase in pi")
})

test_that("PROPERTY: h + c/lambda = 0 -> alpha_point returns alpha*=1 with a warning", {
  g    <- .test_g_params(mu = 0.4, tau = 0.1)
  loss <- function(theta) rep(1.0, length(theta))
  w_msgs <- character(0)
  withCallingHandlers(
    {
      res <- alpha_point(nu = 8, loss_fn_vec = loss, g_params = g,
                         pi_prior = 0.3, h_plus_c_over_lam = 0.0)
    },
    warning = function(w) {
      w_msgs <<- c(w_msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(res$alpha_star, 1, tolerance = 0,
               info = "alpha* must be 1 when h + c/lambda = 0")
  expect_true(any(grepl("degenerate|alpha.*1|always reject",
                         tolower(w_msgs))),
              info = "Must issue a degenerate-loss warning")
})

test_that("PROPERTY: Lambda(z*) = K at the numerical root", {
  g    <- .test_g_params(mu = 0.35, tau = 0.12)
  loss <- function(theta) rep(1.0, length(theta))
  nu   <- 10; K <- 1.5
  res  <- find_zstar(K, function(z) eval_lambda(z, nu, loss, g))
  expect_true(res$converged)
  lam_at_zstar <- eval_lambda(res$zstar, nu, loss, g)
  expect_equal(lam_at_zstar, K, tolerance = 1e-7)
})

test_that("PROPERTY: Lambda(z) strictly increasing in z for constant positive loss", {
  g      <- .test_g_params(mu = 0.4, tau = 0.15)
  loss   <- function(theta) rep(1.0, length(theta))
  z_grid <- seq(0, 5, by = 0.5)
  lams   <- eval_lambda(z_grid, nu = 8, loss_fn_vec = loss, g_params = g)
  expect_true(all(diff(lams) > 0))
})

# =============================================================================
# compute_ell_bar
# =============================================================================

test_that("compute_ell_bar: returns c for constant loss(theta)=c with MAP w=1", {
  for (c_val in c(1.0, 2.0, 0.5)) {
    g    <- .test_g_params(mu = 0.3, tau = 0.2)
    cc   <- c_val
    loss <- function(theta) rep(cc, length(theta))
    eb   <- compute_ell_bar(loss, g)
    expect_equal(eb, c_val, tolerance = 1e-4,
                 label = sprintf("ell_bar for c=%.2f", c_val))
  }
})

test_that("compute_ell_bar != Lambda(0) when nu > 0", {
  g    <- .test_g_params(mu = 0.5, tau = 0.2)
  loss <- function(theta) rep(1.0, length(theta))
  eb        <- compute_ell_bar(loss, g)
  lam0_v2   <- eval_lambda(0, nu = 2,  loss, g)
  lam0_v20  <- eval_lambda(0, nu = 20, loss, g)
  expect_equal(eb, 1.0, tolerance = 1e-4)
  expect_false(isTRUE(all.equal(lam0_v2,  1.0, tolerance = 1e-3)))
  expect_false(isTRUE(all.equal(lam0_v20, 1.0, tolerance = 1e-3)))
  expect_false(isTRUE(all.equal(lam0_v2, lam0_v20, tolerance = 1e-3)))
})

# =============================================================================
# nu_compute: nu = F * sqrt(e * I_n)
# =============================================================================

test_that("nu_compute: continuous, n_total=100, F=1 -> nu=5", {
  expect_equal(nu_compute(F = 1, n_total = 100L), 5, tolerance = 1e-12)
})

test_that("nu_compute: survival, events=100, F=0.5 -> nu=2.5", {
  expect_equal(nu_compute(F = 0.5, endpoint = "survival", events = 100L), 2.5, tolerance = 1e-12)
})

test_that("nu_compute: efficiency e=0.9, n_total=400, F=1 -> nu=sqrt(90)", {
  expect_equal(nu_compute(F = 1, n_total = 400L, efficiency = 0.9),
               sqrt(0.9 * 100), tolerance = 1e-10)
})
