#' Evaluate Λ for a single normal component of g
#'
#' Special case: tau < 1e-7 (point mass at mu) is handled analytically.
#' @keywords internal
.lambda_normal_component <- function(z, nu, loss_fn_vec, mu, tau) {
  if (tau < 1e-7)
    return(loss_fn_vec(mu) * exp(z * mu * nu - mu^2 * nu^2 / 2))

  # Probabilist's GH nodes x_k satisfy sum(w_k * x_k^2) = 1 (N(0,1) variance).
  # Change of variables theta = mu + tau*u: theta_k = mu + tau * x_k (no sqrt(2)).
  nds <- .GH40$nodes; wts <- .GH40$weights
  theta_k <- mu + tau * nds
  log_exp <- z * theta_k * nu - theta_k^2 * nu^2 / 2
  lmax    <- max(log_exp)
  sum(wts * loss_fn_vec(theta_k) * exp(log_exp - lmax)) * exp(lmax)
}

#' Evaluate Λ for a single half-normal component of g_ref
#'
#' g_k(θ) = (2/sigma_k) · φ(θ/sigma_k), θ > 0.
#' @keywords internal
.lambda_halfnormal_component <- function(z, nu, loss_fn_vec, sigma_k) {
  # HalfNormal(theta; sigma) = (2/sigma)*phi(theta/sigma) for theta > 0.
  # Λ_HN = 2 * int_0^inf ℓ(sigma*u) exp(z*sigma*u*nu - sigma^2*u^2*nu^2/2) phi(u) du
  #       ≈ 2 * sum_{k: x_k > 0} w_k * ℓ(sigma*x_k) * exp(...)
  # theta_k = sigma * pos_nodes (probabilist's x_k, no sqrt(2)), factor = 2.
  pos_nds <- .GH40$pos_nodes; pos_wts <- .GH40$pos_weights
  theta_k <- sigma_k * pos_nds
  log_exp <- z * theta_k * nu - theta_k^2 * nu^2 / 2
  lmax    <- max(log_exp)
  2 * sum(pos_wts * loss_fn_vec(theta_k) * exp(log_exp - lmax)) * exp(lmax)
}

#' Evaluate Λ_ref(z) for the EM-fitted mixture g_ref
#'
#' g_ref(θ) = Σ_k weight_k · HalfNormal(θ; sigma_k), θ > 0.
#' @param gref_fit  List returned by fit_gref(): elements $components (data.frame
#'   with columns sigma, weight) and $n_components.
#' @keywords internal
.lambda_gref_em <- function(z, nu, loss_fn_vec, gref_fit) {
  comp <- gref_fit$components
  total <- 0
  for (k in seq_len(nrow(comp)))
    total <- total + comp$weight[k] *
      .lambda_halfnormal_component(z, nu, loss_fn_vec, comp$sigma[k])
  total
}

#' Compute ℓ̄ = E_g[ℓ(θ)] without the likelihood-ratio exp factor
#'
#' This is the g-weighted expectation of ℓ(θ), used to form K' = K/ℓ̄
#' in the closed-form approximation. It is NOT Λ(0): the exp(−θ²ν²/2) factor
#' in Λ(0) means Λ(0) ≠ ℓ̄ when ν > 0.
#'
#' @param loss_fn_vec  Vectorised loss function.
#' @param g_params     List. Effect distribution parameters (see [eval_lambda]).
#' @return Numeric scalar ℓ̄.
#' @export
compute_ell_bar <- function(loss_fn_vec, g_params) {
  w   <- .mixture_weight(g_params, N_plan = g_params$N_plan)
  mu  <- g_params$mu_map; tau <- g_params$tau_map

  # MAP component: GH integral of ℓ(θ)·N(θ;mu,tau²) without exp factor
  # theta_k = mu + tau * x_k (probabilist's nodes, no sqrt(2))
  if (tau < 1e-7) {
    ell_map <- loss_fn_vec(mu)
  } else {
    nds <- .GH40$nodes; wts <- .GH40$weights
    theta_k <- mu + tau * nds
    ell_map <- sum(wts * loss_fn_vec(theta_k))
  }

  # g_ref component: half-normal EM mixture (no exp factor)
  # int_0^inf ℓ(theta) HalfNormal(theta;sigma) dtheta
  # = 2 * sum_{k>0} w_k * ℓ(sigma * x_k)   (probabilist's, no sqrt(2), factor=2)
  gref <- g_params$gref_fit
  comp <- gref$components
  ell_ref <- 0
  for (k in seq_len(nrow(comp))) {
    pos_nds <- .GH40$pos_nodes; pos_wts <- .GH40$pos_weights
    theta_k <- comp$sigma[k] * pos_nds
    ell_ref <- ell_ref + comp$weight[k] * 2 * sum(pos_wts * loss_fn_vec(theta_k))
  }

  w * ell_map + (1 - w) * ell_ref
}

#' Extract mixture weight from g_params
#'
#' Supports both: scalar eta (backward compat) and (eta0, eta1) logistic parametrisation.
#' @keywords internal
.mixture_weight <- function(g_params, N_plan = NULL) {
  if (!is.null(g_params$eta))
    return(g_params$eta)
  if (!is.null(g_params$eta0)) {
    if (is.null(N_plan) && is.null(g_params$N_plan))
      stop("N_plan required to compute mixture weight w = expit(eta0 - eta1*N_plan).")
    N <- if (!is.null(N_plan)) N_plan else g_params$N_plan
    return(1 / (1 + exp(-(g_params$eta0 - g_params$eta1 * N))))
  }
  stop("g_params must contain 'eta' (scalar) or 'eta0'/'eta1' (logistic).")
}

#' Evaluate the full Field Equation Λ(z) for a mixture g(θ)
#'
#' Λ(z) = w·Λ_MAP(z) + (1−w)·Λ_ref(z)
#'
#' g_params must contain:
#'   mu_map, tau_map  — MAP normal component parameters
#'   gref_fit         — EM-fitted g_ref from [fit_gref]
#'   eta (scalar) OR (eta0, eta1) + N_plan — mixture weight
#'
#' @param z            Numeric scalar or vector. Threshold values.
#' @param nu           Numeric scalar. ν = F·√(e·I_n).
#' @param loss_fn_vec  Vectorised loss function ℓ(θ).
#' @param g_params     List. See above.
#' @param N_plan       Numeric. Planned sample size (required when g_params uses
#'   eta0/eta1 parametrisation and N_plan is not stored in g_params).
#' @return Numeric (same length as z). Λ(z) values.
#' @export
eval_lambda <- function(z, nu, loss_fn_vec, g_params, N_plan = NULL) {
  stopifnot(is.numeric(z), is.numeric(nu), nu > 0, is.function(loss_fn_vec))

  w   <- .mixture_weight(g_params, N_plan)
  mu  <- g_params$mu_map
  tau <- g_params$tau_map
  gref <- g_params$gref_fit

  if (!is.list(gref) || is.null(gref$components))
    stop("g_params$gref_fit must be a fitted gref object from fit_gref().")

  vapply(z, function(zi) {
    lam_map <- .lambda_normal_component(zi, nu, loss_fn_vec, mu, tau)
    lam_ref <- .lambda_gref_em(zi, nu, loss_fn_vec, gref)
    w * lam_map + (1 - w) * lam_ref
  }, numeric(1L))
}

#' Build a minimal g_params for unit tests (constant ℓ, normal g, tau may be 0)
#'
#' This is used in tests only. Real g_params must come from assemble_g().
#'
#' @keywords internal
.test_g_params <- function(mu, tau, eta = 1) {
  # Minimal gref_fit: single component half-normal with tiny sigma_ref
  gref_fit <- list(
    components   = data.frame(sigma = 0.001, weight = 1),
    n_components = 1L
  )
  list(eta = eta, mu_map = mu, tau_map = tau, gref_fit = gref_fit)
}
