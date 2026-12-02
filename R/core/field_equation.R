#' Handle h + c/λ = 0 degenerate case
#'
#' When the cost of a false positive is zero, the optimal decision is always
#' to reject — α* = 1. This is correct behaviour, not an error.
#'
#' @param h_plus_c_over_lam  Numeric. h + c/λ.
#' @return Invisibly TRUE if condition holds; triggers warning + returns α*=1 marker if zero.
#' @keywords internal
.check_loss_condition <- function(h_plus_c_over_lam) {
  if (!is.finite(h_plus_c_over_lam) || h_plus_c_over_lam < 0)
    stop("h + c/λ must be non-negative and finite.", call. = FALSE)
  if (h_plus_c_over_lam == 0) {
    fwas_warn(
      paste0("h + c/λ = 0: no cost to false positives. ",
             "FWAS returns α* = 1 (always reject). ",
             "Verify your harm_rate, cost, and lambda inputs."),
      level = "degenerate_loss"
    )
    return(invisible("DEGENERATE"))
  }
  invisible(TRUE)
}

#' Compute ℓ̄ = E_g[ℓ(θ)]: the g-weighted mean of the loss function
#'
#' Used to form K' = K/ℓ̄ for the closed-form approximation.
#' This is NOT Λ(0). Λ(0) = ∫ℓ(θ)·exp(−θ²ν²/2)·g(θ)dθ ≠ ℓ̄ for ν>0.
#' The correct ℓ̄ = ∫ℓ(θ)·g(θ)dθ is computed by compute_ell_bar() in quadrature.R.
#'
#' @param loss_fn_vec  Vectorised loss function.
#' @param g_params     List. Effect distribution parameters; see [eval_lambda].
#' @return Numeric ℓ̄.
#' @keywords internal
.compute_ell_bar <- function(loss_fn_vec, g_params) {
  compute_ell_bar(loss_fn_vec, g_params)
}

#' Closed-form approximation for z* (normal g̃, constant or slowly-varying ℓ)
#'
#' Uses the loss-tilted distribution g̃(θ) = ℓ(θ)·g(θ)/ℓ̄ with mean μ̃ and SD τ̃.
#' For constant ℓ(θ) = ℓ̄, g̃ = g so μ̃ = μ_g, τ̃ = τ_g.
#' For non-constant ℓ, the caller must supply μ̃ and τ̃ explicitly.
#'
#' Derivation: set Λ(z*) = K where Λ(z) = ℓ̄ · M_g(z,ν) with M_g the
#' MGF-like integral. Solving the resulting quadratic gives z* as the LARGER root:
#'
#'   z* = [−m + √(m² + (s²−1)(m² + 2s²·ln(s·K')))] / (s²−1)
#'   m  = μ̃·ν,   s² = 1 + ν²·τ̃²,   K' = K / ℓ̄
#'
#' When s² → 1 (τ̃ → 0, point mass): z* = m + ln(K') / m  = μ̃·ν + ln(K')/(μ̃·ν)
#'   (from L'Hôpital applied to the quadratic formula)
#'
#' @param K      Numeric. Decision target = (1−π)/π.
#' @param nu     Numeric. Precision-fidelity product ν.
#' @param ell_bar  Numeric. E_g[ℓ(θ)].
#' @param mu_tilde  Numeric. Mean of loss-tilted distribution g̃.
#' @param tau_tilde Numeric. SD of loss-tilted distribution g̃ (0 for point mass).
#' @return Numeric z* (closed-form approximation). NA if discriminant < 0.
#' @export
closed_form_zstar <- function(K, nu, ell_bar, mu_tilde, tau_tilde) {
  stopifnot(is.numeric(K), K > 0,
            is.numeric(nu), nu > 0,
            is.numeric(ell_bar), ell_bar != 0,
            is.numeric(mu_tilde),
            is.numeric(tau_tilde), tau_tilde >= 0)

  Kprime <- K / ell_bar          # K' = K/ℓ̄
  m      <- mu_tilde * nu        # m = μ̃·ν
  s2     <- 1 + nu^2 * tau_tilde^2   # s² = 1 + ν²τ̃²

  if (abs(s2 - 1) < 1e-10) {
    # Degenerate case τ̃ → 0: z* = m/2 + ln(K')/m  (from L'Hôpital on quadratic formula)
    # Verification: π=0.5, m=5, K'=1 → z*=2.5+0=2.5 ✓; π=0.05, m=5, K'=19 → z*=2.5+0.5888=3.0888 ✓
    if (abs(m) < 1e-10)
      return(NA_real_)
    return(m / 2 + log(Kprime) / m)
  }

  s     <- sqrt(s2)
  sKp   <- s * Kprime
  if (sKp <= 0) return(NA_real_)
  inner <- m^2 + (s2 - 1) * (m^2 + 2 * s2 * log(sKp))
  if (inner < 0) {
    warning("Closed-form z*: negative discriminant — parameters may be extreme.")
    return(NA_real_)
  }
  (-m + sqrt(inner)) / (s2 - 1)   # LARGER root
}

#' Compute α* at a single point (no uncertainty propagation)
#'
#' Evaluates Λ(z*) = K numerically and returns α* = P(Z > z* | H₀).
#'
#' Exact frequentist Type I error = α* for pre-specified tests with known null
#' distribution (z-test, t-test, log-rank). For discrete endpoints: Type I error
#' ≤ α* (conservative). The user is informed via a labelled warning.
#'
#' @param nu           Numeric. ν = F·√(e·I_n).
#' @param loss_fn_vec  Vectorised loss function ℓ(θ). Must give ℓ(0) = −1 by construction.
#' @param g_params     List. Effect distribution parameters; see [eval_lambda].
#' @param pi_prior     Numeric in (0,1). Per-hypothesis prior plausibility.
#' @param h_plus_c_over_lam Numeric. h + c/λ; used for degenerate-loss check.
#' @param endpoint_type Character. "continuous", "binary", or "survival".
#' @return List: alpha_star, zstar, converged, closed_form_check, endpoint_note.
#' @export
alpha_point <- function(nu, loss_fn_vec, g_params, pi_prior,
                         h_plus_c_over_lam = NULL,
                         endpoint_type      = "continuous") {
  stopifnot(is.numeric(nu), nu > 0,
            is.function(loss_fn_vec),
            is.list(g_params),
            is.numeric(pi_prior), pi_prior > 0, pi_prior < 1)

  # Degenerate loss check
  if (!is.null(h_plus_c_over_lam)) {
    chk <- .check_loss_condition(h_plus_c_over_lam)
    if (identical(chk, "DEGENERATE"))
      return(list(alpha_star = 1, zstar = -Inf, converged = TRUE,
                  closed_form_check = NULL,
                  endpoint_note = "Degenerate loss: alpha* = 1 (always reject)."))
  }

  endpoint_note <- switch(endpoint_type,
    continuous = "Exact Type I error = alpha_star (known null distribution).",
    binary     = paste0("Discrete endpoint: Type I error ≤ alpha_star. ",
                        "Consider exact or mid-p test."),
    survival   = "Exact Type I error = alpha_star under proportional-hazards (log-rank test).",
    paste0("Unknown endpoint type '", endpoint_type,
           "': verify null distribution of test statistic.")
  )
  if (endpoint_type == "binary")
    fwas_warn(endpoint_note, level = "type_I_control")

  K         <- compute_K(pi_prior)
  lambda_fn <- function(z) eval_lambda(z, nu, loss_fn_vec, g_params)

  # Compute ℓ̄ = E_g[ℓ(θ)] for closed-form initialisation (NOT Λ(0))
  ell_bar <- tryCatch(
    compute_ell_bar(loss_fn_vec, g_params),
    error = function(e) NA_real_
  )

  # Closed-form z* for sanity check (uses loss-tilted g̃; for constant ℓ, g̃ = g)
  cf <- tryCatch(
    closed_form_zstar(K, nu, ell_bar, g_params$mu_map, g_params$tau_map),
    error = function(e) NA_real_
  )

  res <- find_zstar(K, lambda_fn)

  cf_check <- if (!is.na(cf) && res$converged) {
    rd <- abs(cf - res$zstar) / max(abs(res$zstar), 1e-6)
    list(closed_form = cf, numerical = res$zstar, rel_diff = rd,
         note = if (rd > 0.05)
           "Closed-form and numerical z* differ >5% — g may be non-normal or τ large."
         else "Closed-form and numerical z* agree within 5%.")
  } else {
    list(closed_form = cf, numerical = res$zstar, rel_diff = NA, note = "Not checked.")
  }

  list(
    alpha_star        = res$alpha_star,
    zstar             = res$zstar,
    converged         = res$converged,
    K                 = K,
    ell_bar           = ell_bar,
    closed_form_check = cf_check,
    endpoint_note     = endpoint_note
  )
}
