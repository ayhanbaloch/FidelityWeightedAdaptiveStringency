#' Check and adaptively widen the bisection bracket for Λ(z) = K
#'
#' @param K          Numeric. Target value.
#' @param lambda_fn  Function of z returning Λ(z).
#' @param lo         Initial lower bound.
#' @param hi         Initial upper bound.
#' @param max_extend Integer. Maximum number of doublings.
#' @return List: lo, hi, valid (logical).
#' @keywords internal
.bracket_check <- function(K, lambda_fn, lo, hi, max_extend = 4L) {
  f <- function(z) lambda_fn(z) - K
  for (i in 0:max_extend) {
    flo <- f(lo); fhi <- f(hi)
    if (is.finite(flo) && is.finite(fhi) && sign(flo) != sign(fhi))
      return(list(lo = lo, hi = hi, valid = TRUE,
                  flo = flo, fhi = fhi, extensions = i))
    # Extend: double bracket width symmetrically
    width <- hi - lo
    lo    <- lo - width
    hi    <- hi + width
  }
  # Diagnostic: evaluate Λ(z) on a grid
  zgrid  <- seq(lo, hi, length.out = 100L)
  lambda_grid <- vapply(zgrid, lambda_fn, numeric(1L))
  list(
    lo = lo, hi = hi, valid = FALSE,
    diagnostic_z      = zgrid,
    diagnostic_lambda = lambda_grid,
    K                 = K,
    message = paste0(
      "No sign change detected in Λ(z) − K after ", max_extend,
      " bracket extensions. ",
      "The optimal threshold may not exist: either always reject (K is too low) ",
      "or never reject (K is too high) under the given loss/prior configuration. ",
      "Inspect $diagnostic_z and $diagnostic_lambda for the Λ(z) profile."
    )
  )
}

#' Bisection root-finder for Λ(z*) = K
#'
#' @param K          Numeric. Target value.
#' @param lambda_fn  Function of z.
#' @param lo         Lower bracket (should satisfy Λ(lo) < K or Λ(lo) > K).
#' @param hi         Upper bracket.
#' @param tol        Absolute tolerance on z*.
#' @param max_iter   Maximum iterations.
#' @return Numeric scalar z*.
#' @keywords internal
.bisect_root <- function(K, lambda_fn, lo, hi,
                          tol      = .FWAS_DEFAULTS$bisect_tol,
                          max_iter = .FWAS_DEFAULTS$bisect_max_iter) {
  f   <- function(z) lambda_fn(z) - K
  flo <- f(lo); fhi <- f(hi)
  if (sign(flo) == sign(fhi))
    stop("Bracket [lo, hi] does not bracket the root: sign(f(lo)) == sign(f(hi)).")

  for (i in seq_len(max_iter)) {
    mid  <- (lo + hi) / 2
    fmid <- f(mid)
    if (!is.finite(fmid))
      stop(sprintf("Λ(z) returned non-finite value at z = %.6f.", mid))
    if (abs(hi - lo) < tol) return(mid)
    if (sign(fmid) == sign(flo)) {
      lo <- mid; flo <- fmid
    } else {
      hi <- mid; fhi <- fmid
    }
  }
  warning(sprintf(
    "Bisection reached max_iter = %d without converging to tol = %.2e. ",
    max_iter, tol), "Returning best estimate.")
  (lo + hi) / 2
}

#' Find z* — the unique positive root of Λ(z) = K
#'
#' Wraps bracket check and bisection. Emits informative errors / warnings
#' as described in the Phase 0 specification.
#'
#' @param K          Numeric. Decision-theoretic target (see [compute_K]).
#' @param lambda_fn  Function of z returning Λ(z).
#' @param lo         Initial lower bracket (default 0; z* is always > 0 for FWAS thresholds).
#' @param hi         Initial upper bracket (default 40).
#' @param tol        Bisection tolerance.
#' @param max_extend Maximum adaptive bracket extensions.
#' @return List with elements: `zstar` (numeric), `alpha_star` (numeric),
#'   `bracket` (list from `.bracket_check`), `converged` (logical).
#' @export
find_zstar <- function(K, lambda_fn,
                        lo         = .FWAS_DEFAULTS$bisect_lo,
                        hi         = .FWAS_DEFAULTS$bisect_hi,
                        tol        = .FWAS_DEFAULTS$bisect_tol,
                        max_extend = .FWAS_DEFAULTS$bracket_max_extend) {
  stopifnot(is.numeric(K), is.finite(K), is.function(lambda_fn))

  brk <- .bracket_check(K, lambda_fn, lo, hi, max_extend)
  if (!brk$valid) {
    warning(brk$message)
    return(list(zstar = NA_real_, alpha_star = NA_real_,
                bracket = brk, converged = FALSE))
  }

  zstar <- .bisect_root(K, lambda_fn, brk$lo, brk$hi, tol = tol)
  list(
    zstar      = zstar,
    alpha_star = stats::pnorm(zstar, lower.tail = FALSE),
    bracket    = brk,
    converged  = TRUE
  )
}

#' Compute the decision-theoretic target K
#'
#' K = (1 − π) / π  — the prior odds against the alternative.
#' The cost ratio enters through ℓ(θ), not K. The cost-effectiveness
#' threshold λ and discount rate r are fixed by external authority and
#' must not be resampled in the robust-threshold Monte Carlo.
#'
#' @param pi_prior  Numeric in (0,1). Per-hypothesis prior plausibility from EPPM.
#' @return Numeric K > 0.
#' @export
compute_K <- function(pi_prior) {
  stopifnot(is.numeric(pi_prior), length(pi_prior) == 1L,
            pi_prior > 0, pi_prior < 1)
  (1 - pi_prior) / pi_prior
}

#' Compute ν — the precision-fidelity product
#'
#' ν = F · √(e · I_n)
#' where I_n = n_total/4 for a 1:1 two-arm trial with a continuous outcome
#' (Wald z-test, e=1), or I_n = events/4 for a log-HR endpoint.
#'
#' @param F            Numeric in (0,1]. Composite measurement fidelity.
#' @param n_total      Integer. Total sample size (both arms for two-arm trial).
#' @param endpoint     Character. "continuous" (default), "survival", or "binary".
#' @param events       Integer. Number of events (required for endpoint="survival").
#' @param efficiency   Numeric. Test efficiency e relative to Wald test (default 1.0).
#' @return Numeric ν > 0.
#' @export
nu_compute <- function(F, n_total = NULL, endpoint = "continuous",
                        events = NULL, efficiency = 1.0) {
  stopifnot(is.numeric(F), F > 0, F <= 1,
            is.numeric(efficiency), efficiency > 0)
  I_n <- switch(endpoint,
    continuous = {
      stopifnot(!is.null(n_total), is.numeric(n_total), n_total >= 4)
      n_total / 4
    },
    survival = {
      stopifnot(!is.null(events), is.numeric(events), events >= 1)
      events / 4
    },
    binary = {
      stopifnot(!is.null(n_total), is.numeric(n_total), n_total >= 4)
      n_total / 4   # Wald approximation; exact formula requires event probabilities
    },
    stop("endpoint must be 'continuous', 'survival', or 'binary'.")
  )
  F * sqrt(efficiency * I_n)
}
