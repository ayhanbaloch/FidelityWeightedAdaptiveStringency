#' Compute the FWAS loss weight function ℓ(θ)
#'
#' Mathematical specification (Murtaza 2026, §4):
#'   ℓ(θ) = [ρ_κ · NHB⁺(θ) − NHB⁻(θ)] / (h + c/λ)
#'   ρ_κ   = (r + κ_FP) / (r + κ_FN)
#'   NHB(θ) = b(θ) − h − c/λ
#'   NHB⁺(θ) = max(0, NHB(θ))
#'   NHB⁻(θ) = max(0, −NHB(θ))
#'
#' This construction guarantees ℓ(0) = −1 when b(0) = 0 (no effect at null):
#'   NHB(0) = 0 − h − c/λ = −(h + c/λ)  →  NHB⁻(0) = h + c/λ
#'   ℓ(0)   = [0 − (h + c/λ)] / (h + c/λ) = −1  ✓
#'
#' When h + c/λ = 0: the function signals DEGENERATE (see [.check_loss_condition]).
#' α* = 1 in that case (no cost to false positives → always reject).
#'
#' @param benefit_fn   Function θ → b(θ). Vectorised. Must return 0 at θ=0.
#' @param r            Numeric ≥ 0. Discount rate (fixed by external authority).
#' @param kappa_FP     Numeric > 0. False-positive reversal rate /year (from KM estimate).
#' @param kappa_FN     Numeric > 0. True-positive adoption rate /year (from KM estimate).
#' @param h            Numeric ≥ 0. Baseline harm rate (QALYs lost per patient at θ=0).
#' @param c            Numeric ≥ 0. Implementation cost (monetary).
#' @param lambda       Numeric > 0. Cost-effectiveness threshold (monetary per QALY).
#' @return A vectorised function theta_vec → numeric vector of ℓ(θ) values, with
#'   attribute "h_plus_c_over_lambda" for the degenerate-loss pre-flight check.
#' @export
loss_fn <- function(benefit_fn, r, kappa_FP, kappa_FN, h, c, lambda) {
  stopifnot(
    is.function(benefit_fn),
    is.numeric(r),         r >= 0,
    is.numeric(kappa_FP),  kappa_FP > 0,
    is.numeric(kappa_FN),  kappa_FN > 0,
    is.numeric(h),         h >= 0,
    is.numeric(c),         c >= 0,
    is.numeric(lambda),    lambda > 0
  )

  rho_kappa       <- (r + kappa_FP) / (r + kappa_FN)
  h_plus_c_over_l <- h + c / lambda

  fn <- function(theta_vec) {
    b   <- benefit_fn(theta_vec)
    NHB <- b - h_plus_c_over_l
    NHBpos <- pmax(0, NHB)
    NHBneg <- pmax(0, -NHB)

    if (h_plus_c_over_l < 1e-14) {
      # Degenerate: return NA (caller handles via .check_loss_condition)
      return(rep(NA_real_, length(theta_vec)))
    }
    (rho_kappa * NHBpos - NHBneg) / h_plus_c_over_l
  }

  attr(fn, "h_plus_c_over_lambda") <- h_plus_c_over_l
  attr(fn, "rho_kappa")            <- rho_kappa
  attr(fn, "r")                    <- r
  attr(fn, "kappa_FP")             <- kappa_FP
  attr(fn, "kappa_FN")             <- kappa_FN
  fn
}

#' Estimate κ from Kaplan-Meier reversal/adoption event data
#'
#' κ is the per-year rate of medical reversal (for FP) or adoption (for FN),
#' estimated from observed event times via the KM hazard estimator.
#' λ and r are fixed by the external authority and must NOT be estimated here.
#'
#' @param times   Numeric vector. Event or censoring times (years).
#' @param events  Integer vector. 1 = event occurred, 0 = censored.
#' @return List: kappa_estimate, ci_95, km_fit (survfit object), n, n_events.
#' @export
estimate_kappa_km <- function(times, events) {
  stopifnot(
    is.numeric(times), length(times) >= 2L,
    is.numeric(events) || is.integer(events),
    length(events) == length(times),
    all(events %in% c(0, 1))
  )
  km <- survival::survfit(survival::Surv(times, events) ~ 1)
  # Exponential approximation: κ ≈ -log(S(t_max)) / t_max (or Nelson-Aalen cumulative hazard / t)
  H_cum  <- -log(min(km$surv, 0.9999))   # cumulative hazard at last time point
  t_max  <- max(km$time)
  kappa  <- H_cum / t_max
  # Greenwood CI on survival → CI on κ
  se_logS <- km$std.err[which.min(km$surv)]
  kappa_lo <- (-log(min(km$surv) + 1.96 * min(km$surv) * se_logS)) / t_max
  kappa_hi <- (-log(pmax(0.0001, min(km$surv) - 1.96 * min(km$surv) * se_logS))) / t_max

  list(
    kappa_estimate = kappa,
    ci_95          = c(lo = kappa_lo, hi = kappa_hi),
    km_fit         = km,
    n              = length(times),
    n_events       = sum(events)
  )
}

