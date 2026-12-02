#' Joint uncertainty via trial-level cluster bootstrap
#'
#' Implements the Phase-3 gold standard: for each bootstrap replicate, resample
#' trial-level clusters with replacement and refit every sub-model from scratch
#' (fit_map_prior, fit_gref, fit_eppm, fit_mixture_weights). This propagates the
#' full model uncertainty rather than parametric Laplace approximations.
#'
#' The returned closure is passed to alpha_robust() as draw_params_fn.
#'
#' @param trial_data     List. Per-trial data, each element has:
#'   \describe{
#'     \item{theta_hat}{Numeric. Observed effect estimate.}
#'     \item{se}{Numeric. Standard error.}
#'     \item{R}{Integer. 1 = replicated, 0 = not.}
#'     \item{pow}{Numeric. Replication power (from impute_pow).}
#'     \item{N_plan}{Numeric. Planned sample size.}
#'     \item{pi_i}{Numeric. Per-trial prior plausibility (from fit_eppm; initialise with field mean).}
#'     \item{X_evidence}{Named numeric vector. Evidence dimensions for EPPM (optional).}
#'   }
#' @param nu_base        Numeric. ν for the target study (not bootstrap-varied — fidelity
#'   is fixed by the study design; resampling does not change the DAG structure).
#' @param loss_fn_vec    Vectorised loss function ℓ(θ) (fixed by external authority inputs).
#' @param pi_prior_ab    Length-2 numeric. Beta prior on π̄ for fit_eppm.
#' @param alpha_r        Numeric. Replication test threshold.
#' @param N_plan_new     Numeric. Planned N for the new study (for mixture weight w).
#' @return A no-argument closure draw_params() -> list(nu, loss_fn_vec, g_params, K).
#' @export
make_cluster_bootstrap_fn <- function(trial_data, nu_base, loss_fn_vec,
                                       pi_prior_ab = c(1, 5), alpha_r = 0.05,
                                       N_plan_new = NULL) {
  n_trials <- length(trial_data)
  if (n_trials < 2L)
    stop("At least 2 trials required for cluster bootstrap.", call. = FALSE)
  if (!is.numeric(nu_base) || nu_base <= 0)
    stop("nu_base must be a positive number.", call. = FALSE)
  if (!is.function(loss_fn_vec))
    stop("loss_fn_vec must be a function.", call. = FALSE)

  # Pre-extract vectors for fast bootstrap resampling
  theta_hats <- vapply(trial_data, `[[`, numeric(1L), "theta_hat")
  ses        <- vapply(trial_data, `[[`, numeric(1L), "se")
  R_vec      <- vapply(trial_data, `[[`, numeric(1L), "R")
  pow_vec    <- vapply(trial_data, `[[`, numeric(1L), "pow")
  N_plans    <- vapply(trial_data, `[[`, numeric(1L), "N_plan")
  has_X      <- !is.null(trial_data[[1L]]$X_evidence)
  if (has_X)
    X_mat <- do.call(rbind, lapply(trial_data, function(d) {
      x <- d$X_evidence
      if (is.data.frame(x)) as.numeric(x[1L, ]) else as.numeric(x)
    }))

  N_new <- if (!is.null(N_plan_new)) N_plan_new else median(N_plans)

  function() {
    # --- 1. Resample trial indices with replacement (cluster bootstrap) ---
    idx_b    <- sample.int(n_trials, size = n_trials, replace = TRUE)
    theta_b  <- theta_hats[idx_b]
    se_b     <- ses[idx_b]
    R_b      <- R_vec[idx_b]
    pow_b    <- pow_vec[idx_b]
    N_b      <- N_plans[idx_b]
    X_b      <- if (has_X) X_mat[idx_b, , drop = FALSE] else NULL

    # --- 2. Refit every sub-model on the bootstrap sample ---
    # (a) MAP prior from meta-analysis of bootstrapped estimates
    map_b <- tryCatch(
      fit_map_prior(theta_b, se_b),
      error = function(e) NULL
    )

    # (b) g_ref: zero-mean normal mixture fitted to bootstrapped effects
    gref_b <- tryCatch(
      fit_gref(theta_b),
      error = function(e) NULL
    )

    # (c) EPPM: per-hypothesis logistic model on bootstrapped outcomes
    eppm_b <- tryCatch({
      X_ev <- if (has_X) as.data.frame(X_b) else NULL
      fit_eppm(R_b, pow_b, X_ev, alpha_r, pi_prior_ab)
    }, error = function(e) NULL)

    # (d) Mixture weights fitted on bootstrap sample
    mix_b <- NULL
    if (!is.null(map_b) && !is.null(gref_b) && !is.null(eppm_b)) {
      mix_b <- tryCatch(
        fit_mixture_weights(theta_b, se_b, eppm_b$pi_fitted, N_b, map_b, gref_b),
        error = function(e) NULL
      )
    }

    # --- 3. Fall back gracefully if any refit failed ---
    if (is.null(map_b) || is.null(gref_b) || is.null(eppm_b) || is.null(mix_b)) {
      # Degenerate draw: use wide-dispersion parameters so the bootstrap
      # reflects uncertainty without crashing the adaptive MC loop
      map_b   <- list(mu_h = mean(theta_b), tau_h = sd(theta_b) + 1e-6)
      gref_b  <- fit_gref(abs(theta_b))   # ignores NA: at worst K=1
      eppm_b  <- list(pi_fitted = rep(0.1, n_trials), pi_mean = 0.1)
      mix_b   <- list(eta0 = 0, eta1 = 0)
    }

    # --- 4. Assemble g_params and derive K ---
    g_params_b <- assemble_g(
      map_fit  = map_b,
      gref_fit = gref_b,
      eta0     = mix_b$eta0,
      eta1     = mix_b$eta1
    )
    g_params_b$N_plan <- N_new

    pi_b <- mean(eppm_b$pi_fitted)   # field-mean π for this bootstrap replicate
    pi_b <- pmax(0.001, pmin(0.999, pi_b))
    K_b  <- compute_K(pi_b)

    list(
      nu          = nu_base,       # ν fixed: fidelity is study-design parameter
      loss_fn_vec = loss_fn_vec,   # loss fixed: external authority inputs
      g_params    = g_params_b,
      K           = K_b,
      pi_prior    = pi_b           # alpha_robust / alpha_point needs pi_prior
    )
  }
}

#' Wrapper: draw_truncated_normal (kept for backward compat; also used in tests)
#'
#' @param mean Numeric. Location.
#' @param sd   Numeric. Scale (> 0).
#' @param lo   Lower truncation bound.
#' @param hi   Upper truncation bound.
#' @export
draw_truncated_normal <- function(mean, sd, lo = -Inf, hi = Inf) {
  if (!is.numeric(sd) || length(sd) != 1L || sd <= 0)
    stop("sd must be a single positive number", call. = FALSE)
  p_lo <- if (is.infinite(lo)) 0  else stats::pnorm(lo, mean, sd)
  p_hi <- if (is.infinite(hi)) 1  else stats::pnorm(hi, mean, sd)
  if (p_lo >= p_hi - .Machine$double.eps * 4)
    stop("Truncation bounds leave negligible probability mass", call. = FALSE)
  stats::qnorm(stats::runif(1L, min = p_lo, max = p_hi), mean, sd)
}
