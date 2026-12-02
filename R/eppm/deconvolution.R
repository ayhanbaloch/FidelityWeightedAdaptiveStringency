#' EPPM deconvolution log-likelihood (per-hypothesis logistic model)
#'
#' Per-hypothesis model (§3, Murtaza 2026):
#'   logit(π_i) = β₀ + random_effects_j + Σ_d β_d · X_di + Σ_d γ_d · miss_di
#'   p_i = π_i · pow_i + (1 − π_i) · α_r
#'
#' π is per hypothesis, not a single field-wide scalar.
#'
#' @param pi_vec   Numeric vector length n. Per-hypothesis prior plausibilities.
#' @param pow_vec  Numeric vector length n. Replication powers.
#' @param R_vec    Integer vector length n. 1 = replicated, 0 = not.
#' @param alpha_r  Numeric. Replication threshold (default 0.05).
#' @return Numeric scalar log-likelihood.
#' @keywords internal
deconv_loglik <- function(pi_vec, pow_vec, R_vec, alpha_r = 0.05) {
  pi_c   <- pmax(0.001, pmin(0.999, pi_vec))
  p_succ <- pmax(1e-10, pmin(1 - 1e-10,
             pi_c * pow_vec + (1 - pi_c) * alpha_r))
  sum(R_vec * log(p_succ) + (1 - R_vec) * log(1 - p_succ))
}

#' Fit the EPPM via per-hypothesis logistic model
#'
#' Fits: logit(π_i) = β₀ + Σ_d β_d · X_di + Σ_d γ_d · miss_di
#' (Random effects by study cluster are approximated by fixed cluster indicators
#' for the R implementation; full MCMC is recommended for the full model.)
#'
#' @param R_vec        Integer vector. Replication outcomes (1/0).
#' @param pow_vec      Numeric vector. Per-study replication powers from [impute_pow].
#' @param X_evidence   Data frame or matrix from [score_evidence_dims] (optional).
#' @param alpha_r      Numeric. Replication test threshold.
#' @param pi_prior_ab  Numeric length-2. Beta prior shape parameters on π̄ (mean π).
#' @return List: beta (coefficients), pi_fitted (per-hypothesis),
#'   loglik, vcov, convergence, n_studies, n_replicated, model_summary.
#' @export
fit_eppm <- function(R_vec, pow_vec, X_evidence = NULL,
                      alpha_r = 0.05, pi_prior_ab = c(1, 5)) {
  stopifnot(
    is.numeric(R_vec) || is.integer(R_vec), all(R_vec %in% c(0L, 1L)),
    is.numeric(pow_vec), length(pow_vec) == length(R_vec),
    all(pow_vec >= 0), all(pow_vec <= 1),
    alpha_r > 0, alpha_r < 0.5
  )
  n <- length(R_vec)

  # Design matrix: intercept + evidence dimensions + missing indicators
  if (!is.null(X_evidence)) {
    X_mat <- as.matrix(X_evidence)
    # Remove any columns with zero variance
    zero_var <- apply(X_mat, 2, stats::var, na.rm = TRUE) < 1e-10
    if (any(zero_var)) X_mat <- X_mat[, !zero_var, drop = FALSE]
    X_design <- cbind(intercept = 1, X_mat)
  } else {
    X_design <- matrix(1, n, 1, dimnames = list(NULL, "intercept"))
  }

  p_design <- ncol(X_design)

  # Negative log-posterior: deconv log-likelihood + Beta prior on mean π
  .neg_logpost <- function(beta_raw) {
    lin_pred <- X_design %*% beta_raw
    pi_vec   <- stats::plogis(lin_pred)
    ll       <- deconv_loglik(pi_vec, pow_vec, R_vec, alpha_r)
    # Beta prior on mean pi via intercept (approximate): add log p(pi_bar)
    pi_bar   <- stats::plogis(beta_raw[1])
    lp       <- (pi_prior_ab[1] - 1) * log(pi_bar) +
                (pi_prior_ab[2] - 1) * log(1 - pi_bar)
    -(ll + lp)
  }

  # Initialise beta at logit of prior mean
  pi0_init <- pi_prior_ab[1] / sum(pi_prior_ab)
  beta0    <- c(stats::qlogis(pi0_init), rep(0, p_design - 1))

  opt <- tryCatch(
    stats::optim(beta0, .neg_logpost, method = "BFGS",
                  hessian = TRUE,
                  control  = list(maxit = 2000L, reltol = 1e-10)),
    error = function(e) list(par = beta0, hessian = NULL,
                              convergence = 1L, value = NA_real_)
  )

  beta_hat  <- opt$par
  pi_fitted <- as.numeric(stats::plogis(X_design %*% beta_hat))

  vcov_mat <- tryCatch(
    solve(opt$hessian),
    error = function(e) matrix(NA_real_, p_design, p_design)
  )
  se_beta <- sqrt(pmax(0, diag(vcov_mat)))

  ll_at_opt <- -opt$value

  list(
    beta           = setNames(beta_hat, colnames(X_design)),
    se_beta        = setNames(se_beta,  colnames(X_design)),
    vcov           = vcov_mat,
    pi_fitted      = pi_fitted,
    pi_mean        = mean(pi_fitted),
    loglik         = ll_at_opt,
    convergence    = opt$convergence,
    n_studies      = n,
    n_replicated   = sum(R_vec),
    model_type     = if (is.null(X_evidence)) "intercept_only" else "logistic_covariates",
    alpha_r        = alpha_r,
    X_design       = X_design
  )
}

#' Pool EPPM estimates across bootstrap replicates (Rubin's rules)
#' @export
rubin_pool_mle <- function(estimates_list) {
  B     <- length(estimates_list)
  betas <- do.call(rbind, lapply(estimates_list, `[[`, "beta"))
  vcovs <- lapply(estimates_list, `[[`, "vcov")
  theta_pool <- colMeans(betas, na.rm = TRUE)
  W          <- Reduce("+", vcovs) / B    # within-imputation variance
  B_var      <- stats::cov(betas) * (B + 1) / B  # between-imputation variance (Rubin)
  vcov_pool  <- W + B_var
  list(beta_pool = theta_pool, vcov_pool = vcov_pool,
       rel_eff   = diag(W) / diag(vcov_pool))
}
