# power_imputation.R
# Replication power computation and multiple-imputation for EPPM.

#' Compute replication power
#'
#' pow_i = P(|Z| > z_{alpha_r} | theta_i, SE_ri)  [two-sided]
#'       = pnorm(-z_alpha + theta_i/SE_ri) + pnorm(-z_alpha - theta_i/SE_ri)
#'
#' @param theta_i numeric vector of true effect sizes
#' @param se_ri numeric vector of replication standard errors
#' @param alpha_r type-I error rate
#' @param two_sided logical
#' @return numeric vector of powers in [0, 1]
compute_pow <- function(theta_i, se_ri, alpha_r = 0.05, two_sided = TRUE) {
  theta_i <- as.numeric(theta_i)
  se_ri   <- as.numeric(se_ri)
  if (length(se_ri) == 1L) se_ri <- rep(se_ri, length(theta_i))
  if (length(theta_i) != length(se_ri))
    stop("theta_i and se_ri must have the same length")
  if (any(se_ri <= 0)) stop("se_ri must be positive")
  if (alpha_r <= 0 || alpha_r >= 1) stop("alpha_r must be in (0, 1)")

  z_alpha <- stats::qnorm(1 - alpha_r / 2)

  if (two_sided) {
    ncp <- theta_i / se_ri
    stats::pnorm(-z_alpha + ncp) + stats::pnorm(-z_alpha - ncp)
  } else {
    # One-sided: upper tail
    stats::pnorm(-z_alpha + theta_i / se_ri)
  }
}

#' Multiple-imputation of replication power with posterior uncertainty in theta_i
#'
#' For each study i, the posterior of theta_i given historical data and MAP prior is:
#'   theta_i | data_i ~ N(mu_post_i, tau_post_i^2)
#'   mu_post_i  = (theta_hat_hist_i/se_hist_i^2 + mu_h/tau_h^2) / (1/se_hist_i^2 + 1/tau_h^2)
#'   tau_post_i^2 = 1 / (1/se_hist_i^2 + 1/tau_h^2)
#'
#' Power is averaged over B_mi posterior draws to propagate uncertainty.
#'
#' @param theta_hat_hist numeric vector of historical effect estimates (length n)
#' @param se_hist numeric vector of historical standard errors (length n)
#' @param se_ri numeric vector of replication SEs; scalar recycled to length n
#' @param map_fit result of fit_map_prior()
#' @param B_mi number of multiple-imputation draws
#' @param alpha_r type-I error rate
#' @return data.frame with columns: i, pow_mean, pow_se, theta_post_mean, theta_post_sd
impute_pow <- function(theta_hat_hist, se_hist, se_ri, map_fit,
                       B_mi = 50L, alpha_r = 0.05) {
  theta_hat_hist <- as.numeric(theta_hat_hist)
  se_hist        <- as.numeric(se_hist)
  se_ri          <- as.numeric(se_ri)
  B_mi           <- as.integer(B_mi)
  n              <- length(theta_hat_hist)

  if (length(se_hist) != n) stop("theta_hat_hist and se_hist must have the same length")
  if (any(se_hist <= 0))    stop("se_hist must be positive")
  if (B_mi < 1L)            stop("B_mi must be >= 1")
  if (length(se_ri) == 1L)  se_ri <- rep(se_ri, n)
  if (length(se_ri) != n)   stop("se_ri must be scalar or same length as theta_hat_hist")
  if (any(se_ri <= 0))      stop("se_ri must be positive")

  mu_h  <- map_fit$mu_h
  tau_h <- map_fit$tau_h

  prec_map <- 1 / tau_h^2
  prec_i   <- 1 / se_hist^2
  prec_post <- prec_i + prec_map

  mu_post_i   <- (theta_hat_hist * prec_i + mu_h * prec_map) / prec_post
  tau_post_i  <- sqrt(1 / prec_post)

  pow_mean <- numeric(n)
  pow_se   <- numeric(n)

  for (i in seq_len(n)) {
    theta_draws <- stats::rnorm(B_mi, mean = mu_post_i[i], sd = tau_post_i[i])
    pows        <- compute_pow(theta_draws, se_ri[i], alpha_r = alpha_r)
    pow_mean[i] <- mean(pows)
    pow_se[i]   <- stats::sd(pows) / sqrt(B_mi)
  }

  data.frame(
    i               = seq_len(n),
    pow_mean        = pow_mean,
    pow_se          = pow_se,
    theta_post_mean = mu_post_i,
    theta_post_sd   = tau_post_i,
    stringsAsFactors = FALSE
  )
}
