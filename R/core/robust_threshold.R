#' Estimate SE of the q-th sample quantile via order-statistic formula
#' @keywords internal
.quantile_se <- function(x, q) {
  B   <- length(x)
  xs  <- sort(x)
  idx <- max(1L, floor(q * B))
  # Kernel density at the quantile for SE estimate
  bw   <- 1.06 * stats::sd(xs) * B^(-0.2)
  fhat <- mean(stats::dnorm((xs[idx] - xs) / bw)) / bw
  sqrt(q * (1 - q) / (B * max(fhat, 1e-10)^2))
}

#' Monte Carlo stopping rule for robust threshold
#'
#' Checks whether the relative SE of Q̂_q has dropped below the target.
#'
#' @param alphas     Numeric vector. Computed α*(ω_b) values so far.
#' @param q          Numeric. Quantile (default 0.025).
#' @param rel_target Numeric. Relative SE target (default 0.01).
#' @return List: quantile_est, se, rel_se, converged.
#' @keywords internal
.mc_stopping_rule <- function(alphas, q = .FWAS_DEFAULTS$mc_quantile,
                               rel_target = .FWAS_DEFAULTS$mc_rel_se_target) {
  Qhat <- stats::quantile(alphas, probs = q, names = FALSE)
  se   <- .quantile_se(alphas, q)
  rel  <- se / max(Qhat, 1e-8)
  list(
    quantile_est = Qhat,
    se           = se,
    rel_se       = rel,
    converged    = rel < rel_target
  )
}

#' Compute the robust FWAS threshold α_robust
#'
#' Draws B joint parameter vectors from the posterior uncertainty distribution
#' and computes α*(ω_b) for each. The robust threshold is the q-th quantile
#' (default q = 0.025, i.e., the conservative 2.5th percentile).
#' B is increased adaptively until SE(Q̂_q) / Q̂_q < rel_se_target.
#'
#' @param draw_params_fn  Function taking no arguments; returns a list with
#'   elements `nu`, `loss_fn_vec`, `g_params`, `K` for one Monte Carlo draw.
#'   Must sample from the joint posterior of all uncertain parameters.
#' @param B_init          Initial MC sample size (default 500).
#' @param B_max           Maximum MC sample size (default 50,000).
#' @param q               Quantile for robust threshold (default 0.025).
#' @param rel_se_target   Relative SE stopping target (default 0.01).
#' @param endpoint_type   Passed through to alpha_point for each draw.
#' @param verbose         If TRUE, print progress.
#' @return List: alpha_robust, quantile, se, rel_se, B_final, alphas, converged.
#' @export
alpha_robust <- function(draw_params_fn,
                          B_init        = .FWAS_DEFAULTS$mc_B_init,
                          B_max         = .FWAS_DEFAULTS$mc_B_max,
                          q             = .FWAS_DEFAULTS$mc_quantile,
                          rel_se_target = .FWAS_DEFAULTS$mc_rel_se_target,
                          endpoint_type = "continuous",
                          verbose       = TRUE) {
  stopifnot(is.function(draw_params_fn),
            B_init >= 50L, B_max >= B_init,
            q > 0, q < 0.5)

  alphas  <- numeric(0L)
  B_done  <- 0L
  B_next  <- B_init
  converged <- FALSE

  while (B_done < B_max) {
    need    <- min(B_next, B_max - B_done)
    new_as  <- vapply(seq_len(need), function(i) {
      p <- draw_params_fn()
      # draw_params_fn may return either pi_prior or K; alpha_point needs pi_prior
      pi_draw <- if (!is.null(p$pi_prior)) p$pi_prior else 1 / (1 + p$K)
      res <- tryCatch(
        alpha_point(p$nu, p$loss_fn_vec, p$g_params, pi_draw, endpoint_type = endpoint_type),
        error = function(e) list(alpha_star = NA_real_, converged = FALSE)
      )
      if (!isTRUE(res$converged)) NA_real_ else res$alpha_star
    }, numeric(1L))

    alphas  <- c(alphas, new_as[!is.na(new_as)])
    B_done  <- B_done + need
    n_valid <- length(alphas)

    if (n_valid < 50L) {
      B_next <- B_next * 2L
      next
    }

    chk <- .mc_stopping_rule(alphas, q, rel_se_target)
    if (verbose) {
      message(sprintf("FWAS MC: B=%d valid=%d  Q_%.3f=%.5f  rel_SE=%.4f  target=%.4f",
                      B_done, n_valid, q, chk$quantile_est, chk$rel_se, rel_se_target))
    }
    if (chk$converged) { converged <- TRUE; break }
    B_next <- B_next * 2L
  }

  if (!converged)
    warning(sprintf(
      "alpha_robust MC did not converge (rel_SE = %.4f > %.4f) at B_max = %d. ",
      .mc_stopping_rule(alphas, q, rel_se_target)$rel_se, rel_se_target, B_max),
      "Consider increasing B_max or relaxing rel_se_target.")

  final_chk <- .mc_stopping_rule(alphas, q, rel_se_target)
  n_failed  <- B_done - length(alphas)

  list(
    alpha_robust = final_chk$quantile_est,
    quantile     = q,
    se           = final_chk$se,
    rel_se       = final_chk$rel_se,
    B_final      = B_done,
    n_valid      = length(alphas),
    n_failed     = n_failed,
    alphas       = alphas,
    converged    = converged
  )
}
