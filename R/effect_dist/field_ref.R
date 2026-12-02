# field_ref.R
# Field reference distribution g_ref: mixture of half-normals fitted by EM with BIC model selection.
# g_ref(theta) = sum_k w_k * (2/sigma_k) * phi(theta/sigma_k),  theta > 0
# Reference: Van Zwet & Cator (2021); EM fitting on observed |effect sizes|.

#' Fit g_ref as mixture of K half-normals, K chosen by BIC
#'
#' @param theta_hist numeric vector of historical effect sizes (absolute values used internally)
#' @param max_components maximum K to try
#' @param em_tol EM convergence tolerance on log-likelihood change
#' @param em_maxit maximum EM iterations per K
#' @return list(weights, sigmas, K, loglik, BIC, all_BICs, type)
fit_gref <- function(theta_hist, max_components = 5L,
                     em_tol = 1e-8, em_maxit = 500L) {
  theta_hist    <- abs(as.numeric(theta_hist))
  theta_hist    <- theta_hist[is.finite(theta_hist) & theta_hist > 0]
  n             <- length(theta_hist)
  if (n < 2L) stop("At least 2 positive historical effects required for g_ref")
  max_components <- min(as.integer(max_components), n %/% 2L + 1L)

  fit_em_k <- function(K) {
    # Initialise sigma_k from equal-quantile groups
    q_probs <- seq(0, 1, length.out = K + 2L)[-c(1L, K + 2L)]
    sigmas  <- as.numeric(stats::quantile(theta_hist, q_probs))
    sigmas  <- pmax(sigmas, 1e-4)
    weights <- rep(1 / K, K)

    loglik_prev <- -Inf
    resp        <- matrix(0, nrow = n, ncol = K)

    for (iter in seq_len(em_maxit)) {
      # E-step: log-responsibilities (log w_k + log half-normal density)
      log_d <- matrix(NA_real_, n, K)
      for (k in seq_len(K)) {
        log_d[, k] <- log(weights[k]) + log(2) +
          stats::dnorm(theta_hist, mean = 0, sd = sigmas[k], log = TRUE)
      }
      # Row-wise log-sum-exp for numerical stability
      log_row_max <- apply(log_d, 1L, max)
      log_denom   <- log_row_max + log(rowSums(exp(log_d - log_row_max)))
      resp        <- exp(log_d - log_denom)

      loglik <- sum(log_denom)

      # M-step
      n_k     <- colSums(resp)
      # Guard empty components
      n_k     <- pmax(n_k, .Machine$double.eps)
      weights <- n_k / n
      # For half-normal N(0,sigma^2)|_{>0}: E[X^2] = sigma^2, so MLE sigma^2 = sum r_ik*x_i^2 / sum r_ik
      sigmas  <- sqrt(colSums(resp * matrix(rep(theta_hist^2, K), n, K)) / n_k)
      sigmas  <- pmax(sigmas, 1e-4)

      if (abs(loglik - loglik_prev) < em_tol) break
      loglik_prev <- loglik
    }

    # BIC: 2K-1 free params (K sigmas + K-1 free weights)
    n_par <- 2L * K - 1L
    bic   <- -2 * loglik + n_par * log(n)

    list(weights = weights, sigmas = sigmas, K = K, loglik = loglik, BIC = bic)
  }

  fits <- lapply(seq_len(max_components), fit_em_k)
  bics <- vapply(fits, `[[`, numeric(1L), "BIC")
  best <- which.min(bics)
  f    <- fits[[best]]

  structure(
    list(weights      = f$weights,
         sigmas       = f$sigmas,
         components   = data.frame(sigma = f$sigmas, weight = f$weights),
         n_components = f$K,
         K            = f$K,
         loglik       = f$loglik,
         BIC          = f$BIC,
         all_BICs     = setNames(bics, paste0("K", seq_along(bics))),
         type         = "half_normal_mixture"),
    class = "gref_fit"
  )
}

#' Half-normal mixture density g_ref
#' @param theta numeric vector (density = 0 for theta <= 0)
#' @param gref_fit result of fit_gref()
#' @param log logical; return log-density?
#' @return numeric vector
dgref <- function(theta, gref_fit, log = FALSE) {
  theta <- as.numeric(theta)
  out   <- numeric(length(theta))
  pos   <- theta > 0

  if (any(pos)) {
    d_mat <- matrix(NA_real_, sum(pos), gref_fit$K)
    for (k in seq_len(gref_fit$K)) {
      d_mat[, k] <- gref_fit$weights[k] * 2 *
        stats::dnorm(theta[pos], mean = 0, sd = gref_fit$sigmas[k])
    }
    out[pos] <- rowSums(d_mat)
  }

  if (log) {
    result        <- rep(-Inf, length(theta))
    result[pos]   <- log(pmax(out[pos], .Machine$double.eps))
    return(result)
  }
  out
}

#' Sample from g_ref mixture
#' @param n number of draws
#' @param gref_fit result of fit_gref()
#' @return positive numeric vector of length n
rgref <- function(n, gref_fit) {
  comp <- sample.int(gref_fit$K, size = n, replace = TRUE, prob = gref_fit$weights)
  abs(stats::rnorm(n, mean = 0, sd = gref_fit$sigmas[comp]))
}

#' Marginal predictive density m_ref(theta_hat) for mixture of half-normals
#'
#' For component k: closed-form convolution with N(theta_hat; theta, se^2)
#'   m_ref_k = 2 * N(theta_hat; 0, se^2+sigma_k^2) * Phi(theta_hat * sqrt(A_k) / se)
#'   A_k = sigma_k^2 / (se^2 + sigma_k^2)
#' Final: sum_k w_k * m_ref_k
#'
#' @param theta_hat observed effect estimates (vectorised)
#' @param se standard errors (vectorised)
#' @param gref_fit result of fit_gref()
#' @return numeric vector of marginal densities
marginal_gref <- function(theta_hat, se, gref_fit) {
  theta_hat <- as.numeric(theta_hat)
  se        <- as.numeric(se)
  if (length(se) == 1L) se <- rep(se, length(theta_hat))
  if (length(theta_hat) != length(se)) stop("theta_hat and se must have the same length")
  if (any(se <= 0)) stop("se must be positive")

  out <- numeric(length(theta_hat))
  for (k in seq_len(gref_fit$K)) {
    sigma_k <- gref_fit$sigmas[k]
    v_k     <- se^2 + sigma_k^2
    A_k     <- sigma_k^2 / v_k
    m_k     <- 2 * stats::dnorm(theta_hat, mean = 0, sd = sqrt(v_k)) *
               stats::pnorm(theta_hat * sqrt(A_k) / se)
    out     <- out + gref_fit$weights[k] * m_k
  }
  out
}
