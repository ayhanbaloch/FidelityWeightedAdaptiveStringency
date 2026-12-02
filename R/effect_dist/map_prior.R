# map_prior.R
# MAP prior component g_MAP via REML random-effects meta-analysis (Neuenschwander et al. 2010 framework).
# Robust MAP = mixture of meta-analytic normal and vague normal component.
# Estimation: REML profile log-likelihood (integrates out mu under flat prior).

#' Fit MAP prior from historical effect estimates using REML
#'
#' REML profile log-likelihood:
#'   ell_REML(tau) = -1/2 * [sum_i log(se_i^2+tau^2) + Q(tau) + log(sum_i w_i(tau))]
#'   where w_i = 1/(se_i^2+tau^2), Q = sum_i w_i*(theta_i - mu_hat)^2, mu_hat = sum(w_i*theta_i)/sum(w_i)
#'
#' @param theta_hat numeric vector of historical estimates
#' @param se numeric vector of standard errors
#' @param robust_weight weight for vague N(0, 100) component (Neuenschwander robust MAP)
#' @return list(mu_h, tau_h, loglik_reml, vcov, n_studies, robust_weight)
fit_map_prior <- function(theta_hat, se, robust_weight = 0.1) {
  theta_hat <- as.numeric(theta_hat)
  se        <- as.numeric(se)
  n         <- length(theta_hat)
  if (n < 2L)          stop("At least 2 historical studies required")
  if (length(se) != n) stop("theta_hat and se must have the same length")
  if (any(se <= 0))    stop("se must be positive")
  if (robust_weight < 0 || robust_weight >= 1) stop("robust_weight must be in [0, 1)")

  # REML profile log-likelihood (maximise over tau >= 0)
  reml_pll <- function(tau) {
    tau  <- max(tau, 0)
    v_i  <- se^2 + tau^2
    w_i  <- 1 / v_i
    W    <- sum(w_i)
    mu_t <- sum(w_i * theta_hat) / W
    Q    <- sum(w_i * (theta_hat - mu_t)^2)
    -0.5 * (sum(log(v_i)) + Q + log(W))
  }

  upper_tau <- max(10, 3 * stats::sd(theta_hat))
  res       <- stats::optimize(reml_pll, interval = c(0, upper_tau), maximum = TRUE)
  tau_hat   <- max(res$maximum, 0)

  # mu_hat at tau_hat
  v_i    <- se^2 + tau_hat^2
  w_i    <- 1 / v_i
  mu_hat <- sum(w_i * theta_hat) / sum(w_i)

  # Approximate vcov via numerical Hessian of full ML joint in (mu, log_tau) space
  # (used by sample_map_posterior for Laplace draws)
  neg_mll <- function(par) {
    mu_h  <- par[1]
    tau_h <- exp(par[2])
    v_i   <- se^2 + tau_h^2
    -sum(stats::dnorm(theta_hat, mean = mu_h, sd = sqrt(v_i), log = TRUE))
  }
  log_tau_hat <- log(max(tau_hat, 1e-4))
  hess <- tryCatch(
    stats::optimHess(c(mu_hat, log_tau_hat), neg_mll),
    error = function(e) matrix(NA_real_, 2L, 2L)
  )
  vcov_lt <- tryCatch(solve(hess),
                      error = function(e) matrix(NA_real_, 2L, 2L))

  list(
    mu_h          = mu_hat,
    tau_h         = tau_hat,
    loglik_reml   = res$objective,
    vcov          = vcov_lt,    # in (mu_h, log(tau_h)) parameterisation
    n_studies     = n,
    robust_weight = robust_weight
  )
}

#' Robust MAP density g_MAP
#'
#' g_MAP(theta) = (1 - rw) * N(theta; mu_h, tau_h^2) + rw * N(theta; 0, 100)
#'
#' @param theta numeric vector
#' @param map_fit result of fit_map_prior()
#' @param log logical; return log-density?
#' @return numeric vector
dgmap <- function(theta, map_fit, log = FALSE) {
  rw    <- map_fit$robust_weight
  mu_h  <- map_fit$mu_h
  tau_h <- map_fit$tau_h

  d_meta  <- stats::dnorm(theta, mean = mu_h, sd = tau_h)
  d_vague <- stats::dnorm(theta, mean = 0,    sd = 10)   # N(0,100): sd=10

  mix <- (1 - rw) * d_meta + rw * d_vague
  if (log) log(pmax(mix, .Machine$double.eps)) else mix
}

#' Sample (mu_h, tau_h) from approximate Laplace posterior
#'
#' MVN in (mu_h, log(tau_h)) space at the REML/ML mode.
#'
#' @param map_fit result of fit_map_prior()
#' @param n_draws number of draws
#' @return matrix n_draws x 2 with columns mu_h, tau_h
sample_map_posterior <- function(map_fit, n_draws = 1000L) {
  n_draws <- as.integer(n_draws)
  if (n_draws < 1L) stop("n_draws must be >= 1")

  vcov_lt <- map_fit$vcov
  if (anyNA(vcov_lt)) vcov_lt <- diag(c(0.01, 0.01))

  mode <- c(map_fit$mu_h, log(max(map_fit$tau_h, 1e-4)))

  R <- tryCatch(chol(vcov_lt),
                error = function(e) chol(vcov_lt + diag(1e-6, 2L)))

  z   <- matrix(stats::rnorm(n_draws * 2L), nrow = n_draws, ncol = 2L)
  raw <- sweep(z %*% R, 2L, mode, "+")

  out <- cbind(raw[, 1L], exp(raw[, 2L]))
  colnames(out) <- c("mu_h", "tau_h")
  out
}

#' Marginal predictive density m_MAP(theta_hat)
#'
#' m_MAP = (1-rw)*N(theta_hat; mu_h, se^2+tau_h^2) + rw*N(theta_hat; 0, se^2+100)
#'
#' @param theta_hat observed effects (vectorised)
#' @param se standard errors (vectorised)
#' @param map_fit result of fit_map_prior()
#' @return numeric vector
marginal_gmap <- function(theta_hat, se, map_fit) {
  theta_hat <- as.numeric(theta_hat)
  se        <- as.numeric(se)
  if (length(se) == 1L) se <- rep(se, length(theta_hat))
  if (length(theta_hat) != length(se)) stop("theta_hat and se must have the same length")
  if (any(se <= 0)) stop("se must be positive")

  rw    <- map_fit$robust_weight
  mu_h  <- map_fit$mu_h
  tau_h <- map_fit$tau_h

  d_meta  <- stats::dnorm(theta_hat, mean = mu_h, sd = sqrt(se^2 + tau_h^2))
  d_vague <- stats::dnorm(theta_hat, mean = 0,    sd = sqrt(se^2 + 100))

  (1 - rw) * d_meta + rw * d_vague
}
