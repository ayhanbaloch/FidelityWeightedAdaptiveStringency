# mixture.R
# Novelty-weighted mixture g(theta; N) = w(N)*g_MAP(theta) + (1-w(N))*g_ref(theta)
# w(N) = expit(eta0 - eta1*N): larger planned N -> more weight on g_ref.
#
# Marginal likelihood includes null atom (correction 7, supplement S6.2):
#   log[ (1-pi_j)*N(theta_hat_j; 0, se_j^2)
#        + pi_j*w_j*m_MAP(theta_hat_j, se_j)
#        + pi_j*(1-w_j)*m_ref(theta_hat_j, se_j) ]

#' Estimate mixture parameters (eta0, eta1) by marginal predictive log-likelihood
#'
#' @param theta_hat_new numeric vector of effect estimates for new/validation studies
#' @param se_new numeric vector of standard errors
#' @param pi_new numeric vector of per-study prior plausibilities in (0,1)
#' @param N_new numeric vector of planned sample sizes
#' @param map_fit result of fit_map_prior()
#' @param gref_fit result of fit_gref()
#' @return list(eta0, eta1, loglik, vcov, n_new_studies)
fit_mixture_weights <- function(theta_hat_new, se_new, pi_new, N_new,
                                map_fit, gref_fit) {
  theta_hat_new <- as.numeric(theta_hat_new)
  se_new        <- as.numeric(se_new)
  pi_new        <- as.numeric(pi_new)
  N_new         <- as.numeric(N_new)
  n_new         <- length(theta_hat_new)

  if (n_new < 1L) stop("At least one new study required")
  if (length(se_new)  != n_new) stop("se_new must have the same length as theta_hat_new")
  if (length(pi_new)  != n_new) stop("pi_new must have the same length as theta_hat_new")
  if (length(N_new)   != n_new) stop("N_new must have the same length as theta_hat_new")
  if (any(se_new <= 0)) stop("se_new must be positive")
  if (any(pi_new <= 0 | pi_new >= 1)) stop("pi_new must be in (0, 1)")
  if (any(N_new  <= 0)) stop("N_new must be positive")

  # Pre-compute marginal densities (constant across eta0, eta1)
  m_map  <- marginal_gmap(theta_hat_new, se_new, map_fit)
  m_ref  <- marginal_gref(theta_hat_new, se_new, gref_fit)
  m_null <- stats::dnorm(theta_hat_new, mean = 0, sd = se_new)

  eps <- .Machine$double.eps

  neg_loglik <- function(par) {
    eta0 <- par[1]; eta1 <- par[2]
    w_j  <- stats::plogis(eta0 - eta1 * N_new)
    mix  <- (1 - pi_new) * m_null + pi_new * (w_j * m_map + (1 - w_j) * m_ref)
    mix  <- pmax(mix, eps)
    -sum(log(mix))
  }

  res <- stats::optim(
    par     = c(0, 0),
    fn      = neg_loglik,
    method  = "L-BFGS-B",
    hessian = TRUE
  )

  eta0   <- res$par[1]; eta1 <- res$par[2]
  loglik <- -res$value

  vcov_eta <- tryCatch(solve(res$hessian),
                       error = function(e) matrix(NA_real_, 2L, 2L))

  list(
    eta0          = eta0,
    eta1          = eta1,
    loglik        = loglik,
    vcov          = vcov_eta,
    n_new_studies = n_new
  )
}

#' Assemble g_params for the mixture distribution
#'
#' @param map_fit result of fit_map_prior()
#' @param gref_fit result of fit_gref()
#' @param eta0 intercept for logistic weight (scalar)
#' @param eta1 slope on N for logistic weight (scalar)
#' @param pilot optional list(theta_hat, se) for pilot update; if not NULL calls update_g_pilot()
#' @return g_params list
assemble_g <- function(map_fit, gref_fit, eta0, eta1, pilot = NULL) {
  if (!is.numeric(eta0) || length(eta0) != 1L) stop("eta0 must be a scalar")
  if (!is.numeric(eta1) || length(eta1) != 1L) stop("eta1 must be a scalar")

  g_params <- list(
    eta0     = eta0,
    eta1     = eta1,
    mu_map   = map_fit$mu_h,
    tau_map  = map_fit$tau_h,
    gref_fit = gref_fit
  )

  if (!is.null(pilot)) {
    g_params <- update_g_pilot(
      g_params        = g_params,
      theta_hat_pilot = pilot$theta_hat,
      se_pilot        = pilot$se
    )
  }

  g_params
}

#' Density of the full mixture g(theta; N) = w(N)*g_MAP(theta) + (1-w(N))*g_ref(theta)
#'
#' @param theta numeric vector of effect sizes
#' @param g_params list from assemble_g()
#' @param N_plan planned sample size for this study (scalar); determines w = expit(eta0-eta1*N)
#' @param log logical; return log-density?
#' @return numeric vector
dg_mixture <- function(theta, g_params, N_plan, log = FALSE) {
  if (!is.numeric(N_plan) || length(N_plan) != 1L || N_plan <= 0)
    stop("N_plan must be a single positive number")

  w     <- stats::plogis(g_params$eta0 - g_params$eta1 * N_plan)
  d_map <- stats::dnorm(theta, mean = g_params$mu_map, sd = g_params$tau_map)
  d_ref <- dgref(theta, gref_fit = g_params$gref_fit, log = FALSE)
  mix   <- w * d_map + (1 - w) * d_ref

  if (log) log(pmax(mix, .Machine$double.eps)) else mix
}
