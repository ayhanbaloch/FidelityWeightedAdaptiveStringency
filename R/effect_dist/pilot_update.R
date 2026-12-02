# pilot_update.R
# Bayesian update of g(theta) with a pilot study estimate (conjugate normal-normal for MAP component).

#' Update g_params MAP component with a pilot study observation
#'
#' Conjugate normal-normal update for the MAP normal component:
#'   mu_post  = (mu_map/tau_map^2 + theta_hat_pilot/se_pilot^2) / (1/tau_map^2 + 1/se_pilot^2)
#'   tau_post^2 = 1 / (1/tau_map^2 + 1/se_pilot^2)
#'
#' The half-normal g_ref component is unchanged (posterior update not closed-form;
#' the mixture weight eta is kept fixed — full numerical normalisation deferred to eval_lambda).
#'
#' @param g_params list from assemble_g()
#' @param theta_hat_pilot scalar pilot effect estimate
#' @param se_pilot scalar pilot standard error
#' @return updated g_params with mu_map = mu_post, tau_map = tau_post
update_g_pilot <- function(g_params, theta_hat_pilot, se_pilot) {
  theta_hat_pilot <- as.numeric(theta_hat_pilot)
  se_pilot        <- as.numeric(se_pilot)

  if (length(theta_hat_pilot) != 1L) stop("theta_hat_pilot must be a scalar")
  if (length(se_pilot) != 1L)        stop("se_pilot must be a scalar")
  if (se_pilot <= 0)                 stop("se_pilot must be positive")
  if (g_params$tau_map <= 0)         stop("tau_map must be positive")

  prec_prior  <- 1 / g_params$tau_map^2
  prec_data   <- 1 / se_pilot^2
  prec_post   <- prec_prior + prec_data

  mu_post  <- (g_params$mu_map * prec_prior + theta_hat_pilot * prec_data) / prec_post
  tau_post <- sqrt(1 / prec_post)

  # Store original parameters before overwriting
  updated <- g_params
  attr(updated, "pilot_updated")     <- TRUE
  attr(updated, "prior_mu_map")      <- g_params$mu_map
  attr(updated, "prior_tau_map")     <- g_params$tau_map
  attr(updated, "theta_hat_pilot")   <- theta_hat_pilot
  attr(updated, "se_pilot")          <- se_pilot

  updated$mu_map  <- mu_post
  updated$tau_map <- tau_post
  updated
}
