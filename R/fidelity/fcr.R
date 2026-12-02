#' Composite reliability (McDonald's omega / classical test theory)
#'
#' F_CR = (sum lambda)^2 / ((sum lambda)^2 + sum psi)
#'
#' This equals McDonald's omega_total for a one-factor model with standardised
#' factor loadings \code{lambda} and error variances \code{psi}.
#'
#' @param lambda Numeric vector of standardised factor loadings.
#' @param psi    Numeric vector of error variances (same length as lambda).
#'               Must all be >= 0.
#'
#' @return Numeric scalar in [0, 1].
#' @export
composite_reliability <- function(lambda, psi) {
  if (!is.numeric(lambda) || length(lambda) == 0L || any(!is.finite(lambda)))
    stop("'lambda' must be a non-empty finite numeric vector.", call. = FALSE)

  if (!is.numeric(psi) || length(psi) != length(lambda) || any(!is.finite(psi)))
    stop("'psi' must be a finite numeric vector of the same length as 'lambda'.",
         call. = FALSE)

  if (any(psi < 0))
    stop("All values of 'psi' must be >= 0.", call. = FALSE)

  sum_lambda <- sum(lambda)
  numerator  <- sum_lambda^2
  denominator <- numerator + sum(psi)

  if (denominator < .Machine$double.eps)
    stop("Denominator of composite reliability is effectively zero.", call. = FALSE)

  F_CR <- numerator / denominator

  if (F_CR < 0 || F_CR > 1)
    fwas_warn(sprintf("Composite reliability = %.4f outside [0,1]; check inputs.",
                      F_CR), level = "fidelity")

  F_CR
}


#' Generalisability coefficient from G-theory (REML variance components)
#'
#' Fits a random-effects model using lme4::lmer and extracts variance components
#' to compute the generalisability coefficient:
#'
#'   R_M = sigma^2_p / (sigma^2_p + sigma^2_pi/n_items + sigma^2_e/(n_items*n_raters))
#'
#' @param data    Data frame containing the measurement data.
#' @param formula A lme4 mixed-model formula specifying persons, items, occasions,
#'                and other facets as random effects.  Example:
#'                \code{score ~ (1|person) + (1|item) + (1|person:item)}.
#' @param n_items   Integer >= 1. Number of items in the universe of
#'                  generalisation.
#' @param n_raters  Integer >= 1. Number of raters (default 1).
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{R_M}{Generalisability coefficient (numeric scalar).}
#'     \item{variance_components}{Named numeric vector of variance components.}
#'     \item{model}{The fitted lme4 model object.}
#'   }
#' @export
gtheory_reml <- function(data, formula, n_items = 1L, n_raters = 1L) {
  if (!is.data.frame(data))
    stop("'data' must be a data frame.", call. = FALSE)

  if (!inherits(formula, "formula"))
    stop("'formula' must be a formula object.", call. = FALSE)

  if (!is.numeric(n_items)  || length(n_items)  != 1L || n_items  < 1L)
    stop("'n_items' must be a positive integer.",  call. = FALSE)
  if (!is.numeric(n_raters) || length(n_raters) != 1L || n_raters < 1L)
    stop("'n_raters' must be a positive integer.", call. = FALSE)

  n_items  <- as.integer(n_items)
  n_raters <- as.integer(n_raters)

  # Fit model; propagate any lme4 errors clearly
  model <- tryCatch(
    lme4::lmer(formula, data = data, REML = TRUE),
    error = function(e)
      stop(sprintf("lme4::lmer failed: %s", conditionMessage(e)), call. = FALSE)
  )

  vc_obj  <- lme4::VarCorr(model)
  vc_df   <- as.data.frame(vc_obj)
  # VarCorr returns a data frame with columns grp, var1, var2, vcov, sdcor
  # We want the variance (vcov) for each grouping factor
  variances <- stats::setNames(vc_df$vcov, vc_df$grp)

  # Residual variance
  sigma2_e <- attr(vc_obj, "sc")^2

  # Identify person variance: look for a random effect named "person" or first
  # listed.  Callers should ensure the formula uses "person" as the random ID.
  person_key <- grep("^person$", names(variances), value = TRUE, ignore.case = TRUE)
  if (length(person_key) == 0L)
    person_key <- names(variances)[1L]   # fallback to first listed

  sigma2_p <- variances[[person_key[[1L]]]]

  # Person-by-item interaction variance (if present)
  pi_key <- grep("person.*item|item.*person", names(variances),
                 value = TRUE, ignore.case = TRUE)
  sigma2_pi <- if (length(pi_key) > 0L) variances[[pi_key[[1L]]]] else 0

  denom <- sigma2_p +
           sigma2_pi / n_items +
           sigma2_e  / (n_items * n_raters)

  if (denom < .Machine$double.eps)
    stop("Denominator of G-coefficient is effectively zero; check model.",
         call. = FALSE)

  R_M <- sigma2_p / denom

  if (R_M < 0 || R_M > 1)
    fwas_warn(sprintf("G-coefficient R_M = %.4f outside [0,1]; check variance components.",
                      R_M), level = "fidelity")

  list(
    R_M = R_M,
    variance_components = c(variances, residual = sigma2_e),
    model = model
  )
}
