#' Compute error lifetime weight for a single error type
#'
#' The expected discounted duration of an error persisting at rate kappa
#' under continuous discounting at rate r is 1 / (r + kappa).
#'
#' @param r     Numeric >= 0. Discount rate.
#' @param kappa Numeric > 0. Reversal / adoption rate for the error type.
#'
#' @return Numeric scalar w = 1 / (r + kappa).
#' @export
lifetime_w <- function(r, kappa) {
  if (!is.numeric(r)     || length(r)     != 1L || !is.finite(r)     || r < 0)
    stop("'r' must be a single finite numeric >= 0.", call. = FALSE)
  if (!is.numeric(kappa) || length(kappa) != 1L || !is.finite(kappa) || kappa <= 0)
    stop("'kappa' must be a single finite numeric > 0.", call. = FALSE)

  1 / (r + kappa)
}

#' Compute false-positive and false-negative error lifetime weights
#'
#' @param r        Numeric >= 0. Discount rate.
#' @param kappa_FP Numeric > 0. Rate at which a false-positive recommendation
#'                 is reversed (adoption reversal rate).
#' @param kappa_FN Numeric > 0. Rate at which a false-negative recommendation
#'                 is corrected (beneficial adoption rate).
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{w_FP}{False-positive lifetime weight = 1 / (r + kappa_FP).}
#'     \item{w_FN}{False-negative lifetime weight = 1 / (r + kappa_FN).}
#'   }
#' @export
error_weights <- function(r, kappa_FP, kappa_FN) {
  list(
    w_FP = lifetime_w(r, kappa_FP),
    w_FN = lifetime_w(r, kappa_FN)
  )
}
