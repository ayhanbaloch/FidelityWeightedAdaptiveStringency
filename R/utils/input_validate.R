#' Construct and validate FWAS inputs (Phase 0 Input Catalog)
#'
#' @param n           Integer >= 2. Sample size of the target study.
#' @param DAG         An igraph directed graph representing the causal DAG.
#' @param beta_edges  Named numeric vector of standardised path coefficients.
#'                    Names must be "from|to" or igraph edge IDs.
#' @param R_M         Numeric in (0, 1]. Measurement reliability / generalisability.
#' @param hist_effects Data frame with columns \code{theta_hat} and \code{se}
#'                    from historical or replicated studies.
#' @param replic_data  Data frame of replication study data (may be NULL).
#' @param X_evidence  Numeric vector or matrix of auxiliary evidence weights.
#' @param QALE_table  Data frame with columns \code{age}, \code{QALE}, \code{u}.
#'                    If QALE_discounted = TRUE it must also contain \code{LE}.
#' @param harm_rate   Numeric >= 0. Baseline harm rate per unit exposure.
#' @param kappa_FP    Numeric > 0. Rate of adoption reversal (false positive cost).
#' @param kappa_FN    Numeric > 0. Rate of beneficial adoption (false negative cost).
#' @param r           Numeric >= 0. Discount rate.
#' @param pilot       Optional data frame of pilot study data.
#' @param B_mc        Optional integer >= 1. Monte Carlo sample size.
#' @param endpoint_type Character; one of \code{"continuous"} or \code{"survival"}.
#' @param QALE_discounted Logical. Whether QALE_table already incorporates discounting.
#' @param sigma_ref   Numeric > 0. Reference SD for standardisation (default 0.30).
#' @param verbose     Logical. Emit informational messages (default TRUE).
#'
#' @return An object of class \code{"fwas_inputs"}.
#' @export
fwas_inputs <- function(n,
                        DAG,
                        beta_edges,
                        R_M,
                        hist_effects,
                        replic_data,
                        X_evidence,
                        QALE_table,
                        harm_rate,
                        kappa_FP,
                        kappa_FN,
                        r,
                        pilot            = NULL,
                        B_mc             = NULL,
                        endpoint_type    = "continuous",
                        QALE_discounted  = FALSE,
                        sigma_ref        = 0.30,
                        verbose          = TRUE) {

  # ---- scalar numerics -------------------------------------------------------
  .check_scalar_numeric <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x))
      stop(sprintf("'%s' must be a single finite numeric value.", name),
           call. = FALSE)
  }

  .check_scalar_numeric(n,         "n")
  .check_scalar_numeric(R_M,       "R_M")
  .check_scalar_numeric(harm_rate, "harm_rate")
  .check_scalar_numeric(kappa_FP,  "kappa_FP")
  .check_scalar_numeric(kappa_FN,  "kappa_FN")
  .check_scalar_numeric(r,         "r")
  .check_scalar_numeric(sigma_ref, "sigma_ref")

  # ---- range checks ----------------------------------------------------------
  if (n < 2L)
    stop("'n' must be >= 2.", call. = FALSE)

  if (R_M <= 0 || R_M > 1)
    stop("'R_M' must be in (0, 1].", call. = FALSE)

  if (harm_rate < 0)
    stop("'harm_rate' must be >= 0.", call. = FALSE)

  if (kappa_FP <= 0)
    stop("'kappa_FP' must be > 0.", call. = FALSE)

  if (kappa_FN <= 0)
    stop("'kappa_FN' must be > 0.", call. = FALSE)

  if (r < 0)
    stop("'r' must be >= 0.", call. = FALSE)

  if (sigma_ref <= 0)
    stop("'sigma_ref' must be > 0.", call. = FALSE)

  # ---- endpoint_type ---------------------------------------------------------
  endpoint_type <- match.arg(endpoint_type, c("continuous", "survival"))

  # ---- logical flags ---------------------------------------------------------
  if (!is.logical(QALE_discounted) || length(QALE_discounted) != 1L)
    stop("'QALE_discounted' must be a single logical value.", call. = FALSE)

  if (!is.logical(verbose) || length(verbose) != 1L)
    stop("'verbose' must be a single logical value.", call. = FALSE)

  # ---- DAG -------------------------------------------------------------------
  if (!inherits(DAG, "igraph"))
    stop("'DAG' must be an igraph object.", call. = FALSE)

  if (!igraph::is_dag(DAG))
    stop("'DAG' must be a valid directed acyclic graph (no cycles).", call. = FALSE)

  # ---- beta_edges ------------------------------------------------------------
  if (!is.numeric(beta_edges))
    stop("'beta_edges' must be a named numeric vector.", call. = FALSE)

  if (is.null(names(beta_edges)) || any(nchar(names(beta_edges)) == 0L))
    stop("All elements of 'beta_edges' must be named.", call. = FALSE)

  # ---- QALE_table ------------------------------------------------------------
  if (!is.data.frame(QALE_table))
    stop("'QALE_table' must be a data frame.", call. = FALSE)

  required_qale_cols <- c("age", "QALE", "u")
  missing_qale <- setdiff(required_qale_cols, names(QALE_table))
  if (length(missing_qale) > 0L)
    stop(sprintf("'QALE_table' is missing required column(s): %s.",
                 paste(missing_qale, collapse = ", ")), call. = FALSE)

  # Duration caps ALWAYS use undiscounted LE, never QALE (even when QALE is undiscounted).
  # Capping at QALE (which sums discounted utility) conflates benefit accumulation
  # with the duration horizon and leads to underestimated effective follow-up.
  if (!("LE" %in% names(QALE_table)))
    stop(paste0("'QALE_table' must contain column 'LE' (undiscounted life expectancy). ",
                "Duration caps always use LE; never QALE."), call. = FALSE)

  # ---- hist_effects ----------------------------------------------------------
  if (!is.data.frame(hist_effects))
    stop("'hist_effects' must be a data frame.", call. = FALSE)

  required_hist_cols <- c("theta_hat", "se")
  missing_hist <- setdiff(required_hist_cols, names(hist_effects))
  if (length(missing_hist) > 0L)
    stop(sprintf("'hist_effects' is missing required column(s): %s.",
                 paste(missing_hist, collapse = ", ")), call. = FALSE)

  if (any(hist_effects$se <= 0, na.rm = TRUE))
    stop("All 'se' values in 'hist_effects' must be > 0.", call. = FALSE)

  # ---- optional B_mc ---------------------------------------------------------
  if (!is.null(B_mc)) {
    if (!is.numeric(B_mc) || length(B_mc) != 1L || B_mc < 1L || B_mc != round(B_mc))
      stop("'B_mc' must be a positive integer.", call. = FALSE)
    B_mc <- as.integer(B_mc)
  }

  # ---- optional pilot --------------------------------------------------------
  if (!is.null(pilot) && !is.data.frame(pilot))
    stop("'pilot', when provided, must be a data frame.", call. = FALSE)

  # ---- X_evidence ------------------------------------------------------------
  if (!is.numeric(X_evidence))
    stop("'X_evidence' must be numeric.", call. = FALSE)

  structure(
    list(
      n               = as.integer(n),
      DAG             = DAG,
      beta_edges      = beta_edges,
      R_M             = R_M,
      hist_effects    = hist_effects,
      replic_data     = replic_data,
      X_evidence      = X_evidence,
      QALE_table      = QALE_table,
      harm_rate       = harm_rate,
      kappa_FP        = kappa_FP,
      kappa_FN        = kappa_FN,
      r               = r,
      pilot           = pilot,
      B_mc            = B_mc,
      endpoint_type   = endpoint_type,
      QALE_discounted = QALE_discounted,
      sigma_ref       = sigma_ref,
      verbose         = verbose
    ),
    class = "fwas_inputs"
  )
}

#' @export
print.fwas_inputs <- function(x, ...) {
  cat("FWAS inputs object\n")
  cat(sprintf("  n             : %d\n",   x$n))
  cat(sprintf("  endpoint_type : %s\n",   x$endpoint_type))
  cat(sprintf("  R_M           : %.4f\n", x$R_M))
  cat(sprintf("  r (discount)  : %.4f\n", x$r))
  cat(sprintf("  kappa_FP      : %.4f\n", x$kappa_FP))
  cat(sprintf("  kappa_FN      : %.4f\n", x$kappa_FN))
  cat(sprintf("  harm_rate     : %.4f\n", x$harm_rate))
  cat(sprintf("  QALE_discount : %s\n",   x$QALE_discounted))
  invisible(x)
}
