# bootstrap.R
# Parametric and non-parametric bootstrap for FWAS uncertainty quantification.

# Null-coalescing helper (not exported)
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Non-parametric bootstrap for the FWAS threshold
#'
#' Resamples hist_effects with replacement, refits the MAP prior on each
#' bootstrap sample, and recomputes alpha_point() holding all other inputs fixed.
#'
#' The \code{inputs} argument must be a list (or object inheriting from list) with:
#' \describe{
#'   \item{hist_effects}{Data frame with columns theta_hat and se.}
#'   \item{nu}{Numeric. F·√(e·I_n) (precomputed precision-fidelity product).}
#'   \item{g_params_base}{Named list with elements eta, gref_fit (and optionally
#'     mu_map, tau_map as starting values; they are overwritten per bootstrap draw).}
#'   \item{loss_fn_vec}{Vectorised loss function ℓ(θ).}
#'   \item{pi_prior}{Numeric. Per-hypothesis prior plausibility from EPPM.}
#'   \item{endpoint_type}{Character. "continuous", "binary", or "survival".}
#' }
#'
#' @param inputs  Named list with fields documented above.
#' @param n_boot  Integer. Number of bootstrap replicates (default 200).
#' @param seed    Integer. RNG seed for reproducibility (default 42).
#' @return List: alpha_boot (numeric vector), ci_95 (c(lo, hi)),
#'   mean_boot, sd_boot.
#' @export
fwas_bootstrap <- function(inputs, n_boot = 200L, seed = 42L) {
  if (!is.list(inputs))
    stop("inputs must be a list", call. = FALSE)
  required <- c("hist_effects", "nu", "g_params_base", "loss_fn_vec", "pi_prior")
  missing  <- setdiff(required, names(inputs))
  if (length(missing))
    stop(paste0("inputs is missing required fields: ", paste(missing, collapse = ", ")),
         call. = FALSE)

  n_boot <- as.integer(n_boot)
  if (n_boot < 10L) stop("n_boot must be >= 10", call. = FALSE)
  set.seed(seed)

  hist   <- inputs$hist_effects
  n_hist <- nrow(hist)
  ep     <- inputs$endpoint_type %||% "continuous"

  alpha_boot <- vapply(seq_len(n_boot), function(b) {
    idx_b  <- sample.int(n_hist, size = n_hist, replace = TRUE)
    hist_b <- hist[idx_b, , drop = FALSE]
    tryCatch({
      map_b <- fit_map_prior(
        hist_b$theta_hat, hist_b$se,
        robust_weight = inputs$robust_weight %||% 0.1
      )
      # Update mu_map / tau_map from bootstrap MAP fit; keep eta and sigma_ref
      g_b <- inputs$g_params_base
      g_b$mu_map  <- map_b$mu_h
      g_b$tau_map <- map_b$tau_h
      res <- alpha_point(
        nu            = inputs$nu,
        loss_fn_vec   = inputs$loss_fn_vec,
        g_params      = g_b,
        pi_prior      = inputs$pi_prior,
        endpoint_type = ep
      )
      if (!isTRUE(res$converged)) NA_real_ else res$alpha_star
    }, error = function(e) NA_real_)
  }, numeric(1L))

  valid <- alpha_boot[!is.na(alpha_boot)]
  ci_95 <- if (length(valid) >= 10L)
    stats::quantile(valid, probs = c(0.025, 0.975), names = FALSE)
  else {
    warning("Fewer than 10 valid bootstrap replicates; CI cannot be computed.",
            call. = FALSE)
    c(NA_real_, NA_real_)
  }

  list(
    alpha_boot = alpha_boot,
    ci_95      = c(lo = ci_95[1L], hi = ci_95[2L]),
    mean_boot  = mean(valid),
    sd_boot    = stats::sd(valid)
  )
}

#' Sensitivity analysis over a parameter grid
#'
#' Evaluates alpha_point() for each row of \code{param_grid}, varying n, F, pi,
#' or r while holding all other components of \code{inputs} fixed.
#'
#' The \code{inputs} argument must have:
#' \describe{
#'   \item{nu}{Baseline sqrt(n) * F (overridden by param_grid$n / param_grid$F).}
#'   \item{g_params_base}{Named list (eta, mu_map, tau_map, sigma_ref).}
#'   \item{loss_fn_vec}{Vectorised loss function.}
#'   \item{K}{Baseline K (overridden when param_grid has $pi or $r).}
#'   \item{C2_over_C1}{Numeric. For recomputing K when pi changes.}
#'   \item{ell_min}{Numeric. For recomputing K when pi changes.}
#'   \item{endpoint_type}{Character.}
#' }
#'
#' @param inputs     Named list with baseline configuration (see above).
#' @param param_grid Data frame with one or more columns: n, F, pi, r.
#' @return The param_grid data frame with an added column alpha_star.
#' @export
parametric_sensitivity <- function(inputs, param_grid) {
  if (!is.list(inputs))
    stop("inputs must be a list", call. = FALSE)
  if (!is.data.frame(param_grid))
    stop("param_grid must be a data frame", call. = FALSE)
  grid_cols <- intersect(names(param_grid), c("n", "F", "pi", "r"))
  if (length(grid_cols) == 0L)
    stop("param_grid must have at least one column in {n, F, pi, r}", call. = FALSE)

  ep      <- inputs$endpoint_type %||% "continuous"
  g_base  <- inputs$g_params_base
  base_nu <- inputs$nu %||% 1

  alpha_star_vec <- vapply(seq_len(nrow(param_grid)), function(i) {
    row  <- param_grid[i, , drop = FALSE]
    n_i  <- if ("n"  %in% names(row)) as.numeric(row[["n"]])  else NULL
    F_i  <- if ("F"  %in% names(row)) as.numeric(row[["F"]])  else NULL
    pi_i <- if ("pi" %in% names(row)) as.numeric(row[["pi"]]) else NULL

    # Recompute nu if n or F changed
    nu_i <- if (!is.null(n_i) || !is.null(F_i)) {
      n_use <- n_i %||% (base_nu^2 / (inputs$F_base %||% 1)^2)   # fallback
      F_use <- F_i %||% (inputs$F_base %||% 1)
      sqrt(n_use) * F_use
    } else {
      base_nu
    }

    # Resolve pi for this row (use grid value or base)
    pi_row <- if (!is.null(pi_i)) pi_i else inputs$pi_prior %||% 0.1

    tryCatch({
      res <- alpha_point(
        nu            = nu_i,
        loss_fn_vec   = inputs$loss_fn_vec,
        g_params      = g_base,
        pi_prior      = pi_row,
        endpoint_type = ep
      )
      if (!isTRUE(res$converged)) NA_real_ else res$alpha_star
    }, error = function(e) NA_real_)
  }, numeric(1L))

  out            <- param_grid
  out$alpha_star <- alpha_star_vec
  out
}
