# fwas.R
# Main entry point for the FWAS package.
# Dispatches to fwas_rct() or fwas_gwas() and provides S3 generics for
# plot() and a diagnostics helper.

#' Compute an Empirically Calibrated Significance Threshold (FWAS)
#'
#' Main entry point.  Dispatches to \code{\link{fwas_rct}} (clinical trial)
#' or \code{\link{fwas_gwas}} (genome-wide association) based on \code{mode}.
#'
#' @param inputs     An \code{"fwas_inputs"} object from \code{\link{fwas_inputs}}.
#' @param mode       Character.  One of \code{"rct"} (default) or \code{"gwas"}.
#' @param ...        Additional arguments passed to the mode-specific wrapper
#'   (\code{gwas_params} list for GWAS mode).
#'
#' @return An S3 object of class \code{"fwas_result"}.  See
#'   \code{\link{fwas_rct}} for the full slot description.
#'
#' @examples
#' \dontrun{
#' res <- fwas(my_inputs, mode = "rct")
#' print(res)
#' plot(res, type = "lambda")
#' fwas_diagnostics(res)
#' }
#' @export
fwas <- function(inputs, mode = c("rct", "gwas"), ...) {
  mode <- match.arg(mode)

  .reset_warnings()

  tryCatch(
    {
      switch(mode,
        rct  = fwas_rct(inputs),
        gwas = fwas_gwas(inputs, ...)
      )
    },
    error = function(e) {
      msg <- conditionMessage(e)
      stop(
        sprintf(
          paste0("FWAS pipeline failed in mode = '%s'.\n",
                 "Error: %s\n",
                 "Check your inputs with print(inputs) or validate them with fwas_inputs()."),
          mode, msg
        ),
        call. = FALSE
      )
    }
  )
}


# =============================================================================
# plot.fwas_result
# =============================================================================

#' Plot diagnostics for a fwas_result object
#'
#' @param x     A \code{fwas_result} object.
#' @param type  Character. One of:
#'   \describe{
#'     \item{\code{"lambda"}}{Λ(z) profile with z* marked and horizontal K line.}
#'     \item{\code{"sensitivity"}}{Sensitivity of α* to F, π, and n.}
#'     \item{\code{"uncertainty"}}{Density of MC draws {α*(ω_b)} (requires MC).}
#'   }
#' @param ...   Further graphical parameters (passed to ggplot2 theme).
#'
#' @return A \code{ggplot} object (invisibly).
#' @export
plot.fwas_result <- function(x, type = c("lambda", "sensitivity", "uncertainty"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop(paste0(
      "Package 'ggplot2' is required for plot.fwas_result() but is not installed.\n",
      "Install it with: install.packages('ggplot2')"),
      call. = FALSE)

  type <- match.arg(type)

  switch(type,
    lambda      = .plot_lambda(x, ...),
    sensitivity = .plot_sensitivity(x, ...),
    uncertainty = .plot_uncertainty(x, ...)
  )
}


# ---------------------------------------------------------------------------
# Lambda profile plot
# ---------------------------------------------------------------------------
.plot_lambda <- function(x, ...) {
  lp <- x$lambda_profile
  if (is.null(lp) || nrow(lp) == 0L || all(is.na(lp$Lambda))) {
    message("Lambda profile not available; cannot plot.")
    return(invisible(NULL))
  }

  K_val  <- unique(lp$K)[1L]
  zstar  <- x$zstar
  alpha_pt <- x$alpha_point

  p <- ggplot2::ggplot(lp, ggplot2::aes(x = .data[["z"]], y = .data[["Lambda"]])) +
    ggplot2::geom_line(colour = "#6366f1", linewidth = 1) +
    ggplot2::geom_hline(yintercept = K_val, linetype = "dashed",
                         colour = "#f59e0b", linewidth = 0.8) +
    ggplot2::annotate("text", x = max(lp$z) * 0.9, y = K_val,
                       label = sprintf("K = %.4g", K_val),
                       hjust = 1, vjust = -0.4, colour = "#f59e0b", size = 3.5) +
    ggplot2::labs(
      title    = "FWAS Field Equation: Λ(z) Profile",
      subtitle = sprintf("α* = %.5f  (z* = %.4f)",
                         if (is.na(alpha_pt)) NA else alpha_pt,
                         if (is.na(zstar))    NA else zstar),
      x        = "z (standardised threshold)",
      y        = "Λ(z)"
    ) +
    ggplot2::theme_minimal(base_size = 12)

  if (!is.na(zstar)) {
    p <- p +
      ggplot2::geom_vline(xintercept = zstar, linetype = "dotted",
                           colour = "#ef4444", linewidth = 0.8) +
      ggplot2::annotate("point", x = zstar, y = K_val,
                         colour = "#ef4444", size = 3)
  }

  invisible(print(p))
}


# ---------------------------------------------------------------------------
# Sensitivity plot: alpha* vs F, pi, n
# ---------------------------------------------------------------------------
.plot_sensitivity <- function(x, ...) {
  inp <- x$inputs
  g   <- x$.internals$g_params

  # Retrieve pre-built loss function and h+c/lambda from internals
  loss_fn_vec  <- x$.internals$loss_fn_vec
  h_plus_c_lam <- x$.internals$h_plus_c_lam

  if (is.null(g) || is.null(loss_fn_vec)) {
    message("Internal parameters not available for sensitivity plot.")
    return(invisible(NULL))
  }

  ep_type <- inp$endpoint_type %||% "continuous"
  pi_base <- x$pi_hat

  # --- sensitivity to F ---
  F_grid <- seq(0.1, 1, by = 0.05)
  alpha_F <- vapply(F_grid, function(f) {
    nu_i <- tryCatch(
      nu_compute(F = f, n_total = inp$n, endpoint = ep_type, events = inp$events),
      error = function(e) NA_real_
    )
    if (!is.numeric(nu_i) || is.na(nu_i)) return(NA_real_)
    tryCatch(alpha_point(nu_i, loss_fn_vec, g,
                         pi_prior          = pi_base,
                         h_plus_c_over_lam = h_plus_c_lam)$alpha_star,
             error = function(e) NA_real_)
  }, numeric(1L))

  # --- sensitivity to pi ---
  pi_grid <- seq(0.01, 0.50, by = 0.01)
  alpha_pi <- vapply(pi_grid, function(pi_i) {
    tryCatch(alpha_point(x$nu, loss_fn_vec, g,
                         pi_prior          = pi_i,
                         h_plus_c_over_lam = h_plus_c_lam)$alpha_star,
             error = function(e) NA_real_)
  }, numeric(1L))

  # --- sensitivity to n ---
  n_grid <- round(exp(seq(log(max(10, inp$n / 10)), log(inp$n * 10), length.out = 30)))
  alpha_n <- vapply(n_grid, function(n_i) {
    nu_i <- tryCatch(
      nu_compute(F = x$F, n_total = n_i, endpoint = ep_type, events = inp$events),
      error = function(e) NA_real_
    )
    if (!is.numeric(nu_i) || is.na(nu_i)) return(NA_real_)
    tryCatch(alpha_point(nu_i, loss_fn_vec, g,
                         pi_prior          = pi_base,
                         h_plus_c_over_lam = h_plus_c_lam)$alpha_star,
             error = function(e) NA_real_)
  }, numeric(1L))

  # Combine into long data frame for facet plot
  df <- rbind(
    data.frame(variable = "F",   x_val = F_grid,  alpha_star = alpha_F),
    data.frame(variable = "pi",  x_val = pi_grid, alpha_star = alpha_pi),
    data.frame(variable = "n",   x_val = n_grid,  alpha_star = alpha_n)
  )
  df <- df[!is.na(df$alpha_star), ]

  lab <- c(F = "Fidelity F", pi = "Prior plausibility π", n = "Sample size n")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["x_val"]], y = .data[["alpha_star"]])) +
    ggplot2::geom_line(colour = "#6366f1", linewidth = 1) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed",
                         colour = "#94a3b8", linewidth = 0.6) +
    ggplot2::facet_wrap(~ variable, scales = "free_x",
                         labeller = ggplot2::as_labeller(lab)) +
    ggplot2::labs(
      title = "FWAS Sensitivity Analysis",
      x     = "Parameter value",
      y     = "α*  (FWAS threshold)"
    ) +
    ggplot2::theme_minimal(base_size = 12)

  invisible(print(p))
}


# ---------------------------------------------------------------------------
# MC uncertainty plot
# ---------------------------------------------------------------------------
.plot_uncertainty <- function(x, ...) {
  mc <- x$robust_mc
  if (is.null(mc) || length(mc$alphas) == 0L) {
    message("Monte Carlo was not run (or produced no valid draws). Cannot plot uncertainty.")
    return(invisible(NULL))
  }

  df <- data.frame(alpha_star = mc$alphas)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["alpha_star"]])) +
    ggplot2::geom_histogram(bins = 50, fill = "#6366f1", colour = "white",
                             alpha = 0.8) +
    ggplot2::geom_vline(xintercept = x$alpha_robust, linetype = "dashed",
                         colour = "#ef4444", linewidth = 1) +
    ggplot2::geom_vline(xintercept = x$alpha_point, linetype = "dotted",
                         colour = "#f59e0b", linewidth = 0.8) +
    ggplot2::annotate("text",
                       x     = x$alpha_robust,
                       y     = Inf,
                       label = sprintf("α_robust = %.5f", x$alpha_robust),
                       hjust = -0.1, vjust = 1.5, colour = "#ef4444", size = 3.5) +
    ggplot2::labs(
      title    = "Monte Carlo Distribution of α*(ω_b)",
      subtitle = sprintf(
        "B_final = %d  |  valid = %d  |  rel_SE = %.4f  |  converged = %s",
        mc$B_final, mc$n_valid, mc$rel_se, mc$converged),
      x        = "α*(ω_b)",
      y        = "Count"
    ) +
    ggplot2::theme_minimal(base_size = 12)

  invisible(print(p))
}


# =============================================================================
# fwas_diagnostics()
# =============================================================================

#' Formatted diagnostic report for a fwas_result
#'
#' Returns (and prints) a structured diagnostic summary covering convergence,
#' model warnings, closed-form vs numerical z* check, FPR bound at z*, and
#' MC convergence (if run).
#'
#' @param result A \code{fwas_result} object.
#' @param print  Logical.  If \code{TRUE} (default), print the report.
#'
#' @return Invisibly, a named list of diagnostic elements.
#' @export
fwas_diagnostics <- function(result, print = TRUE) {
  if (!inherits(result, "fwas_result"))
    stop("'result' must be a 'fwas_result' object.", call. = FALSE)

  lines <- character(0)
  add   <- function(...) lines <<- c(lines, paste0(...))

  add("=================================================================")
  add("  FWAS Diagnostics")
  add("=================================================================")
  add("")

  # ---- Convergence -----------------------------------------------------------
  add("CONVERGENCE")
  ap <- result$.internals$ap_detail
  if (!is.null(ap)) {
    add(sprintf("  alpha_point converged : %s", isTRUE(ap$converged)))
    if (!is.na(result$zstar))
      add(sprintf("  z*                    : %.6f", result$zstar))
  } else {
    add("  alpha_point detail    : unavailable")
  }

  if (!is.null(result$robust_mc)) {
    mc <- result$robust_mc
    add(sprintf("  alpha_robust converged: %s  (B=%d, rel_SE=%.4f)",
                mc$converged, mc$B_final, mc$rel_se))
  } else {
    add("  alpha_robust          : MC not run")
  }
  add("")

  # ---- Closed-form check -----------------------------------------------------
  add("CLOSED-FORM CHECK (z* sanity)")
  cf <- if (!is.null(ap)) ap$closed_form_check else NULL
  if (!is.null(cf)) {
    add(sprintf("  z* (closed-form) : %s",
                if (is.na(cf$closed_form)) "NA" else sprintf("%.4f", cf$closed_form)))
    add(sprintf("  z* (numerical)   : %s",
                if (is.na(cf$numerical)) "NA" else sprintf("%.4f", cf$numerical)))
    add(sprintf("  Relative diff    : %s",
                if (is.na(cf$rel_diff)) "NA" else sprintf("%.4f", cf$rel_diff)))
    add(sprintf("  Note             : %s", cf$note))
  } else {
    add("  Not available.")
  }
  add("")

  # ---- FPR bound at z* -------------------------------------------------------
  add("FPR BOUND")
  if (!is.na(result$zstar)) {
    fpr_pt <- stats::pnorm(result$zstar, lower.tail = FALSE)
    add(sprintf("  alpha_point (FPR at z*)  : %.6f", fpr_pt))
    add(sprintf("  Conventional 0.05        : 0.050000"))
    add(sprintf("  Ratio alpha*/0.05        : %.3f", fpr_pt / 0.05))
    if (!is.na(result$alpha_robust)) {
      add(sprintf("  alpha_robust             : %.6f", result$alpha_robust))
    }
  } else {
    add("  z* is NA; FPR bound unavailable.")
  }
  add("")

  # ---- Endpoint note ---------------------------------------------------------
  add("ENDPOINT")
  add(sprintf("  Type : %s", result$inputs$endpoint_type))
  if (!is.null(ap)) add(sprintf("  Note : %s", ap$endpoint_note))
  add("")

  # ---- Fidelity summary ------------------------------------------------------
  add("FIDELITY")
  add(sprintf("  F_DAG (Wright path) : %.4f", result$F_DAG))
  add(sprintf("  F_CR  (reliability) : %.4f", result$F_CR))
  add(sprintf("  F     (combined)    : %.4f", result$F))
  add(sprintf("  nu (sqrt(n)*F)      : %.4f", result$nu))
  add(sprintf("  n                   : %d", result$inputs$n))
  add("")

  # ---- EPPM summary ----------------------------------------------------------
  add("PRIOR PLAUSIBILITY (EPPM)")
  ep <- result$eppm_fit
  add(sprintf("  pi_hat  : %.5f  [95%% CI: %.5f – %.5f]",
              result$pi_hat, ep$ci_low, ep$ci_high))
  add(sprintf("  n       : %d  |  n_replicated: %d", ep$n, ep$n_replicated))
  add(sprintf("  method  : %s", ep$method))
  add("")

  # ---- MC summary (if run) ---------------------------------------------------
  if (!is.null(result$robust_mc)) {
    mc <- result$robust_mc
    add("MONTE CARLO")
    add(sprintf("  B_final    : %d", mc$B_final))
    add(sprintf("  n_valid    : %d  (%.1f%%)",
                mc$n_valid, 100 * mc$n_valid / max(mc$B_final, 1)))
    add(sprintf("  n_failed   : %d", mc$n_failed))
    add(sprintf("  Quantile   : %.3f", mc$quantile))
    add(sprintf("  rel_SE     : %.5f  (target %.4f)",
                mc$rel_se, .FWAS_DEFAULTS$mc_rel_se_target))
    add(sprintf("  Converged  : %s", mc$converged))
    if (length(mc$alphas) > 0L) {
      add(sprintf("  alpha* range: [%.5f, %.5f]", min(mc$alphas), max(mc$alphas)))
      add(sprintf("  Median alpha*: %.5f", stats::median(mc$alphas)))
    }
    add("")
  }

  # ---- Warnings --------------------------------------------------------------
  ws <- result$warnings
  add(sprintf("WARNINGS (%d)", length(ws)))
  if (length(ws) > 0L) {
    for (i in seq_along(ws)) {
      add(sprintf("  [%d] [%s] %s", i, ws[[i]]$level, ws[[i]]$msg))
    }
  } else {
    add("  None.")
  }
  add("")
  add("=================================================================")

  report <- paste(lines, collapse = "\n")
  if (isTRUE(print)) cat(report, "\n")

  invisible(list(
    report      = report,
    lines       = lines,
    converged   = isTRUE(ap$converged),
    zstar       = result$zstar,
    warnings    = ws,
    mc_summary  = result$robust_mc
  ))
}
