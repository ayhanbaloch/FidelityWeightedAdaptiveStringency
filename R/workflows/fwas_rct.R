# fwas_rct.R
# Clinical trial workflow: full FWAS pipeline for an RCT setting.

#' FWAS Pipeline for a Randomised Controlled Trial
#'
#' Wraps the complete FWAS pipeline in a single call for the RCT use-case.
#' Accepts a validated \code{fwas_inputs} object and runs every sub-model in
#' sequence, returning a fully-populated \code{fwas_result} S3 object.
#'
#' @param inputs An \code{"fwas_inputs"} object from \code{\link{fwas_inputs}}.
#'
#' @return An S3 object of class \code{"fwas_result"} (see Details).
#'
#' @details
#' The pipeline steps are:
#' \enumerate{
#'   \item Fit g_ref (half-normal field reference).
#'   \item Fit MAP prior from historical effects.
#'   \item Estimate novelty mixture weight η.
#'   \item Compute replication power (via multiple imputation if replic_data provided).
#'   \item Fit EPPM to obtain π̂.
#'   \item Compute DAG structural fidelity F_DAG via Wright path-tracing.
#'   \item Compute measurement fidelity F_CR via composite reliability.
#'   \item Combine F = F_DAG × F_CR; compute ν = √n × F.
#'   \item Build benefit function and QALE-weighted NHB.
#'   \item Compute error lifetime weights (w_FP, w_FN).
#'   \item Assemble normalised loss function ℓ(θ).
#'   \item Compute K (decision-theoretic threshold ratio).
#'   \item Solve Λ(z*) = K → α_point.
#'   \item (Optional) Monte Carlo → α_robust.
#' }
#'
#' @seealso \code{\link{fwas}}, \code{\link{fwas_gwas}}, \code{\link{fwas_inputs}}
#' @export
fwas_rct <- function(inputs) {
  if (!inherits(inputs, "fwas_inputs"))
    stop("'inputs' must be an object of class 'fwas_inputs' (see fwas_inputs()).",
         call. = FALSE)

  cl <- match.call()
  .reset_warnings()
  warns <- list()

  # ---- Step 1: g_ref (BIC zero-mean normal mixture, truncated to θ>0) --------
  gref_fit <- fit_gref(theta_hist = inputs$hist_effects$theta_hat)

  # ---- Step 2: MAP prior from historical effects (REML) ----------------------
  map_fit <- fit_map_prior(
    theta_hat = inputs$hist_effects$theta_hat,
    se        = inputs$hist_effects$se
  )

  # ---- Step 3: Mixture weight (η₀, η₁): w = expit(η₀ − η₁·N) ---------------
  # Use the last 20% of historical effects as "new" if no held-out data
  n_hist <- nrow(inputs$hist_effects)
  if (!is.null(inputs$replic_data) &&
      all(c("theta_hat", "se") %in% names(inputs$replic_data))) {
    theta_new <- inputs$replic_data$theta_hat
    se_new    <- inputs$replic_data$se
    N_new_vec <- rep(inputs$n, length(theta_new))
  } else {
    n_new     <- max(1L, ceiling(0.20 * n_hist))
    idx_new   <- seq(n_hist - n_new + 1L, n_hist)
    theta_new <- inputs$hist_effects$theta_hat[idx_new]
    se_new    <- inputs$hist_effects$se[idx_new]
    N_new_vec <- rep(inputs$n, length(theta_new))
  }
  # pi_new for mixture fitting: use uniform field mean as prior (pre-EPPM)
  pi_new_vec <- rep(0.1, length(theta_new))
  mix_fit <- fit_mixture_weights(
    theta_hat_new = theta_new,
    se_new        = se_new,
    pi_new        = pi_new_vec,
    N_new         = N_new_vec,
    map_fit       = map_fit,
    gref_fit      = gref_fit
  )
  # eta0, eta1 characterise the mixture weight w = expit(eta0 - eta1*N)
  eta0 <- mix_fit$eta0
  eta1 <- mix_fit$eta1

  # ---- Step 4: Replication power ---------------------------------------------
  if (!is.null(inputs$replic_data)) {
    if ("se" %in% names(inputs$replic_data)) {
      se_ri <- inputs$replic_data$se
      # Recycle scalar se or align lengths
      if (length(se_ri) != n_hist) {
        se_ri <- rep(stats::median(se_ri), n_hist)
      }
    } else {
      se_ri <- inputs$hist_effects$se  # fallback: same SE as historical
    }
    pow_df  <- impute_pow(
      theta_hat_hist = inputs$hist_effects$theta_hat,
      se_hist        = inputs$hist_effects$se,
      se_ri          = se_ri,
      map_fit        = map_fit,
      B_mi           = .FWAS_DEFAULTS$mi_B,
      alpha_r        = .FWAS_DEFAULTS$alpha_r
    )
    pow_vec <- pow_df$pow_mean
  } else {
    pow_vec <- compute_pow(
      theta_i  = inputs$hist_effects$theta_hat,
      se_ri    = inputs$hist_effects$se,
      alpha_r  = .FWAS_DEFAULTS$alpha_r
    )
  }

  # ---- Step 5: EPPM → π̂ -----------------------------------------------------
  R_vec <- .derive_R_vec(inputs, n_hist, pow_vec)

  # Align lengths: R_vec and pow_vec must match
  len_min <- min(length(R_vec), length(pow_vec))
  R_vec   <- R_vec[seq_len(len_min)]
  pow_vec <- pow_vec[seq_len(len_min)]

  eppm_fit <- fit_eppm(
    R_vec      = R_vec,
    pow_vec    = pow_vec,
    X_evidence = if (is.numeric(inputs$X_evidence) && length(inputs$X_evidence) >= len_min)
                   matrix(inputs$X_evidence[seq_len(len_min)],
                          nrow = len_min, ncol = 1L)
                 else NULL
  )
  # Extract pi_hat and approximate 95% CI from the EPPM fit
  pi_hat <- .eppm_pi_hat(eppm_fit)
  eppm_fit <- .eppm_augment(eppm_fit, pi_hat)

  # ---- Step 6: DAG fidelity --------------------------------------------------
  dag_nodes  <- .resolve_dag_endpoints(inputs$DAG)
  source_node <- dag_nodes$source
  target_node <- dag_nodes$target

  wf <- wright_fidelity(
    DAG         = inputs$DAG,
    beta_edges  = inputs$beta_edges,
    source_node = source_node,
    target_node = target_node
  )
  F_DAG <- wf$F_DAG

  # ---- Step 7: Measurement fidelity ------------------------------------------
  # Use R_M as the single-item omega: omega = lambda^2/(lambda^2+psi)
  # → lambda = sqrt(R_M), psi = 1 - R_M gives omega = R_M
  F_CR_res <- composite_reliability(
    lambda = sqrt(inputs$R_M),
    psi    = 1 - inputs$R_M
  )
  F_CR <- F_CR_res

  # ---- Step 8: Combined fidelity and ν ---------------------------------------
  F_combined <- fidelity_product(
    F_DAG = max(F_DAG, .Machine$double.eps^0.25),
    F_CR  = max(F_CR,  .Machine$double.eps^0.25)
  )
  # ν = F·√(e·I_n): I_n=n_total/4 for 1:1 continuous, events/4 for survival
  nu <- nu_compute(
    F             = F_combined,
    n_total       = inputs$n,
    endpoint      = inputs$endpoint_type %||% "continuous",
    events        = inputs$events,
    efficiency    = inputs$efficiency %||% 1.0
  )

  # Assemble g_params (with N_plan for mixture weight computation)
  g_params <- assemble_g(map_fit, gref_fit, eta0 = eta0, eta1 = eta1,
                          pilot = inputs$pilot)
  g_params$N_plan <- inputs$n

  # ---- Step 9: Benefit function and QALE ------------------------------------
  benefit_fn <- .build_benefit_fn(inputs)

  # ---- Step 10: Error lifetime weights (w_FP=1/(r+κ_FP), w_FN=1/(r+κ_FN)) ---
  ew   <- error_weights(inputs$r, inputs$kappa_FP, inputs$kappa_FN)
  w_FP <- ew$w_FP
  w_FN <- ew$w_FN

  # ---- Step 11: Loss function ℓ(θ)=[ρ_κ·NHB⁺−NHB⁻]/(h+c/λ) ----------------
  # h + c/λ = harm_rate + implementation_cost / lambda
  h_val <- inputs$harm_rate %||% 0
  c_val <- inputs$cost %||% 0
  lam   <- inputs$lambda
  h_plus_c_lam <- h_val + c_val / lam

  if (h_plus_c_lam < .Machine$double.eps) {
    fwas_warn(paste0("h + c/λ ≈ 0: loss function is degenerate. ",
                     "FWAS will return α*=1."), level = "loss")
  }

  loss_fn_vec <- loss_fn(
    benefit_fn = benefit_fn,
    r          = inputs$r,
    kappa_FP   = inputs$kappa_FP,
    kappa_FN   = inputs$kappa_FN,
    h          = h_val,
    c          = c_val,
    lambda     = lam
  )

  # ---- Step 12: K = (1−π)/π (cost enters through ℓ, not K) ------------------
  K <- compute_K(pi_hat)

  # ---- Step 13: α_point ------------------------------------------------------
  ap <- tryCatch(
    alpha_point(nu, loss_fn_vec, g_params, pi_prior = pi_hat,
                h_plus_c_over_lam = h_plus_c_lam,
                endpoint_type = inputs$endpoint_type),
    error = function(e) {
      fwas_warn(paste0("alpha_point failed: ", conditionMessage(e),
                       ". Returning NA."), level = "general")
      list(alpha_star = NA_real_, zstar = NA_real_, converged = FALSE,
           closed_form_check = list(note = conditionMessage(e)),
           endpoint_note = "")
    }
  )

  alpha_star_pt <- ap$alpha_star
  zstar         <- ap$zstar

  # ---- Lambda profile for plotting -------------------------------------------
  lambda_profile <- .build_lambda_profile(nu, loss_fn_vec, g_params, K, zstar)

  # ---- Step 14: α_robust (optional) — cluster bootstrap ----------------------
  ar <- NULL
  if (!is.null(inputs$B_mc) && isTRUE(inputs$B_mc > 0)) {
    # Build per-trial data list for cluster bootstrap
    trial_list <- lapply(seq_len(n_hist), function(i) {
      list(theta_hat = inputs$hist_effects$theta_hat[i],
           se        = inputs$hist_effects$se[i],
           R         = if (!is.null(inputs$replic_data)) 0L else 0L,
           pow       = pow_vec[min(i, length(pow_vec))],
           N_plan    = inputs$n,
           pi_i      = pi_hat)
    })

    draw_fn <- make_cluster_bootstrap_fn(
      trial_data   = trial_list,
      nu_base      = nu,
      loss_fn_vec  = loss_fn_vec,
      pi_prior_ab  = c(1, 5),
      alpha_r      = .FWAS_DEFAULTS$alpha_r %||% 0.05,
      N_plan_new   = inputs$n
    )
    ar <- tryCatch(
      alpha_robust(
        draw_params_fn = draw_fn,
        B_init         = min(500L, inputs$B_mc),
        B_max          = inputs$B_mc,
        endpoint_type  = inputs$endpoint_type,
        verbose        = isTRUE(inputs$verbose)
      ),
      error = function(e) {
        fwas_warn(paste0("alpha_robust failed: ", conditionMessage(e)), level = "general")
        NULL
      }
    )
  }

  alpha_rob <- if (!is.null(ar)) ar$alpha_robust else NA_real_

  # ---- Collect warnings ------------------------------------------------------
  warns <- get_fwas_warnings()

  # ---- Assemble result -------------------------------------------------------
  result <- structure(
    list(
      alpha_robust   = alpha_rob,
      alpha_point    = alpha_star_pt,
      alpha_nominal  = 0.05,
      zstar          = zstar,
      nu             = nu,
      F              = F_combined,
      F_DAG          = F_DAG,
      F_CR           = F_CR,
      pi_hat         = pi_hat,
      eta            = stats::plogis(eta0 - eta1 * inputs$n),
      map_fit        = map_fit,
      eppm_fit       = eppm_fit,
      robust_mc      = ar,
      lambda_profile = lambda_profile,
      warnings       = warns,
      inputs         = inputs,
      call           = cl,
      .internals     = list(
        g_params     = g_params,
        K            = K,
        w_FP         = w_FP,
        w_FN         = w_FN,
        h_plus_c_lam = h_plus_c_lam,
        loss_fn_vec  = loss_fn_vec,
        ap_detail    = ap,
        gref_fit     = gref_fit,
        mix_fit      = mix_fit,
        wf           = wf
      )
    ),
    class = "fwas_result"
  )

  result
}


# =============================================================================
# S3 methods
# =============================================================================

#' Print method for fwas_result
#'
#' @param x    A \code{fwas_result} object.
#' @param ...  Ignored.
#' @export
print.fwas_result <- function(x, ...) {
  cat("\n--- FWAS Result ---\n\n")

  alpha_rob_str <- if (is.na(x$alpha_robust)) "(MC not run)" else
    sprintf("%.5f", x$alpha_robust)
  alpha_pt_str  <- if (is.na(x$alpha_point)) "NA" else
    sprintf("%.5f", x$alpha_point)
  zstar_str     <- if (is.na(x$zstar)) "NA" else sprintf("%.4f", x$zstar)

  cat(sprintf("  FWAS threshold (alpha_robust):  %s\n", alpha_rob_str))
  cat(sprintf("  FWAS threshold (alpha_point) :  %s\n", alpha_pt_str))
  cat(sprintf("  Conventional alpha            :  0.05000\n"))
  cat("\n")

  if (!is.na(x$alpha_point)) {
    direction <- if (x$alpha_point < 0.05) "MORE stringent than" else
      if (x$alpha_point > 0.05) "LESS stringent than" else "equal to"
    cat(sprintf("  Comparison: FWAS threshold is %s the conventional 0.05.\n",
                direction))
  }

  cat(sprintf("\n  z*         : %s\n", zstar_str))
  cat(sprintf("  nu (√n·F)  : %.4f\n", x$nu))
  cat(sprintf("  F (fidelity): %.4f  [F_DAG=%.4f, F_CR=%.4f]\n",
              x$F, x$F_DAG, x$F_CR))
  cat(sprintf("  pi_hat     : %.5f\n", x$pi_hat))
  cat(sprintf("  eta (mix)  : %.4f\n", x$eta))
  cat(sprintf("  n          : %d\n", x$inputs$n))

  if (!is.null(x$robust_mc)) {
    mc <- x$robust_mc
    cat(sprintf("\n  MC summary : B_final=%d  valid=%d  rel_SE=%.4f  converged=%s\n",
                mc$B_final, mc$n_valid, mc$rel_se, mc$converged))
  }

  if (length(x$warnings) > 0L) {
    cat(sprintf("\n  Warnings   : %d (use summary() for details)\n",
                length(x$warnings)))
  }

  invisible(x)
}


#' Summary method for fwas_result
#'
#' @param object  A \code{fwas_result} object.
#' @param ...     Ignored.
#' @export
summary.fwas_result <- function(object, ...) {
  x <- object
  cat("\n==================================================\n")
  cat("  FWAS Result — Full Summary\n")
  cat("==================================================\n\n")

  # Primary thresholds
  cat("PRIMARY OUTPUTS\n")
  cat(sprintf("  alpha_robust  : %s\n",
              if (is.na(x$alpha_robust)) "(MC not run)" else
                sprintf("%.5f  [2.5th pctile of MC distribution]", x$alpha_robust)))
  cat(sprintf("  alpha_point   : %s\n",
              if (is.na(x$alpha_point)) "NA" else
                sprintf("%.5f  [point estimate, no uncertainty]", x$alpha_point)))
  cat(sprintf("  alpha_nominal : 0.05000  [conventional threshold, for comparison]\n"))
  cat(sprintf("  z*            : %s\n",
              if (is.na(x$zstar)) "NA" else sprintf("%.6f", x$zstar)))
  cat("\n")

  # Fidelity
  cat("FIDELITY\n")
  cat(sprintf("  F (combined)  : %.6f\n", x$F))
  cat(sprintf("  F_DAG         : %.6f\n", x$F_DAG))
  cat(sprintf("  F_CR          : %.6f\n", x$F_CR))
  cat(sprintf("  nu (√n·F)     : %.4f\n", x$nu))
  cat("\n")

  # Prior plausibility
  cat("PRIOR PLAUSIBILITY (EPPM)\n")
  ep <- x$eppm_fit
  ci_lo_disp <- if (!is.null(ep$ci_low))  ep$ci_low  else
                if (!is.null(ep$pi_ci_lo)) ep$pi_ci_lo else NA
  ci_hi_disp <- if (!is.null(ep$ci_high)) ep$ci_high else
                if (!is.null(ep$pi_ci_hi)) ep$pi_ci_hi else NA
  n_st  <- ep$n_studies %||% ep$n %||% NA
  n_rep <- ep$n_replicated %||% NA
  mtype <- ep$model_type %||% ep$method %||% "unknown"
  cat(sprintf("  pi_hat        : %.5f  [approx 95%% CI: %s – %s]\n",
              x$pi_hat,
              if (is.na(ci_lo_disp)) "NA" else sprintf("%.5f", ci_lo_disp),
              if (is.na(ci_hi_disp)) "NA" else sprintf("%.5f", ci_hi_disp)))
  cat(sprintf("  n_studies     : %s  (%s replicated)\n",
              if (is.na(n_st)) "NA" else as.character(n_st),
              if (is.na(n_rep)) "NA" else as.character(n_rep)))
  cat(sprintf("  method        : %s\n", mtype))
  cat("\n")

  # MAP prior
  cat("MAP PRIOR\n")
  mp <- x$map_fit
  cat(sprintf("  mu_h          : %.4f\n",  mp$mu_h))
  cat(sprintf("  tau_h         : %.4f\n",  mp$tau_h))
  cat(sprintf("  n_hist        : %d\n",    mp$n_studies))
  cat(sprintf("  loglik        : %.2f\n",  mp$loglik))
  mix_ci <- x$.internals$mix_fit
  mix_ci_lo <- if (!is.null(mix_ci)) mix_ci$ci_low  %||% NA else NA
  mix_ci_hi <- if (!is.null(mix_ci)) mix_ci$ci_high %||% NA else NA
  cat(sprintf("  eta (mix wt)  : %.4f  [95%% PL-CI: %s – %s]\n",
              x$eta,
              if (is.na(mix_ci_lo)) "NA" else sprintf("%.4f", mix_ci_lo),
              if (is.na(mix_ci_hi)) "NA" else sprintf("%.4f", mix_ci_hi)))
  cat("\n")

  # Closed-form check
  if (!is.null(x$.internals$ap_detail$closed_form_check)) {
    cf <- x$.internals$ap_detail$closed_form_check
    cat("CLOSED-FORM CHECK\n")
    cat(sprintf("  z* (closed-form): %s\n",
                if (is.na(cf$closed_form)) "NA" else sprintf("%.4f", cf$closed_form)))
    cat(sprintf("  z* (numerical)  : %s\n",
                if (is.na(cf$numerical)) "NA" else sprintf("%.4f", cf$numerical)))
    cat(sprintf("  rel diff        : %s\n",
                if (is.na(cf$rel_diff)) "NA" else sprintf("%.4f", cf$rel_diff)))
    cat(sprintf("  note            : %s\n", cf$note))
    cat("\n")
  }

  # MC summary
  if (!is.null(x$robust_mc)) {
    mc <- x$robust_mc
    cat("MONTE CARLO SUMMARY\n")
    cat(sprintf("  B_final       : %d\n", mc$B_final))
    cat(sprintf("  n_valid       : %d\n", mc$n_valid))
    cat(sprintf("  n_failed      : %d\n", mc$n_failed))
    cat(sprintf("  quantile      : %.3f\n", mc$quantile))
    cat(sprintf("  rel_SE        : %.5f\n", mc$rel_se))
    cat(sprintf("  converged     : %s\n", mc$converged))
    if (length(mc$alphas) > 0L) {
      cat(sprintf("  alpha* range  : [%.5f, %.5f]\n",
                  min(mc$alphas), max(mc$alphas)))
    }
    cat("\n")
  }

  # Warnings
  if (length(x$warnings) > 0L) {
    cat(sprintf("WARNINGS (%d)\n", length(x$warnings)))
    for (i in seq_along(x$warnings)) {
      w <- x$warnings[[i]]
      cat(sprintf("  [%d] [%s] %s\n", i, w$level, w$msg))
    }
    cat("\n")
  } else {
    cat("WARNINGS: none\n\n")
  }

  invisible(x)
}


# =============================================================================
# Internal helpers
# =============================================================================

# Null-coalescing operator (not exported)
`%||%` <- function(x, y) if (is.null(x)) y else x


#' Extract the scalar prior plausibility estimate from a fit_eppm() result
#'
#' Handles both the deconvolution model (returns pi_mean / beta) and
#' any simpler scalar model (returns pi_hat directly).
#' @keywords internal
.eppm_pi_hat <- function(eppm_fit) {
  # Preferred: pi_mean (from deconvolution logistic model)
  if (!is.null(eppm_fit$pi_mean)) return(eppm_fit$pi_mean)
  # Fallback: pi_hat (from simpler scalar model, if used)
  if (!is.null(eppm_fit$pi_hat))  return(eppm_fit$pi_hat)
  # Last resort: mean of pi_fitted
  if (!is.null(eppm_fit$pi_fitted)) return(mean(eppm_fit$pi_fitted))
  stop("fit_eppm() result has no recognisable pi estimate.", call. = FALSE)
}


#' Augment a fit_eppm() result with unified pi_hat, ci_low, ci_high fields
#'
#' Adds standardised names so downstream code (summary, make_draw_params_fn)
#' can always access \code{pi_hat}, \code{ci_low}, \code{ci_high}, \code{n},
#' and \code{method} regardless of which EPPM implementation was used.
#' @keywords internal
.eppm_augment <- function(eppm_fit, pi_hat) {
  eppm_fit$pi_hat <- pi_hat

  # Approximate 95% CI from intercept SE (logistic scale)
  if (!is.null(eppm_fit$beta) && !is.null(eppm_fit$se_beta)) {
    b0    <- eppm_fit$beta[1L]
    se_b0 <- eppm_fit$se_beta[1L]
    if (is.finite(b0) && is.finite(se_b0) && se_b0 > 0) {
      eppm_fit$ci_low  <- stats::plogis(b0 - 1.96 * se_b0)
      eppm_fit$ci_high <- stats::plogis(b0 + 1.96 * se_b0)
    } else {
      eppm_fit$ci_low  <- max(0, pi_hat - 0.05)
      eppm_fit$ci_high <- min(1, pi_hat + 0.05)
    }
  } else {
    eppm_fit$ci_low  <- max(0, pi_hat - 0.05)
    eppm_fit$ci_high <- min(1, pi_hat + 0.05)
  }

  # Unified n and method
  if (is.null(eppm_fit$n))      eppm_fit$n      <- eppm_fit$n_studies
  if (is.null(eppm_fit$method)) eppm_fit$method <- eppm_fit$model_type

  eppm_fit
}


#' Determine source and target nodes from DAG topology
#' @keywords internal
.resolve_dag_endpoints <- function(DAG) {
  vnames      <- igraph::V(DAG)$name
  if (is.null(vnames))
    stop("DAG vertices must have 'name' attributes.", call. = FALSE)

  in_deg  <- igraph::degree(DAG, mode = "in")
  out_deg <- igraph::degree(DAG, mode = "out")

  sources <- vnames[in_deg  == 0L]
  sinks   <- vnames[out_deg == 0L]

  if (length(sources) == 0L || length(sinks) == 0L) {
    # Fallback: topological order
    topo  <- igraph::topo_sort(DAG)
    topo_names <- vnames[as.integer(topo)]
    return(list(source = topo_names[1L],
                target = topo_names[length(topo_names)]))
  }

  list(source = sources[1L], target = sinks[length(sinks)])
}


#' Build a vectorised benefit function from fwas_inputs
#' @keywords internal
.build_benefit_fn <- function(inputs) {
  tbl   <- inputs$QALE_table
  r_val <- inputs$r

  # Determine reference age: median of table
  default_age <- stats::median(tbl$age)
  qale_val    <- qale_compute(default_age, tbl, r_val, inputs$QALE_discounted)

  if (inputs$endpoint_type == "continuous") {
    # Duration cap: use LE if discounted QALE provided, else QALE itself
    if (inputs$QALE_discounted && "LE" %in% names(tbl)) {
      D_cap <- stats::approx(tbl$age, tbl$LE, xout = default_age, rule = 2L)$y
    } else {
      D_cap <- qale_val
    }

    bp <- list(
      SD_scale         = 1,
      du_dscale        = 1,
      r                = r_val,
      duration         = D_cap,
      QALE_cap         = qale_val,
      QALE_discounted  = inputs$QALE_discounted
    )
    if (inputs$QALE_discounted) bp$LE_cap <- D_cap

    function(theta) net_health_benefit(theta, "continuous", bp)

  } else {
    # Survival: placeholder exponential survival (rate from QALE)
    # Callers should supply a proper survival function; this is a fallback.
    fwas_warn(paste0("Survival endpoint: using exponential baseline survival from ",
                     "QALE table. Supply S_ctrl_fn in net_health_benefit params for ",
                     "greater accuracy."), level = "nhb")

    surv_D_cap  <- max(1, qale_val)
    rate_ctrl   <- log(2) / surv_D_cap
    bp <- list(
      S_ctrl_fn = function(t) exp(-rate_ctrl * t),
      u_fn      = function(t) rep(1, length(t)),
      r         = r_val,
      t_max     = round(surv_D_cap)
    )

    function(theta) net_health_benefit(theta, "survival", bp)
  }
}


#' Derive binary replication-success vector R_vec
#' @keywords internal
.derive_R_vec <- function(inputs, n_hist, pow_vec) {
  if (!is.null(inputs$replic_data)) {
    rd <- inputs$replic_data

    if ("success" %in% names(rd)) {
      R_vec <- as.integer(as.numeric(rd$success))
    } else if (all(c("theta_hat", "se") %in% names(rd))) {
      z_rep <- rd$theta_hat / rd$se
      R_vec <- as.integer(abs(z_rep) > stats::qnorm(0.975))
    } else {
      fwas_warn(paste0("'replic_data' lacks 'success' and 'theta_hat'/'se' columns; ",
                       "falling back to historical z-statistics for R_vec."),
                level = "eppm")
      z_hist <- inputs$hist_effects$theta_hat / inputs$hist_effects$se
      R_vec <- as.integer(abs(z_hist) > stats::qnorm(0.975))
    }

    # Pad/trim to match pow_vec length
    n_pv <- length(pow_vec)
    if (length(R_vec) < n_pv) {
      R_vec <- c(R_vec, rep(0L, n_pv - length(R_vec)))
    } else if (length(R_vec) > n_pv) {
      R_vec <- R_vec[seq_len(n_pv)]
    }

  } else {
    # No replication data: use historical z-statistics as a proxy
    z_hist <- inputs$hist_effects$theta_hat / inputs$hist_effects$se
    R_vec  <- as.integer(abs(z_hist) > stats::qnorm(0.975))
  }

  R_vec
}


#' Build the lambda profile data frame for plotting
#' @keywords internal
.build_lambda_profile <- function(nu, loss_fn_vec, g_params, K, zstar) {
  z_max  <- max(10, if (is.na(zstar)) 10 else zstar + 3)
  z_grid <- seq(0.05, z_max, length.out = 300L)

  lambda_vals <- tryCatch(
    eval_lambda(z_grid, nu, loss_fn_vec, g_params),
    error = function(e) rep(NA_real_, length(z_grid))
  )

  data.frame(
    z      = z_grid,
    Lambda = lambda_vals,
    K      = K,
    stringsAsFactors = FALSE
  )
}


# make_draw_params_fn is replaced by make_cluster_bootstrap_fn in joint_posterior.R.
# See fwas_rct() Step 14 for the cluster bootstrap usage.
