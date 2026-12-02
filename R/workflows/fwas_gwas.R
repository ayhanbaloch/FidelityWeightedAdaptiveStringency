# fwas_gwas.R
# GWAS workflow: FWAS applied to genome-wide association studies.
#
# Key differences from the RCT workflow:
#   - n is typically 10,000–1,000,000 (adjust nu accordingly)
#   - Effect sizes are log-OR or beta coefficients for binary/quantitative traits
#   - Prior plausibility pi is much lower (1/100,000 to 1/1,000,000 for common variants)
#   - g_ref uses sigma_ref = 0.10 for log-OR in GWAS (smaller effects)
#   - Multiple testing: FWAS threshold applies per-SNP; genome-wide correction is separate
#   - Fidelity: F_DAG may be simpler (direct genotype-phenotype path with LD proxy)


#' FWAS Pipeline for a Genome-Wide Association Study (GWAS)
#'
#' Wraps the complete FWAS pipeline for the GWAS setting.  Key differences
#' from \code{\link{fwas_rct}} are documented under Arguments and Details.
#'
#' @param inputs     An \code{"fwas_inputs"} object (see \code{\link{fwas_inputs}}).
#' @param gwas_params A named list of GWAS-specific parameters (see Details).
#'
#' @details
#' \strong{gwas_params elements:}
#' \describe{
#'   \item{pi_gwas}{Numeric. Prior plausibility per SNP (required; default
#'     \code{1e-4}).  For common variants without strong priors a value in
#'     \code{[1e-5, 1e-4]} is recommended; for rare variants or fine-mapping
#'     contexts \code{[0.01, 0.1]} may be appropriate.  This overrides the
#'     EPPM-estimated π because GWAS operates at extreme multiple-testing
#'     scales where EPPM estimation from published replication data is
#'     unreliable.}
#'   \item{n_snps}{Integer. Total number of SNPs tested (informational only;
#'     does NOT enter the FWAS calculation).}
#'   \item{sigma_ref_gwas}{Numeric. Scale for the half-normal reference
#'     distribution g_ref (default \code{0.10} for log-OR).  Set to
#'     \code{0.05}–\code{0.15} depending on trait architecture.}
#'   \item{ld_r2}{Numeric in (0, 1]. LD r² between the typed SNP and the
#'     putative causal variant.  Enters as an attenuation of F_DAG:
#'     F_DAG_eff = F_DAG * sqrt(ld_r2).  Default \code{1} (causal SNP typed
#'     directly).}
#' }
#'
#' \strong{Multiple testing note:}
#' The FWAS threshold α* is a \emph{per-SNP} threshold reflecting the
#' decision-theoretic value of a single discovery.  Genome-wide Family-Wise
#' Error Rate control (e.g. Bonferroni at 5×10⁻⁸) is a separate, orthogonal
#' criterion and is not replaced by FWAS.  The two thresholds address different
#' questions: FWAS is about the economic cost-benefit of acting on a hit;
#' genome-wide α is about controlling the number of false positives across the
#' scan.  It is consistent to report both.
#'
#' @return An S3 object of class \code{"fwas_result"} as returned by
#'   \code{\link{fwas_rct}}, with an additional element:
#'   \describe{
#'     \item{gwas_context}{Named list: \code{pi_gwas}, \code{n_snps},
#'       \code{sigma_ref_gwas}, \code{ld_r2}, \code{n_eff_note}.}
#'   }
#' @seealso \code{\link{fwas}}, \code{\link{fwas_rct}}
#' @export
fwas_gwas <- function(inputs, gwas_params = NULL) {
  if (!inherits(inputs, "fwas_inputs"))
    stop("'inputs' must be an object of class 'fwas_inputs' (see fwas_inputs()).",
         call. = FALSE)

  # ---- GWAS defaults ---------------------------------------------------------
  defaults <- list(
    pi_gwas        = 1e-4,
    n_snps         = NA_integer_,
    sigma_ref_gwas = 0.10,
    ld_r2          = 1
  )

  gwas_params <- if (is.null(gwas_params)) defaults else {
    modifyList(defaults, as.list(gwas_params))
  }

  # ---- Validate GWAS params --------------------------------------------------
  pi_gwas <- gwas_params$pi_gwas
  if (!is.numeric(pi_gwas) || length(pi_gwas) != 1L ||
      pi_gwas <= 0 || pi_gwas >= 1)
    stop("'gwas_params$pi_gwas' must be a single numeric in (0, 1).", call. = FALSE)

  ld_r2 <- gwas_params$ld_r2
  if (!is.numeric(ld_r2) || length(ld_r2) != 1L || ld_r2 <= 0 || ld_r2 > 1)
    stop("'gwas_params$ld_r2' must be a single numeric in (0, 1].", call. = FALSE)

  sigma_ref_gwas <- gwas_params$sigma_ref_gwas
  if (!is.numeric(sigma_ref_gwas) || length(sigma_ref_gwas) != 1L || sigma_ref_gwas <= 0)
    stop("'gwas_params$sigma_ref_gwas' must be a single positive numeric.", call. = FALSE)

  # ---- Override inputs -------------------------------------------------------
  # Patch sigma_ref → GWAS scale
  inputs_gwas           <- inputs
  inputs_gwas$sigma_ref <- sigma_ref_gwas
  class(inputs_gwas)    <- class(inputs)   # keep "fwas_inputs" class

  # ---- Issue GWAS-mode warning -----------------------------------------------
  .reset_warnings()
  fwas_warn(
    sprintf(paste0("GWAS mode: prior pi = %.2e (externally specified via ",
                   "gwas_params$pi_gwas, not estimated from replication data). ",
                   "sigma_ref overridden to %.3f (GWAS log-OR scale). ",
                   "ld_r2 = %.3f applied as F_DAG attenuation factor."),
            pi_gwas, sigma_ref_gwas, ld_r2),
    level = "gwas"
  )

  if (!is.na(gwas_params$n_snps)) {
    n_snps <- as.integer(gwas_params$n_snps)
    fwas_warn(
      sprintf(paste0("GWAS context: n_snps = %d. Reminder: the FWAS threshold ",
                     "is a per-SNP, per-discovery economic threshold. For scan-wide ",
                     "FWER control, use a separate Bonferroni or permutation correction."),
              n_snps),
      level = "gwas"
    )
  }

  # ---- Run the standard RCT pipeline (sigma_ref already patched) -------------
  result <- fwas_rct(inputs_gwas)

  # ---- Apply LD attenuation to F_DAG -----------------------------------------
  if (ld_r2 < 1) {
    F_DAG_eff <- result$F_DAG * sqrt(ld_r2)
    F_CR_val  <- result$F_CR
    F_new     <- fidelity_product(
      F_DAG = max(F_DAG_eff, .Machine$double.eps^0.25),
      F_CR  = max(F_CR_val,  .Machine$double.eps^0.25)
    )
    nu_new <- nu_compute(F = F_new, n_total = inputs$n,
                         endpoint = inputs$endpoint_type %||% "continuous",
                         events   = inputs$events)
    result$F_DAG <- F_DAG_eff
    result$F     <- F_new
    result$nu    <- nu_new

    fwas_warn(
      sprintf(paste0("LD attenuation applied: F_DAG reduced from %.4f to %.4f ",
                     "(ld_r2 = %.3f). F_combined updated to %.4f; nu updated to %.4f."),
              result$F_DAG / sqrt(ld_r2), F_DAG_eff, ld_r2, F_new, nu_new),
      level = "gwas"
    )
  }

  # ---- Override pi_hat with GWAS-specified value -----------------------------
  result$pi_hat          <- pi_gwas
  result$eppm_fit$pi_hat <- pi_gwas
  result$eppm_fit$ci_low  <- max(0, pi_gwas * 0.5)
  result$eppm_fit$ci_high <- min(1, pi_gwas * 2.0)

  # ---- Recompute K and alpha with GWAS pi (K=(1-π)/π) -------------------------
  internals <- result$.internals
  g_params  <- internals$g_params
  K_gwas    <- compute_K(pi_gwas)   # K = (1-π)/π; cost enters via ℓ, not K

  # Reuse the loss function already built by fwas_rct (same h, c, λ, r)
  loss_fn_vec <- internals$loss_fn_vec %||% {
    # Fallback: rebuild from internals if not stored
    benefit_fn_gwas <- .build_benefit_fn(inputs_gwas)
    h_v <- inputs_gwas$harm_rate %||% 0
    c_v <- inputs_gwas$cost %||% 0
    loss_fn(benefit_fn_gwas, r = inputs_gwas$r, kappa_FP = inputs_gwas$kappa_FP,
            kappa_FN = inputs_gwas$kappa_FN, h = h_v, c = c_v,
            lambda = inputs_gwas$lambda)
  }
  h_plus_c_lam <- inputs_gwas$harm_rate %||% 0 +
    (inputs_gwas$cost %||% 0) / inputs_gwas$lambda

  ap_gwas <- tryCatch(
    alpha_point(result$nu, loss_fn_vec, g_params, pi_prior = pi_gwas,
                h_plus_c_over_lam = h_plus_c_lam,
                endpoint_type = inputs$endpoint_type),
    error = function(e) {
      fwas_warn(paste0("alpha_point recomputation with GWAS pi failed: ",
                       conditionMessage(e)), level = "gwas")
      result$.internals$ap_detail
    }
  )

  result$alpha_point <- ap_gwas$alpha_star
  result$zstar       <- ap_gwas$zstar

  # Update lambda profile
  result$lambda_profile <- .build_lambda_profile(
    result$nu, loss_fn_vec, g_params, K_gwas, ap_gwas$zstar
  )

  # ---- Recompute alpha_robust if MC was requested (cluster bootstrap) ---------
  if (!is.null(inputs$B_mc) && isTRUE(inputs$B_mc > 0)) {
    n_hist_gwas <- nrow(inputs$hist_effects)
    trial_list_gwas <- lapply(seq_len(n_hist_gwas), function(i) {
      list(theta_hat = inputs$hist_effects$theta_hat[i],
           se        = inputs$hist_effects$se[i],
           R         = 0L,
           pow       = 0.5,
           N_plan    = inputs$n,
           pi_i      = pi_gwas)
    })
    draw_fn <- tryCatch(
      make_cluster_bootstrap_fn(
        trial_data   = trial_list_gwas,
        nu_base      = result$nu,
        loss_fn_vec  = loss_fn_vec,
        pi_prior_ab  = c(1, 5),
        alpha_r      = 0.05,
        N_plan_new   = inputs$n
      ),
      error = function(e) NULL
    )
    if (!is.null(draw_fn)) {
      ar_gwas <- tryCatch(
        alpha_robust(
          draw_params_fn = draw_fn,
          B_init         = min(500L, inputs$B_mc),
          B_max          = inputs$B_mc,
          endpoint_type  = inputs$endpoint_type,
          verbose        = isTRUE(inputs$verbose)
        ),
        error = function(e) {
          fwas_warn(paste0("alpha_robust (GWAS) failed: ", conditionMessage(e)),
                    level = "gwas")
          NULL
        }
      )
      result$robust_mc    <- ar_gwas
      result$alpha_robust <- if (!is.null(ar_gwas)) ar_gwas$alpha_robust else NA_real_
    }
  }

  # ---- Append GWAS context to result -----------------------------------------
  result$gwas_context <- list(
    pi_gwas        = pi_gwas,
    n_snps         = gwas_params$n_snps,
    sigma_ref_gwas = sigma_ref_gwas,
    ld_r2          = ld_r2,
    n_eff_note     = paste0(
      "GWAS pi is an external specification, not estimated from replication data. ",
      "Typical values: common variants 1e-4 to 1e-5; fine-mapping / candidate ",
      "gene context 0.01 to 0.10."
    )
  )

  result$warnings <- get_fwas_warnings()

  result
}
