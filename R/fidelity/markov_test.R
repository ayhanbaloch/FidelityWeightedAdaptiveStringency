#' Test the Markov condition in a causal DAG
#'
#' The Markov condition requires each node to be conditionally independent of
#' its non-descendants given its parents.  It is prerequisite for
#' Wright's path-tracing to yield an unbiased F_DAG.
#'
#' @param DAG   An igraph directed graph.
#' @param data  Optional data frame for empirical d-separation tests.  Column
#'              names must match vertex names in \code{DAG}.  If NULL, only the
#'              structural check is performed.
#' @param alpha Numeric in (0, 1). Significance level for conditional
#'              independence tests (default 0.05).
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{structurally_valid}{Logical.}
#'     \item{n_violations}{Integer number of empirical d-separation violations
#'       (0 when data = NULL).}
#'     \item{violation_details}{Data frame of violations (empty when none).}
#'     \item{recommendation}{Character string.}
#'   }
#' @export
test_markov <- function(DAG, data = NULL, alpha = 0.05) {
  if (!inherits(DAG, "igraph"))
    stop("'DAG' must be an igraph object.", call. = FALSE)

  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("'alpha' must be a single numeric in (0, 1).", call. = FALSE)

  # ---- Structural checks -----------------------------------------------------
  struct_ok   <- TRUE
  struct_msgs <- character(0)

  if (!igraph::is_dag(DAG)) {
    struct_ok   <- FALSE
    struct_msgs <- c(struct_msgs, "DAG contains cycles; not a valid DAG.")
    fwas_warn("DAG contains cycles; Markov condition cannot hold.", level = "markov")
  }

  if (igraph::vcount(DAG) == 0L) {
    struct_ok   <- FALSE
    struct_msgs <- c(struct_msgs, "DAG has no vertices.")
    fwas_warn("DAG has no vertices.", level = "markov")
  }

  # ---- d-separation implied independencies -----------------------------------
  violation_details <- data.frame(
    node           = character(0),
    non_descendant = character(0),
    parents        = character(0),
    p_value        = numeric(0),
    stringsAsFactors = FALSE
  )
  n_violations <- 0L

  if (struct_ok && !is.null(data)) {
    if (!is.data.frame(data))
      stop("'data' must be a data frame.", call. = FALSE)

    vnames <- igraph::V(DAG)$name
    if (is.null(vnames))
      vnames <- as.character(seq_len(igraph::vcount(DAG)))

    missing_vars <- setdiff(vnames, names(data))
    if (length(missing_vars) > 0L) {
      fwas_warn(sprintf(paste0("Data is missing column(s) for node(s): %s. ",
                               "Skipping empirical Markov tests."),
                        paste(missing_vars, collapse = ", ")),
                level = "markov")
    } else {
      # For each node, test CI of node with each non-descendant given parents
      for (v in vnames) {
        vid        <- igraph::V(DAG)[v]
        parent_ids <- igraph::neighbors(DAG, vid, mode = "in")
        parent_names <- vnames[parent_ids]

        # Descendants (excluding self): forward reachable
        desc_ids   <- igraph::subcomponent(DAG, vid, mode = "out")
        # subcomponent includes self; remove it
        desc_ids   <- desc_ids[desc_ids != vid]
        desc_names <- vnames[desc_ids]

        # Non-descendants (excluding self and parents)
        non_desc_names <- setdiff(vnames, c(v, desc_names, parent_names))

        for (nd in non_desc_names) {
          p_val <- .partial_cor_test(
            x       = data[[v]],
            y       = data[[nd]],
            z_df    = if (length(parent_names) > 0L) data[, parent_names, drop = FALSE]
                      else NULL
          )

          if (!is.na(p_val) && p_val < alpha) {
            n_violations <- n_violations + 1L
            violation_details <- rbind(violation_details, data.frame(
              node           = v,
              non_descendant = nd,
              parents        = paste(parent_names, collapse = ", "),
              p_value        = p_val,
              stringsAsFactors = FALSE
            ))
          }
        }
      }

      if (n_violations > 0L)
        fwas_warn(sprintf(paste0("%d Markov condition violation(s) detected; ",
                                 "F_DAG may be biased."), n_violations),
                  level = "markov")
    }
  }

  # ---- Recommendation --------------------------------------------------------
  recommendation <- if (!struct_ok) {
    "DAG is structurally invalid. Fix cycles before proceeding."
  } else if (n_violations > 0L) {
    paste0(n_violations, " empirical violation(s) of the Markov condition. ",
           "Consider re-specifying the DAG or using a sensitivity analysis ",
           "for F_DAG.")
  } else if (!is.null(data)) {
    "No Markov violations detected at the specified alpha level."
  } else {
    "Structural checks passed. Supply 'data' for empirical d-separation tests."
  }

  list(
    structurally_valid = struct_ok,
    n_violations       = n_violations,
    violation_details  = violation_details,
    recommendation     = recommendation
  )
}


# ---------------------------------------------------------------------------
# Internal helper: partial correlation test
# Tests H0: cor(x, y | z) = 0 using the partial-correlation t-statistic.
# Returns p-value (two-sided).
# ---------------------------------------------------------------------------
.partial_cor_test <- function(x, y, z_df = NULL) {
  if (is.null(z_df) || ncol(z_df) == 0L) {
    # Unconditional Pearson test
    ct <- suppressWarnings(stats::cor.test(x, y, method = "pearson"))
    return(ct$p.value)
  }

  # Partial correlation via residuals (linear regression)
  tryCatch({
    n <- length(x)
    Z <- as.matrix(z_df)

    # Residualise x and y on z
    ex <- stats::residuals(stats::lm.fit(cbind(1, Z), x))
    ey <- stats::residuals(stats::lm.fit(cbind(1, Z), y))

    r_partial <- stats::cor(ex, ey)
    df <- n - ncol(Z) - 2L
    if (df < 1L) return(NA_real_)

    t_stat <- r_partial * sqrt(df) / sqrt(1 - r_partial^2)
    2 * stats::pt(-abs(t_stat), df = df)
  }, error = function(e) NA_real_)
}
