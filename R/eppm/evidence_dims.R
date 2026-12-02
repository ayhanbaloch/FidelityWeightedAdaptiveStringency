# evidence_dims.R
# Five evidence dimensions for EPPM logistic model: B, C, E, M, N — all continuous in [0,1].
# L(G) (causal graph complexity penalty) is handled separately via mdl_dag_score() in mdl_dag.R.
# Missing data: missing-indicator method (column mean imputation + binary _miss column).
# References: Murtaza (2026).

#' Validate, impute, and augment the evidence dimension matrix with missing indicators
#'
#' Columns: B (biological plausibility), C (causal pathway), E (epidemiological consistency),
#'          M (measurement quality), N (novelty) — all in [0, 1].
#'
#' For each column with any NA: missing values are replaced by the column mean of non-missing
#' entries (or 0 if all missing), and a binary <col>_miss indicator column is appended.
#'
#' @param X_evidence matrix or data.frame with columns B, C, E, M, N (in that order if unnamed)
#' @return data.frame with original 5 columns (imputed) plus any <col>_miss indicator columns
score_evidence_dims <- function(X_evidence) {
  if (is.matrix(X_evidence)) X_evidence <- as.data.frame(X_evidence)
  expected <- c("B", "C", "E", "M", "N")

  # Accept unnamed 5-column input
  if (!all(expected %in% names(X_evidence))) {
    if (ncol(X_evidence) == 5L) {
      names(X_evidence) <- expected
    } else {
      stop("X_evidence must have 5 columns: B (biological plausibility), ",
           "C (causal pathway), E (epidemiological consistency), ",
           "M (measurement quality), N (novelty)")
    }
  }

  X <- X_evidence[expected]

  # Validate non-missing values are in [0, 1]
  for (col in expected) {
    vals <- X[[col]]
    bad  <- !is.na(vals) & (vals < 0 | vals > 1)
    if (any(bad))
      stop(sprintf("Column %s has values outside [0, 1]", col))
  }

  # Missing-indicator augmentation
  for (col in expected) {
    if (anyNA(X[[col]])) {
      miss_col <- paste0(col, "_miss")
      X[[miss_col]] <- as.integer(is.na(X[[col]]))

      non_missing <- X[[col]][!is.na(X[[col]])]
      imputed_val <- if (length(non_missing) > 0L) mean(non_missing) else 0
      X[[col]][is.na(X[[col]])] <- imputed_val
    }
  }

  X
}
