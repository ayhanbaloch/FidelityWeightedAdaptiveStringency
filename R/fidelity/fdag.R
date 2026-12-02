#' DAG structural fidelity via Wright's path-tracing rule
#'
#' F_DAG = sum over all directed simple paths p from source to target of
#'         product of standardised path coefficients beta along p.
#'
#' @param DAG         An igraph directed graph.
#' @param beta_edges  Named numeric vector of standardised path coefficients.
#'                    Names should be in "from|to" format matching vertex names,
#'                    OR correspond to igraph edge IDs (coerced to character).
#' @param source_node Character.  Name of the exposure / treatment variable (T*).
#' @param target_node Character.  Name of the outcome variable (T).
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{F_DAG}{Numeric scalar in [0, 1] (clipped with warning if outside).}
#'     \item{paths}{List of character vectors, each giving vertex names on a path.}
#'     \item{path_products}{Numeric vector of path products.}
#'     \item{beta_used}{Named numeric vector of edge betas actually used.}
#'   }
#' @export
wright_fidelity <- function(DAG, beta_edges, source_node, target_node) {
  if (!inherits(DAG, "igraph"))
    stop("'DAG' must be an igraph object.", call. = FALSE)

  if (!is.numeric(beta_edges) || is.null(names(beta_edges)))
    stop("'beta_edges' must be a named numeric vector.", call. = FALSE)

  if (!is.character(source_node) || length(source_node) != 1L)
    stop("'source_node' must be a single character string.", call. = FALSE)

  if (!is.character(target_node) || length(target_node) != 1L)
    stop("'target_node' must be a single character string.", call. = FALSE)

  vnames <- igraph::V(DAG)$name
  if (is.null(vnames))
    stop("DAG vertices must have names (set via V(DAG)$name).", call. = FALSE)

  if (!(source_node %in% vnames))
    stop(sprintf("'source_node' ('%s') not found in DAG vertices.", source_node),
         call. = FALSE)

  if (!(target_node %in% vnames))
    stop(sprintf("'target_node' ('%s') not found in DAG vertices.", target_node),
         call. = FALSE)

  # Build "from|to" lookup from beta_edges; also accept numeric edge-ID keys
  # Normalise supplied names to "from|to" where possible
  edge_betas <- .build_edge_beta_lookup(DAG, beta_edges, vnames)

  # Find all directed simple paths from source to target
  src_vid <- igraph::V(DAG)[source_node]
  tgt_vid <- igraph::V(DAG)[target_node]

  raw_paths <- igraph::all_simple_paths(DAG, from = src_vid, to = tgt_vid,
                                         mode = "out")

  if (length(raw_paths) == 0L) {
    fwas_warn(sprintf("No directed path from '%s' to '%s' in DAG; F_DAG = 0.",
                      source_node, target_node), level = "fidelity")
    return(list(F_DAG        = 0,
                paths        = list(),
                path_products = numeric(0),
                beta_used    = edge_betas))
  }

  # Convert each path (vertex sequence) to a product of beta values
  paths_names   <- vector("list", length(raw_paths))
  path_products <- numeric(length(raw_paths))

  for (i in seq_along(raw_paths)) {
    vids   <- as.integer(raw_paths[[i]])
    vn     <- vnames[vids]
    paths_names[[i]] <- vn

    # Product of betas along consecutive edges
    prod_val <- 1
    for (j in seq_len(length(vn) - 1L)) {
      key   <- paste0(vn[j], "|", vn[j + 1L])
      beta  <- edge_betas[key]
      if (is.na(beta)) {
        fwas_warn(sprintf(paste0("No beta found for edge '%s'; treating as 1. ",
                                 "Ensure beta_edges names cover all path edges."),
                          key), level = "fidelity")
        beta <- 1
      }
      prod_val <- prod_val * beta
    }
    path_products[[i]] <- prod_val
  }

  F_DAG_raw <- sum(path_products)

  F_DAG <- F_DAG_raw
  if (F_DAG_raw < 0) {
    fwas_warn(sprintf("F_DAG = %.4f < 0; clipping to 0. Check sign of beta_edges.",
                      F_DAG_raw), level = "fidelity")
    F_DAG <- 0
  } else if (F_DAG_raw > 1) {
    fwas_warn(sprintf(paste0("F_DAG = %.4f > 1 (can occur with multiple paths); ",
                             "clipping to 1."), F_DAG_raw), level = "fidelity")
    F_DAG <- 1
  }

  list(
    F_DAG         = F_DAG,
    paths         = paths_names,
    path_products = path_products,
    beta_used     = edge_betas
  )
}


#' Multiply DAG and measurement fidelity
#'
#' @param F_DAG Numeric in (0, 1]. DAG structural fidelity.
#' @param F_CR  Numeric in (0, 1]. Composite reliability / G-coefficient.
#'
#' @return Numeric scalar F = F_DAG * F_CR.
#' @export
fidelity_product <- function(F_DAG, F_CR) {
  if (!is.numeric(F_DAG) || length(F_DAG) != 1L || !is.finite(F_DAG) ||
      F_DAG <= 0 || F_DAG > 1)
    stop("'F_DAG' must be a single numeric in (0, 1].", call. = FALSE)

  if (!is.numeric(F_CR)  || length(F_CR)  != 1L || !is.finite(F_CR)  ||
      F_CR  <= 0 || F_CR  > 1)
    stop("'F_CR' must be a single numeric in (0, 1].", call. = FALSE)

  F <- F_DAG * F_CR

  if (F < 0.1)
    fwas_warn(sprintf(paste0("Combined fidelity F = %.4f < 0.1; nu will be ",
                             "substantially attenuated. Consider revising the ",
                             "study design or DAG specification."), F),
              level = "fidelity")

  F
}


# ---------------------------------------------------------------------------
# Internal: build a "from|to" -> beta named vector from user-supplied names.
# Accepts "from|to" strings or numeric edge IDs (as character).
# ---------------------------------------------------------------------------
.build_edge_beta_lookup <- function(DAG, beta_edges, vnames) {
  el <- igraph::as_edgelist(DAG, names = TRUE)   # matrix: [from, to]

  # Pre-build an edge-ID -> "from|to" map
  id_to_key <- paste0(el[, 1L], "|", el[, 2L])

  out <- stats::setNames(rep(NA_real_, nrow(el)), id_to_key)

  for (k in names(beta_edges)) {
    if (grepl("|", k, fixed = TRUE)) {
      # "from|to" format
      if (k %in% names(out)) {
        out[k] <- beta_edges[[k]]
      }
    } else {
      # Try treating k as a numeric edge ID
      eid <- suppressWarnings(as.integer(k))
      if (!is.na(eid) && eid >= 1L && eid <= length(id_to_key)) {
        out[id_to_key[eid]] <- beta_edges[[k]]
      }
    }
  }

  # Drop NAs for the returned reference but keep all keys present so callers
  # can detect missing edges via is.na()
  out
}
