# mdl_dag.R
# Graph complexity penalty (approximation to MDL) for DAG causal structures.
# NOTE: labelled "graph complexity penalty" not "formal MDL" (Phase 0 Issue I-09).
# Formula C(k^2, e) uses all directed graphs including cycles (acknowledged approximation).
# Reference: Murtaza (2026).

#' Compute graph complexity penalty for a DAG
#'
#' L_GCP = log2(C(k^2, e)) + k*log2(k+1) + (e/2)*log2(N_ev)
#'
#' C(k^2, e) computed on log scale via lchoose() to avoid integer overflow.
#'
#' @param DAG an igraph graph object
#' @return list(L_GCP, k, e, N_ev, note)
mdl_dag_score <- function(DAG) {
  if (!requireNamespace("igraph", quietly = TRUE))
    stop("igraph package required")
  if (!igraph::is_igraph(DAG)) stop("DAG must be an igraph object")

  k    <- igraph::vcount(DAG)
  e    <- igraph::ecount(DAG)
  N_ev <- attr(DAG, "N_ev")
  if (is.null(N_ev)) N_ev <- 1000

  if (k == 0L) stop("DAG must have at least one node")
  if (N_ev <= 0) stop("N_ev must be positive")

  # log2(C(k^2, e)) using lchoose (natural log -> log2 via /log(2))
  log2_binom <- lchoose(k^2, e) / log(2)

  # Node-labelling cost: k * log2(k+1)
  node_cost  <- k * log2(k + 1)

  # Edge parameter cost: (e/2) * log2(N_ev)
  edge_cost  <- (e / 2) * log2(N_ev)

  L_GCP <- log2_binom + node_cost + edge_cost

  list(
    L_GCP = L_GCP,
    k     = k,
    e     = e,
    N_ev  = N_ev,
    note  = "Graph complexity penalty (approx. MDL)"
  )
}

#' Validate a DAG for use in FWAS causal scoring
#'
#' Checks: is_dag, source/target nodes exist, path from source to target exists.
#'
#' @param DAG an igraph graph object
#' @param source_node name or integer index of source node
#' @param target_node name or integer index of target node
#' @return list(valid, checks, message)
dag_validate <- function(DAG, source_node, target_node) {
  if (!requireNamespace("igraph", quietly = TRUE))
    stop("igraph package required")

  checks <- list()
  msgs   <- character(0)

  # Check 1: is DAG
  checks$is_dag <- igraph::is_dag(DAG)
  if (!checks$is_dag) msgs <- c(msgs, "Graph contains cycles (not a DAG)")

  # Resolve node names/indices
  vnames <- igraph::V(DAG)$name
  if (is.null(vnames)) vnames <- as.character(seq_len(igraph::vcount(DAG)))

  resolve_node <- function(node) {
    if (is.character(node)) {
      idx <- match(node, vnames)
      if (is.na(idx)) return(NA_integer_)
      return(idx)
    }
    if (is.numeric(node)) {
      node <- as.integer(node)
      if (node < 1L || node > igraph::vcount(DAG)) return(NA_integer_)
      return(node)
    }
    NA_integer_
  }

  src_idx <- resolve_node(source_node)
  tgt_idx <- resolve_node(target_node)

  # Check 2: source exists
  checks$source_exists <- !is.na(src_idx)
  if (!checks$source_exists)
    msgs <- c(msgs, sprintf("Source node '%s' not found in DAG", source_node))

  # Check 3: target exists
  checks$target_exists <- !is.na(tgt_idx)
  if (!checks$target_exists)
    msgs <- c(msgs, sprintf("Target node '%s' not found in DAG", target_node))

  # Check 4: path from source to target (only if both exist)
  if (checks$source_exists && checks$target_exists) {
    path_exists <- igraph::distances(DAG, v = src_idx, to = tgt_idx,
                                     mode = "out")[1, 1] < Inf
    checks$path_exists <- path_exists
    if (!path_exists)
      msgs <- c(msgs, sprintf("No directed path from '%s' to '%s'",
                               source_node, target_node))
  } else {
    checks$path_exists <- NA
  }

  valid   <- all(unlist(checks), na.rm = FALSE) && !anyNA(unlist(checks))
  message <- if (valid) "DAG is valid" else paste(msgs, collapse = "; ")

  list(valid = valid, checks = checks, message = message)
}
