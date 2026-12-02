#' Gauss-Hermite quadrature nodes and weights (40-point, probabilist's convention)
#'
#' Computed via the Golub-Welsch algorithm (eigendecomposition of the Jacobi matrix).
#' Approximates: integral of f(x) * phi(x) dx  ≈  sum_k w_k * f(x_k)
#' where phi is the standard normal density N(0,1).
#'
#' @return List with named elements `nodes` (length-40 numeric) and `weights`
#'   (length-40 numeric, summing to 1).
#' @keywords internal
.gh_compute <- function(n = 40L) {
  # Jacobi matrix for probabilist's Hermite polynomials He_n
  # Three-term recurrence: He_{n+1}(x) = x He_n(x) - n He_{n-1}(x)
  # Off-diagonal entries: beta_k = sqrt(k), k = 1, ..., n-1
  off <- sqrt(seq_len(n - 1L))
  J   <- matrix(0, n, n)
  for (k in seq_len(n - 1L)) {
    J[k,     k + 1L] <- off[k]
    J[k + 1L, k    ] <- off[k]
  }
  eig  <- eigen(J, symmetric = TRUE)
  ord  <- order(eig$values)
  list(
    nodes   = eig$values[ord],
    weights = eig$vectors[1L, ord]^2
    # weights correspond to probabilist's GH: sum(weights) == 1
    # integral of f(x) * phi(x) dx ~= sum_k weights[k] * f(nodes[k])
  )
}

# Package-level constant: computed once at load time
.GH40 <- local({
  gh <- .gh_compute(40L)
  list(
    nodes        = gh$nodes,
    weights      = gh$weights,
    pos_nodes    = gh$nodes[gh$nodes > 0],
    pos_weights  = gh$weights[gh$nodes > 0]
  )
})

# Default FWAS parameters documented here for transparency
.FWAS_DEFAULTS <- list(
  discount_rate        = 0.03,
  bisect_lo            = 0.0,   # z* is always a significance threshold > 0
  bisect_hi            = 40.0,
  bisect_tol           = 1e-8,
  bisect_max_iter      = 1000L,
  bracket_max_extend   = 4L,
  mc_B_init            = 500L,
  mc_B_max             = 50000L,
  mc_rel_se_target     = 0.01,
  mc_quantile          = 0.025,
  mi_B                 = 50L,
  alpha_r              = 0.05,
  sigma_ref_smd        = 0.30,
  sigma_ref_logRR      = 0.35
)
