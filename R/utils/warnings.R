# Session-scoped environment to accumulate warnings without polluting global env
.fwas_warn_env <- new.env(parent = emptyenv())
.fwas_warn_env$messages <- list()

#' Issue a labelled FWAS warning and accumulate it in the session store
#'
#' @param msg Character string describing the warning.
#' @param level Character tag (e.g. "general", "markov", "fidelity", "nhb").
#' @export
fwas_warn <- function(msg, level = "general") {
  .fwas_warn_env$messages <- c(.fwas_warn_env$messages,
                                list(list(level = level, msg = msg)))
  warning(paste0("[FWAS:", level, "] ", msg), call. = FALSE)
}

#' Reset accumulated warnings (called at start of each fwas() run)
#' @keywords internal
.reset_warnings <- function() {
  .fwas_warn_env$messages <- list()
}

#' Retrieve accumulated warnings
#'
#' @return A list of lists, each with elements \code{level} and \code{msg}.
#' @export
get_fwas_warnings <- function() .fwas_warn_env$messages
