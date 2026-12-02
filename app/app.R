# FWAS Studio — Shiny Application Entry Point
# Run with: shiny::runApp("C:/Users/user/Desktop/Code/fwas/app")

library(shiny)
library(bslib)

# ---------------------------------------------------------------------------
# Determine package root and load the fwas package
# ---------------------------------------------------------------------------
pkg_root <- tryCatch({
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    doc_path <- tryCatch(
      rstudioapi::getActiveDocumentContext()$path,
      error = function(e) ""
    )
    if (nchar(doc_path) > 0L) {
      normalizePath(file.path(dirname(doc_path), ".."))
    } else {
      normalizePath(file.path(getwd(), ".."))
    }
  } else {
    # When launched via shiny::runApp("fwas/app"), getwd() is the app folder
    normalizePath(file.path(getwd(), ".."))
  }
}, error = function(e) {
  normalizePath(file.path(getwd(), ".."))
})

devtools_available <- requireNamespace("devtools", quietly = TRUE)
if (devtools_available) {
  devtools::load_all(pkg_root, quiet = TRUE)
} else {
  source_files <- list.files(
    file.path(pkg_root, "R"),
    pattern    = "\\.R$",
    recursive  = TRUE,
    full.names = TRUE
  )
  invisible(lapply(source_files, source))
}

# ---------------------------------------------------------------------------
# Source UI and server
# ---------------------------------------------------------------------------
source("ui.R")
source("server.R")

shinyApp(ui = ui, server = server)
