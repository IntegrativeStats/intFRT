# tests/testthat/helper-workers.R
ensure_pkg_for_workers <- function(pkg = "intFRT") {
  if (requireNamespace(pkg, quietly = TRUE)) return(invisible(TRUE))
  if (!requireNamespace("devtools", quietly = TRUE))
    testthat::skip(sprintf("devtools not available to install %s for parallel test", pkg))
  lib <- file.path(tempdir(), "testlib"); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  .libPaths(c(lib, .libPaths()))
  devtools::install(local = TRUE, dependencies = FALSE, quiet = TRUE, upgrade = "never", lib = lib)
  if (!requireNamespace(pkg, quietly = TRUE, lib.loc = lib))
    testthat::skip(sprintf("Could not install %s into temp lib for parallel test", pkg))
  invisible(TRUE)
}
