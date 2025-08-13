if (requireNamespace("future", quietly = TRUE) &&
    exists(".old_future_plan", envir = topenv())) {
  old <- get(".old_future_plan", envir = topenv())
  try(future::plan(old), silent = TRUE)
  rm(".old_future_plan", envir = topenv())
}
