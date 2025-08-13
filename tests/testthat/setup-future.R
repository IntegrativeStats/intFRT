if (requireNamespace("future", quietly = TRUE)) {
  assign(".old_future_plan", future::plan(), envir = topenv())
  future::plan(future::sequential)
}