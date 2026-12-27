test_that("both outcome plots show fitted trial probabilities on the x-axis", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  pooled <- rbind(transform(intFRTToy.rct, S = 1L), transform(intFRTToy.ec, S = 0L))
  sampling <- stats::glm(S ~ X2, data = pooled, family = stats::binomial())
  expected <- unname(stats::predict(sampling, type = "response"))[pooled$A == 0L]
  expect_gt(max(expected), 0.5)  # The corresponding odds would exceed one.

  for (type in c("cont", "bin")) {
    trial <- intFRTToy.rct
    external <- intFRTToy.ec
    if (type == "bin") {
      trial$Y <- as.integer(trial$Y > 1)
      external$Y <- as.integer(external$Y > 1)
    }
    d <- dataInput(trial, external, models = list(
      outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
    fit <- ec_borrow(d[[1]], d[[2]], outcome.type = type, adaptive = TRUE,
                              gamma.grid = (0:10) / 10, seed = 1234)
    p <- plot(fit, data.rct = d[[1]], data.ec = d[[2]],
              cf.regressor = Regressor("rq", list(tau = 0.05)))
    # Both plots place the control observations in the second layer.
    observed <- ggplot2::layer_data(p, 2L)$x
    expect_equal(observed, expected, info = type)
    expect_true(all(observed >= 0 & observed <= 1), info = type)
  }
})
