test_that("CSB uses ten-fold CQR or label-conditional NN with either threshold option", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  for (type in c("cont", "bin")) {
    trial <- intFRTToy.rct
    external <- intFRTToy.ec
    if (type == "bin") {
      trial$Y <- as.integer(trial$Y > 1)
      external$Y <- as.integer(external$Y > 1)
      control <- list(type = "cv+", cv.folds = 10L, score = "NN", label.conditional = TRUE)
      engine <- Regressor("NN", list(k = 1L))
    } else {
      control <- list(type = "cv+", cv.folds = 10L, score = "CQR")
      engine <- Regressor("grf", list(quantiles = .05))
    }
    d <- dataInput(trial, external, models = list(
      outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
    run <- function(...) ec_borrow(d[[1]], d[[2]], method = "CfAIPW",
                                   outcome.type = type, seed = 1234, ...)

    fixed <- run()
    tuned <- run(adaptive = TRUE)
    reference <- run(adaptive = TRUE, cf.control = control, cf.regressor = engine)
    expect_equal(attr(fixed, "regressors")$cf, engine)
    expect_equal(attr(tuned, "regressors")$cf, engine)
    expect_equal(tuned$p.ec, reference$p.ec)
    expect_identical(fixed$id.sel, which(reference$p.ec > fixed$gamma.select))

    ar <- run(cf.control = list(score = "AR"))
    expect_s3_class(attr(ar, "regressors")$cf, "Regressor.GLM")
    if (type == "bin") {
      nn <- run(cf.regressor = Regressor("NN"))
      expect_equal(attr(nn, "regressors")$cf$args$k, 1L)
      expect_identical(nn$id.sel, fixed$id.sel)
      pooled <- run(cf.control = list(score = "NN", label.conditional = FALSE))
      expect_false(identical(pooled$id.sel, fixed$id.sel))
    }
  }
})

test_that("non-CSB methods still work without a conformal model", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  d <- dataInput(intFRTToy.rct, intFRTToy.ec, models = list(
    outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2))
  for (method in c("NbCovAdj", "AIPW")) {
    run <- function(...) ec_borrow(d[[1]], d[[2]], method = method, seed = 1234, ...)[[method]]
    # A shared GLM option would be incompatible with CQR, but is unused here.
    expect_equal(run(), run(cf.regressor = Regressor("glm")))
  }
})
