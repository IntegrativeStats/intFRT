strict_inputs <- function(type) {
  trial <- data.frame(A = rep(0:1, each = 24), X = rep(-1:1, 16), Z = 0)
  external <- data.frame(A = 0L, X = rep(c(-1, -.3, .9, 1), 4),
                         Z = rep(0:1, each = 8))
  if (type == "bin") {
    # Tied zero distances give p = 1. With Z = 1, p = 1 / (12 + 1) within each label.
    trial$Y <- rep(0:1, 24)
    external$Y <- rep(c(0L, 1L, 1L, 1L), 4)
    ctl <- list(score = "NN", label.conditional = TRUE, cv.folds = 4L)
  } else {
    # Every training mean lies in [-1/3, 1/3]. The first eight absolute
    # residuals are below all held-out scores. The rest have p = 1 / 25.
    trial$Y <- rep(c(-1, 1), 24)
    external$Y <- rep(c(-.1, .1), 8) + 4 * external$Z
    ctl <- list(score = "AR", cv.folds = 4L)
  }
  inputs <- dataInput(trial, external, models = list(
    outcome = Y ~ A, ps = A ~ 1, ss = ~ X, cf = if (type == "bin") ~ Z else ~ 1))
  list(data.rct = inputs[[1]], data.ec = inputs[[2]], outcome.type = type,
       cf.control = ctl, seed = 37)
}

strict_fit <- function(inputs, method, gamma, draws = 0L) {
  do.call(ec_borrow, c(inputs, list(method = method, gamma.select = gamma,
                                    n.fisher = draws)))
}

test_that("calibration includes ties but fixed threshold selection excludes ties", {
  for (type in c("bin", "cont")) {
    inputs <- strict_inputs(type)
    boundary <- if (type == "bin") 1 / 13 else 1 / 25
    for (method in c("CfAIPW", "CfACW")) {
      at <- strict_fit(inputs, method, boundary)
      expect_equal(as.integer(at$id.sel), 1:8, info = paste(type, method))
      endpoint <- strict_fit(inputs, method, 1)
      expect_length(endpoint$id.sel, 0L)
      expect_equal(endpoint[[method]]$n.sel, 0)
    }
  }
})

test_that("a threshold just below a conformal p-value retains the observation", {
  inputs <- strict_inputs("bin")
  expect_equal(strict_fit(inputs, "CfAIPW", 1 / 13 - 1e-12)$id.sel, 1:16)
  expect_equal(strict_fit(inputs, "CfACW", 1 - 1e-12)$id.sel, 1:8)
})

test_that("fixed threshold one reproduces NB for every randomization", {
  inputs <- strict_inputs("bin")
  csb <- strict_fit(inputs, "CfAIPW", 1, draws = 3L)
  nb <- strict_fit(inputs, "NbCovAdj", 1, draws = 3L)
  expect_equal(csb$CfAIPW$tau.hat, nb$NbCovAdj$tau.hat)
  expect_equal(csb$CfAIPW$sd.hat, nb$NbCovAdj$sd.hat)
  expect_equal(csb[["CfAIPW+FRT"]]$est, nb[["NbCovAdj+FRT"]]$est)
  expect_equal(csb[["CfAIPW+FRT"]]$p.value, nb[["NbCovAdj+FRT"]]$p.value)
})

test_that("all conformal strategies exclude ties at the minimum rank", {
  inputs <- strict_inputs("cont")
  # All external residuals in the second group exceed the calibration residuals.
  # Check exact ties at the minimum possible p-value for each strategy.
  for (kind in c("cv+", "jackknife+", "full", "split")) {
    inputs$cf.control <- list(type = kind, score = "AR", cv.folds = 4L,
                              split.train = .75)
    boundary <- if (kind == "split") 1 / 7 else 1 / 25
    x <- strict_fit(inputs, "CfAIPW", boundary)
    expect_equal(x$id.sel, 1:8, info = kind)
  }
})
