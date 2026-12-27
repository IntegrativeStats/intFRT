test_that("GRF applies the training levels and contrasts to CQR and FRT", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  trial <- transform(intFRTToy.rct, Z = factor(ifelse(X1 > .5, "y", "n")))
  ec <- transform(intFRTToy.ec, Z = factor(ifelse(X1 > .5, "y", "n")))
  models <- list(outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ Z + X2)
  run <- function(t, e) {
    d <- dataInput(t, e, models = models)
    ec_borrow(d[[1]], d[[2]], adaptive = TRUE, seed = 1234, fisher.seed = 2026,
              cf.control = list(score = "CQR"), n.fisher = 1L)
  }
  a <- run(trial, ec)
  ec$Z <- factor(ec$Z, levels = rev(levels(ec$Z)))
  b <- run(trial, ec)
  expect_identical(a$p.ec, b$p.ec)
  expect_identical(a$id.grid, b$id.grid)
  expect_identical(a$gamma.select, b$gamma.select)
  expect_identical(a$permutations, b$permutations)
  expect_identical(a$frt, b$frt)
})

test_that("GRF predictions use the numeric design of the training fold", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  trial <- transform(intFRTToy.rct, Z = factor(ifelse(X1 > .5, "y", "n")))
  contrasts(trial$Z) <- contr.sum(2)
  new <- data.frame(Z = factor("n"), X2 = intFRTToy.ec$X2)
  opts <- list(quantiles = c(.025, .975), num.trees = 100L, seed = 617L)
  fit <- intFRT:::fit.Regressor.GRF(Regressor("grf", opts), Y ~ Z * X2, trial)
  pred <- function(d) intFRT:::predict.Regressor.GRF(fit, newdata = d)

  # Under sum contrasts, n = 1 and y = -1, including in the interaction.
  x <- model.matrix(~ Z * X2, transform(trial, Z = ifelse(Z == "n", 1, -1)))
  query <- model.matrix(~ Z * X2, transform(new, Z = 1))
  forest <- do.call(grf::quantile_forest, c(list(X = x, Y = trial$Y), opts))
  expect_equal(pred(new), unname(predict(forest, newdata = query)$predictions))
  expect_error(pred(transform(new, Z = "unknown")), "Unknown level in GRF predictor Z")
})

test_that("full CQR augments the trial without changing factor contrasts", {
  withr::with_seed(98, {
    trial <- data.frame(A = 0L, Y = rnorm(30), Z = factor(rep(letters[1:3], 10)),
                        X = runif(30, 0, 10))
    ec <- data.frame(A = 0L, Y = rnorm(12), Z = factor(rep(letters[1:3], 4)),
                     X = runif(12, 0, 10))
  })
  full <- function(e) {
    d <- dataInput(trial, e, models = list(outcome = Y ~ A, ps = A ~ 1,
                                          ss = ~ 1, cf = ~ Z + X))
    d[[1L]]$outcome.type <- d[[2L]]$outcome.type <- "cont"
    config <- intFRT:::.conformalControls(list(type = "full"), "cont",
      Regressor("grf", list(num.trees = 100L, seed = 617L)))
    intFRT:::.conformalP(config$cf.control, data.rct = d[[1L]], data.ec = d[[2L]],
                         cf.regressor = config$cf.regressor)
  }
  expect_identical(full(ec), full(transform(ec, Z = factor(Z, levels = rev(levels(Z))))))
})
