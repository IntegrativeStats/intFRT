test_that("an omitted external treatment column is equivalent to explicit controls", {
  trial <- data.frame(y = 1:6, arm = rep(0:1, 3), x = 6:1)
  ec <- data.frame(y = c(1, 0, NA, 1), x = c(2, NA, 3, 4), unused = NA)
  models <- list(outcome = y ~ arm * x, ps = arm ~ 1)

  expect_message(inputs <- dataInput(trial, ec, models = models),
                 "treatment column 'arm' to zero")
  expect_equal(inputs[[1]], dataInput(trial, models = models))
  expect_equal(inputs[[2]], dataInput(trial, transform(ec, arm = 0), models = models)[[2]])
  expect_equal(inputs[[2]]$data$x, c(2, 4))
  expect_equal(as.integer(inputs[[2]]$A), c(0L, 0L))
  expect_false("arm" %in% names(ec))

  ec$arm <- c(NA, 0, 0, 0)
  expect_equal(dataInput(trial, ec, models = models)[[2]]$data$x, 4)
})

test_that("every external dataset needs the outcome and all model covariates", {
  trial <- data.frame(y = 1:6, arm = rep(0:1, 3), x1 = 6:1, x2 = 2:7,
                      x3 = 3:8, x4 = 4:9)
  models <- list(outcome = y ~ arm + x1, ps = arm ~ x2,
                 ss = ~ x3, cf = ~ I(x4^2))
  ec <- trial[trial$arm == 0, setdiff(names(trial), "arm")]

  for (column in names(ec)) {
    incomplete <- ec[setdiff(names(ec), column)]
    expect_error(dataInput(trial, incomplete, models = models),
                 paste("missing required columns:", column))
  }
  complete <- transform(ec, arm = 0)
  expect_error(dataInput(trial, complete, ec[c("x1", "x2")], models = models),
               "missing required columns: y, x3, x4")
})
