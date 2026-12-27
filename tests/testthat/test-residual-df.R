# The six external outcomes near zero are selected at gamma = .5.
# Their outcome model has an intercept plus five independent covariates.
df_fixture <- function() {
  x <- withr::with_seed(1729, matrix(rnorm(300L), 60L, 5L))
  colnames(x) <- paste0("X", 1:5)
  trial <- data.frame(A = rep(0:1, each = 24L), Y = rep(c(-1, 1), 24L), x[1:48, ])
  external <- data.frame(A = 0L, Y = rep(c(-.1, .1, -3, 3), each = 3L), x[49:60, ])
  models <- list(outcome = Y ~ A + X1 + X2 + X3 + X4 + X5, ps = A ~ 1,
                 ss = ~ X1, cf = ~ 1)
  list(trial = trial, external = external, models = models)
}

fit_fixed_df <- function(data, method = "CfAIPW", gamma = .5, B = 0L,
                         regressor = Regressor("glm")) {
  d <- dataInput(data$trial, data$external, models = data$models)
  suppressMessages(ec_borrow(d[[1]], d[[2]], outcome.type = "cont", method = method,
    outcome.regressor = regressor, gamma.select = gamma, seed = 1234,
    cf.control = list(score = "AR", cv.folds = 4L), n.fisher = B, max.r = 10))
}

test_that("CSB with a prespecified threshold uses NB for a saturated EC fit and counts the affected draws", {
  data <- df_fixture()
  nb <- fit_fixed_df(data, "NbCovAdj", B = 3L)
  for (method in c("CfAIPW", "CfACW")) {
    z <- fit_fixed_df(data, method, B = 3L)
    expect_length(z$id.sel, 0L)
    expect_equal(z[[method]]$n.sel, 0L)
    expect_equal(z[[method]]$tau.hat, nb$NbCovAdj$tau.hat)
    expect_equal(z[[method]]$sd.hat, nb$NbCovAdj$sd.hat)
    expect_equal(z[[paste0(method, "+FRT")]], nb[["NbCovAdj+FRT"]])
    expect_identical(z$fallback$ec.residual.df,
                     list(observed = TRUE, permutations = rep(TRUE, 3L), count = 3L))
  }
  empty <- fit_fixed_df(data, gamma = 1)
  expect_identical(empty$fallback$ec.residual.df,
                   list(observed = FALSE, permutations = logical(), count = 0L))
  expect_equal(fit_fixed_df(data, gamma = 0)$CfAIPW$n.sel, 12L)
})

test_that("full borrowing checks fitted residual df, including aliased coefficients", {
  data <- df_fixture()
  data$external <- data$external[1:6, ]
  expect_equal(df.residual(lm(Y ~ X1 + X2 + X3 + X4 + X5, data$external)), 0)
  for (engine in c("glm", "lm")) {
    expect_error(fit_fixed_df(data, "AIPW", regressor = Regressor(engine)),
                 "External controls.*residual degrees of freedom", class = "intFRT_ec_no_df")
  }
  if (requireNamespace("parsnip", quietly = TRUE)) {
    spec <- parsnip::set_engine(parsnip::linear_reg(), "lm")
    expect_error(fit_fixed_df(data, "AIPW", regressor = Regressor("parsnip", spec)),
                 class = "intFRT_ec_no_df")
  }
  data$external$X5 <- data$external$X1
  expect_equal(df.residual(lm(Y ~ X1 + X2 + X3 + X4 + X5, data$external)), 1)
  expect_equal(suppressWarnings(fit_fixed_df(data, "AIPW"))$AIPW$n.sel, 6L)
})

test_that("CSB with a prespecified threshold propagates other variance errors even within an FRT draw", {
  data <- df_fixture()
  trial <- data
  trial$trial <- trial$trial[c(1:6, 25:48), ]
  expect_error(fit_fixed_df(trial, gamma = 0), "Trial controls.*residual degrees of freedom",
               class = "intFRT_variance_error")
  constant <- data
  constant$external$Y <- 0
  expect_error(fit_fixed_df(constant, gamma = 0), "positive residual variance",
               class = "intFRT_variance_error")

  # The only nonzero trial outcome moves to treatment on the first draw.
  data$trial$Y <- c(2, rep(0, 47))
  data$models$outcome <- Y ~ A
  expect_error(fit_fixed_df(data, gamma = 0, B = 1L), "Randomization 1 failed: Trial controls",
               class = "intFRT_variance_error")
})
