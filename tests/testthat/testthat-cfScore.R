original <- function(x, y, s, family, cf_score, cf_model, sig_level) {
  
  fit_cf_model_mean <- function(dat_train, dat_pred, family, cf_model) {
    if (cf_model == "glm") {
      fit <- glm(y ~ x, family = family, data = dat_train)
      predict(fit, newdata = dat_pred, type = "response")
    } else if (cf_model == "rf") {
      if (family == "gaussian") {
        fit <- randomForest::randomForest(x = dat_train$x, y = dat_train$y)
        predict(fit, newdata = dat_pred$x)
      } else if (family == "binomial") {
        fit <- randomForest::randomForest(x = dat_train$x, y = as.factor(dat_train$y))
        predict(fit, newdata = dat_pred$x, type = "prob")[,2]
      }
    }
  }
  
  fit_cf_model_mean_sd <- function(dat_train, dat_pred) { # family = "gaussian"
    # mean model
    fit1 <- glm(y ~ x, family = "gaussian", data = dat_train)
    ar_train <- abs(resid(fit1))
    # absolute residual model
    fit2 <- glm(ar_train ~ x, family = gaussian(link = "log"),
                data = dat_train %>% mutate(ar_train))
    yhat <- predict(fit1, newdata = dat_pred, type = "response")
    sighat <- predict(fit2, newdata = dat_pred, type = "response")
    lst(yhat, sighat)
  }
  
  fit_cf_model_quantile <- function(dat_train, dat_pred, a, cf_model) { # family = "gaussian"
    if (cf_model == "glm") {
      fit_low <- quantreg::rq(y ~ x, tau = a/2, data = dat_train)
      fit_up <- quantreg::rq(y ~ x, tau = 1 - a/2, data = dat_train)
      cbind(
        predict(fit_low, newdata = dat_pred),
        predict(fit_up, newdata = dat_pred)
      )
    } else if (cf_model == "rf") {
      rlang::check_installed("grf", reason = "to use `quantile_forest()`")
      fit <- grf::quantile_forest(dat_train$x, dat_train$y, quantiles = c(a/2, 1 - a/2))
      predict(fit, dat_pred$x)$predictions
    }
  }
  
  id_rc <- which(s == 1) # train & cal
  id_test <- which(s == 0) # test
    dat_train <- tibble(y = y[id_rc], x = x[id_rc, , drop = FALSE])
    dat_pred <- tibble(y = y[id_test], x = x[id_test, , drop = FALSE])
    # conformal score
    if (cf_score == "AR") {
      # prediction model
      yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
      # compute score
      score_pred <- abs(yhat_pred - y[id_test])
    } else if (cf_score == "local AR") {
      # prediction model
      hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
      # compute score
      score_pred <- abs(hat_pred$yhat - y[id_test]) / hat_pred$sighat
    } else if (cf_score == "CQR") {
      # prediction model
      qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
      # compute score
      score_pred <- pmax(qhat_pred[,1] - y[id_test], y[id_test] - qhat_pred[,2])
    } else if (cf_score == "NN") {
      rlang::check_installed("RANN", reason = "to use `nn2()`")
      # 1-nearest-neighbor
      d1 <- RANN::nn2(
        dat_train$x[dat_train$y == 1, , drop = FALSE],
        k = 2
      )$nn.dists[,2]
      d0 <- RANN::nn2(
        dat_train$x[dat_train$y == 0, , drop = FALSE],
        k = 2
      )$nn.dists[,2]
      # compute score
      score_pred <- rep(0, nrow(dat_pred))
      score_pred[dat_pred$y == 1] <- d1
      score_pred[dat_pred$y == 0] <- d0
    }
    score_pred

}

n <- 1000L
data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  models = list(outcome = Y~1,
                ps = A ~ 1,
                ss = ~ X1*X2,
                cf = ~ X1*X2)))
data_test$outcome.type <- "cont"

test_that("AR", {
  X <- rbind(model.matrix(data_test$models$ss, data_test$data),
             model.matrix(data_test$models$ss, data_test$data))
  X <- X[, -1L, drop = FALSE]
  
  o <- original(x = X, 
           y = c(data_test$Y, data_test$Y), 
           s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))), 
           family = "gaussian", 
           cf_score = "AR", 
           cf_model = "glm", 
           sig_level = 0.05)

  score <- structure("AR", class = "AR")
  n <- .cfScore.default(score, data_test, data_test, cf.regressor = Regressor("glm"))

  expect_equal(unname(o), n)
})

test_that("local AR", {
  X <- rbind(model.matrix(data_test$models$ss, data_test$data),
             model.matrix(data_test$models$ss, data_test$data))
  X <- X[, -1L, drop = FALSE]
  o <- original(x = X,
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "local AR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("localAR", class = "localAR")
  n <- .cfScore.localAR(score, data_test, data_test,
                        cf.regressor = Regressor("glm"))
  expect_equal(unname(o), n)
})

test_that("CQR rq", {
  X <- rbind(model.matrix(data_test$models$ss, data_test$data),
             model.matrix(data_test$models$ss, data_test$data))
  X <- X[, -1L, drop = FALSE]
  
  o <- original(x = X,
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "CQR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("CQR", class = "CQR")
  n <- .cfScore.CQR(score, data_test, data_test,
                    cf.regressor = Regressor("rq", args = list(tau = 0.05)))
  
  expect_equal(unname(o), n)
})

test_that("CQR rf", {
  X <- rbind(model.matrix(data_test$models$ss, data_test$data),
             model.matrix(data_test$models$ss, data_test$data))
  o <- withr::with_seed(
    123,
    original(x = X,
             y = c(data_test$Y, data_test$Y),
             s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
             family = "gaussian",
             cf_score = "CQR",
             cf_model = "rf",
             sig_level = 0.05))

  n <- withr::with_seed(
    123,
    {
      score <- structure("CQR", class = "CQR")
      n <- .cfScore.CQR(score, data_test, data_test,
                        cf.regressor = Regressor("grf", args = list(quantiles = 0.05)))
    })

  expect_equal(o, n)
})

# test_that("NN", {
#
#   data_test$Y <- withr::with_seed(2341, stats::rbinom(n, 1, 0.6))
#   o <- withr::with_seed(123,
#                         original(x = rbind(data_test$X, data_test$X),
#                                  y = c(data_test$Y, data_test$Y),
#                                  s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))),
#                                  family = "bin",
#                                  cf_score = "NN",
#                                  cf_model = "rf",
#                                  sig_level = 0.05))
#
#   n <- withr::with_seed(123,
#                         .cfScore.NN(data_test, data_test, outcome.type = "bin",
#                                      method = "rf", k = 2))
#
#   expect_equal(o, n)
# })
# 
n <- 1000L
data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               A = rbinom(n, 1, 0.2))),
  models = list(outcome = Y~1,
                ps = A ~ 1,
                ss = ~ 1,
                cf = ~ 1)))
data_test$outcome.type <- "cont"

test_that("AR intercept only", {
  o <- original(x = matrix(1.0, 2*n, 1L),
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "AR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("AR", class = "AR")
  n <- .cfScore.default(score, data_test, data_test,
                cf.regressor = Regressor("glm"))
  expect_equal(unname(o), n)
})

test_that("local AR intercept only", {
  o <- original(x = matrix(1.0, 2*n, 1L),
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "local AR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("localAR", class = "localAR")
  n <- .cfScore.localAR(score, data_test, data_test,
                cf.regressor = Regressor("glm"))

  expect_equal(unname(o), n)
})

test_that("CQR glm intercept only", {
  # original version does not work with intercept only model
  score <- structure("CQR", class = "CQR")
  expect_warning(.cfScore.CQR(score, data_test, data_test,
                          cf.regressor = Regressor("rq", args = list(tau = 0.05))))
})

test_that("CQR rf intercept only", {
  o <- withr::with_seed(123,
                        original(x = matrix(1, 2*n, 1L),
                                 y = c(data_test$Y, data_test$Y),
                                 s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                                 family = "gaussian",
                                 cf_score = "CQR",
                                 cf_model = "rf",
                                 sig_level = 0.05))

  score <- structure("CQR", class = "CQR")
  n <- withr::with_seed(
    123,
    {
      score <- structure("CQR", class = "CQR")
      .cfScore.CQR(score, data_test, data_test,
               cf.regressor = Regressor("grf", args = list(quantiles = 0.05)))
    })

  expect_equal(o, n)
})

# test_that("NN intercept only", {
#
#   data_test$Y <- withr::with_seed(2341, stats::rbinom(n, 1, 0.6))
#   o <- withr::with_seed(123,
#                         original(x = matrix(1, 2*n, 1L),
#                                  y = c(data_test$Y, data_test$Y),
#                                  s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))),
#                                  family = "bin",
#                                  cf_score = "NN",
#                                  cf_model = "rf",
#                                  sig_level = 0.05))
#
#   n <- withr::with_seed(123,
#                         .cfScore.NN(data_test, data_test, outcome.type = "bin",
#                                     method = "rf", k = 2))
#
#   expect_equal(o, n)
# })
# 
data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  models = list(outcome = Y~1,
                ps = A ~ 1,
                ss = ~ 1,
                cf = ~ 1)))
data_test$outcome.type <- "cont"

test_that("AR intercept only", {
  o <- original(x = matrix(1.0, 2*n, 1L),
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "AR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("AR", class = "AR")
  n <- .cfScore.default(score, data_test, data_test,
                cf.regressor = Regressor("glm"))
  expect_equal(unname(o), n)
})

test_that("local AR intercept only", {
  o <- original(x = matrix(1.0, 2*n, 1L),
                y = c(data_test$Y, data_test$Y),
                s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                family = "gaussian",
                cf_score = "local AR",
                cf_model = "glm",
                sig_level = 0.05)

  score <- structure("localAR", class = "localAR")
  n <- .cfScore.localAR(score, data_test, data_test,
                cf.regressor = Regressor("glm"))

  expect_equal(unname(o), n)
})

test_that("CQR glm intercept only", {
  # original version does not work with intercept only model
  score <- structure("CQR", class = "CQR")
  expect_warning(.cfScore.CQR(score, data_test, data_test,
                          cf.regressor = Regressor("rq", args = list(tau = 0.05))))
})

test_that("CQR rf intercept only", {
  o <- withr::with_seed(123,
                        original(x = matrix(1, 2*n, 1L),
                                 y = c(data_test$Y, data_test$Y),
                                 s = c(rep(1L, nrow(data_test$data)), rep(0L,nrow(data_test$data))),
                                 family = "gaussian",
                                 cf_score = "CQR",
                                 cf_model = "rf",
                                 sig_level = 0.05))

  score <- structure("CQR", class = "CQR")
  n <- withr::with_seed(
    123,
    {
      score <- structure("CQR", class = "CQR")
      .cfScore.CQR(score, data_test, data_test,
               cf.regressor = Regressor("grf", args = list(quantiles = 0.05)))
    })

  expect_equal(o, n)
})

# # test_that("NN intercept only", {
# #   
# #   data_test$Y <- withr::with_seed(2341, stats::rbinom(n, 1, 0.6))
# #   o <- withr::with_seed(123,
# #                         original(x = matrix(1, 2*n, 1L), 
# #                                  y = c(data_test$Y, data_test$Y), 
# #                                  s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
# #                                  family = "bin", 
# #                                  cf_score = "NN", 
# #                                  cf_model = "rf", 
# #                                  sig_level = 0.05))
# #   
# #   n <- withr::with_seed(123,
# #                         .cfScore.NN(data_test, data_test, outcome.type = "bin",
# #                                     method = "rf", k = 2))
# #   
# #   expect_equal(o, n)
# # })