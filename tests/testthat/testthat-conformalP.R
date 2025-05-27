original <- function(x, y, s, family, cf, cf_score, cf_model,
                     split_train, cv_fold, sig_level) {
  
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
    
    if (cf == "jackknife+") {
      cv_fold <- length(id_rc)
      cf <- "cv+"
    }
    
    if (cf == "full") {
      p_cf <- map_dbl(id_test, function(j) { # for every EC j
        # data augmentation
        id_train <- id_pred <- c(j, id_rc)
        dat_train <- dat_pred <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
        # conformal score
        if (cf_score == "AR") {
          # prediction model
          yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
          # compute score
          score_pred <- abs(yhat_pred - y[id_pred])
        } else if (cf_score == "local AR") {
          # prediction model
          hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
          # compute score
          score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
        } else if (cf_score == "CQR") {
          # prediction model
          qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
          # compute score
          score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
        } else if (cf_score == "NN") {
          rlang::check_installed("RANN", reason = "to use `nn2()`")
          # 1-nearest-neighbor
          d1 <- RANN::nn2(
            dat_train %>% filter(y == 1) %>% pull(x),
            k = 2
          )$nn.dists[,2]
          d0 <- RANN::nn2(
            dat_train %>% filter(y == 0) %>% pull(x),
            k = 2
          )$nn.dists[,2]
          # compute score
          score_pred <- rep(0, nrow(dat_pred))
          score_pred[dat_pred$y == 1] <- d1
          score_pred[dat_pred$y == 0] <- d0
        }
        score_test_j <- score_pred[1]
        score_cal <- score_pred[-1]
        # conformal p-values
        mean(c(score_cal >= score_test_j, 1))
      })
    } else if (cf == "split") {
      # data split
      n_train <- ceiling(split_train * length(id_rc))
      n_cal <- length(id_rc) - n_train
      split_id_rc <- split(
        id_rc,
        c(rep(1, n_cal), rep(2, n_train)) %>% sample
      )
      id_cal <- split_id_rc[[1]]
      id_train <- split_id_rc[[2]]
      dat_train <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
      id_pred <- c(id_test, id_cal)
      dat_pred <- tibble(y = y[id_pred], x = x[id_pred, , drop = FALSE])
      # conformal score
      if (cf_score == "AR") {
        # prediction model
        yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
        # compute score
        score_pred <- abs(yhat_pred - y[id_pred])
      } else if (cf_score == "local AR") {
        # prediction model
        hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
        # compute score
        score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
      } else if (cf_score == "CQR") {
        # prediction model
        qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
        # compute score
        score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
      } else if (cf_score == "NN") {
        # 1-nearest-neighbor
        d1 <- RANN::nn2(
          dat_train %>% filter(y == 1) %>% pull(x),
          dat_pred %>% filter(y == 1) %>% pull(x),
          k = 1
        )$nn.dists %>% as.vector()
        d0 <- RANN::nn2(
          dat_train %>% filter(y == 0) %>% pull(x),
          dat_pred %>% filter(y == 0) %>% pull(x),
          k = 1
        )$nn.dists %>% as.vector()
        # compute score
        score_pred <- rep(0, nrow(dat_pred))
        score_pred[dat_pred$y == 1] <- d1
        score_pred[dat_pred$y == 0] <- d0
      }
      score_test <- head(score_pred, length(id_test))
      score_cal <- tail(score_pred, length(id_cal))
      # conformal p-values
      p_cf <- map_dbl(score_test, function(score_test_j) {
        mean(c(score_cal >= score_test_j, 1))
      })
    } else if (cf == "cv+") {
      # data split
      split_id_rc <- split(
        id_rc,
        (rep(1:cv_fold, ceiling(length(id_rc) / cv_fold))[1:length(id_rc)]) %>% sample
      )

      # conformal score
      compare_all <- map(split_id_rc, function(id_cal) {
        id_train <- setdiff(id_rc, id_cal)
        dat_train <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
        id_pred <- c(id_test, id_cal)
        dat_pred <- tibble(y = y[id_pred], x = x[id_pred, , drop = FALSE])
        if (cf_score == "AR") {
          # prediction model
          yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
          # compute score
          score_pred <- abs(yhat_pred - y[id_pred])
        } else if (cf_score == "local AR") {
          # prediction model
          hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
          # compute score
          score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
        } else if (cf_score == "CQR") {
          # prediction model
          qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
          # compute score
          score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
        } else if (cf_score == "NN") {
          # 1-nearest-neighbor
          d1 <- RANN::nn2(
            dat_train %>% filter(y == 1) %>% pull(x),
            dat_pred %>% filter(y == 1) %>% pull(x),
            k = 1
          )$nn.dists %>% as.vector()
          d0 <- RANN::nn2(
            dat_train %>% filter(y == 0) %>% pull(x),
            dat_pred %>% filter(y == 0) %>% pull(x),
            k = 1
          )$nn.dists %>% as.vector()
          # compute score
          score_pred <- rep(0, nrow(dat_pred))
          score_pred[dat_pred$y == 1] <- d1
          score_pred[dat_pred$y == 0] <- d0
        }
        score_test_k <- head(score_pred, length(id_test))
        score_cal_k <- tail(score_pred, length(id_cal))
        # compare
        map_dbl(score_test_k, function(score_test_l) {
          sum(score_cal_k >= score_test_l)
        })
      }) %>% sapply(function(x) x)

      # conformal p-values
      p_cf <- map_dbl(1:length(id_test), function(l) {
        (sum(compare_all[l,]) + 1) / (length(id_rc) + 1)
      })
    }
    p_cf

}

n <- 1000L
data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  outcome.model = Y~1,
  ps.model = A ~ 1,
  ss.model = ~ 1,
  cf.model = ~ X1*X2))

data_test <- .processDataInput(data_test, "Y", "A")

test_that("`.conformalP_iteration()` returns expected errors", {
  expect_error(.conformalP_iteration(),
               "`train` must be a dataInput object")
  expect_error(.conformalP_iteration(data_test),
               "`test` must be a dataInput object")
  
  expect_error(.conformalP_iteration(data_test, data_test),
               "`cf.control` must be a list")
  expect_error(.conformalP_iteration(data_test, data_test, 1),
               "`cf.control` must be a list")

  expect_error(.conformalP_iteration(data_test, data_test, list("AR")),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 100),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), list(100)),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 1L:10L),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 0L),
               "`n.test` must be an integer")
  
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 10L),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 10L, 100),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 10L, list(100)),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 10L, 1L:10L),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, list("AR"), 10L, 0L),
               "`n.cal` must be an integer")
  
  
})

test_that("`.conformalP_iteration()` returns expected results with AR", {
  cf_score <- .cfScore.general(data_test, data_test, outcome.type = "cont",
                               rct.trControl = append(caret::trainControl(method = "none"), 
                                                      list("MoreArgs" = list("method" = "glm",
                                                                             family = "gaussian"))), 
                               method = "glm", cfScore = "AR")

  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<"), 1) |> rowMeans()

  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     cf.control = list("score" = "AR", "method" = "glm"),
                                     rct.trControl = append(caret::trainControl(method = "none"), 
                                                            list("MoreArgs" = list("method" = "glm",
                                                                                   family = "gaussian"))), 
                                     n.test = 450L,
                                     n.cal = n - 450L,
                                     outcome.type = "cont"),
               expected)
  
  
})

test_that("`.conformalP_iteration()` returns expected results localAR", {
  cf_score <- .cfScore.localAR(data_test, data_test, outcome.type = "cont",
                               rct.trControl = append(caret::trainControl(method = "none"), 
                                                      list("MoreArgs" = list("method" = "glm",
                                                                             family = "gaussian"))), 
                               method = "glm", cfScore = "localAR")
  
  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<"), 1) |> rowMeans()
  
  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     cf.score = "localAR",
                                     n.test = 450L,
                                     n.cal = n - 450L,
                                     outcome.type = "cont",
                                     rct.trControl = append(caret::trainControl(method = "none"), 
                                                            list("MoreArgs" = list("method" = "glm",
                                                                                   family = "gaussian"))), 
                                     cf.control = list("score" = "localAR", "method" = "glm")),
                                     expected)
  
  
})

test_that("`.conformalP_iteration()` returns expected results CQR", {
  cf_score <- .cfScore.CQR(data_test, data_test, method = "rq", tau = 0.05)
  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()

  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     cf.score = "CQR",
                                     n.test = 450L,
                                     n.cal = n - 450L,
                                     outcome.type = "cont",
                                     cf.control = list("score" = "CQR", "method" = "rq", "tau" = 0.05)),
                                     expected)
  
  
})

test_that("`.conformalP_iteration()` returns expected results CQR", {
  cf_score <- withr::with_seed(
    123,
    .cfScore.CQR(data_test, data_test, method = "rf", tau = 0.05))
  
  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  
  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()
  
  expect_equal(
    withr::with_seed(
      123,
      .conformalP_iteration(train = data_test,
                            test = data_test,
                            cf.score = "CQR",
                            n.test = 450L,
                            n.cal = n - 450L,
                            outcome.type = "cont",
                            cf.control = list("score" = "CQR", "method" = "rf", "tau" = 0.05))),
                            expected)
  
  
})

test_that("`.conformalP_iteration()` returns expected results NN", {
  data_test$Y <- withr::with_seed(2341, stats::rbinom(n, 1, 0.6))
  
  cf_score <- withr::with_seed(
    123,
    .cfScore.NN(data_test, data_test, k = 2, cfScore = "NN"))
  
  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  
  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()
  
  expect_equal(
    withr::with_seed(
      123,
      .conformalP_iteration(train = data_test,
                            test = data_test,
                            cf.score = "NN",
                            n.test = 450L,
                            n.cal = n - 450L,
                            outcome.type = "bin",
                            cf.control = list("score" = "NN", "k" = 2))),
                            expected)
  
  
})

test_that("`.conformalP.full()` returns expected results", {
  
  test <- .subset(data_test, 1:10)
  o <- original(x = rbind(data_test$X, test$X), 
                y = c(data_test$Y, test$Y), 
                s = c(rep(1, nrow(data_test$X)), rep(0, nrow(test$X))), 
                family = "gaussian", 
                cf = "full", 
                cf_score = "AR", 
                cf_model = "glm",
                split_train = NA, cv_fold = NA, sig_level = NA)

  n <- .conformalP.full(data_test, test, outcome.type = "cont",
                        cf.control = list(score = "AR", method = "glm"), 
                        rct.trControl = append(caret::trainControl(method = "none"), 
                                               list("MoreArgs" = list("method" = "glm",
                                                                      family = "gaussian"))), 
                        ec.trControl = c(caret::trainControl(method = "none"),
                                         list("MoreArgs" = list(family = "gaussian"))))
  expect_equal(o, n)
  
})

test_that("`.conformalP.split()` returns expected results", {
  
  test <- data_test
  o <- withr::with_seed(
    23515,
    original(x = rbind(data_test$X, test$X), 
             y = c(data_test$Y, test$Y), 
             s = c(rep(1, nrow(data_test$X)), rep(0, nrow(test$X))), 
             family = "gaussian", 
             cf = "split", 
             cf_score = "AR", 
             cf_model = "glm",
             split_train = 0.6, cv_fold = NA, sig_level = NA) |> unname())
  
  n <- withr::with_seed(
    23515,
    .conformalP.split(data_test, test, outcome.type = "cont",
                      rct.trControl = append(caret::trainControl(method = "none"), 
                                             list("MoreArgs" = list("method" = "glm",
                                                                    family = "gaussian"))), 
                      cf.control = list(score = "AR", method = "glm", "split.train" = 0.6)))
  
  expect_equal(o, n)
})

test_that("`.conformalP.cv()` returns expected results", {
  
  test <- data_test
  o <- withr::with_seed(
    23515,
    original(x = rbind(data_test$X, test$X), 
             y = c(data_test$Y, test$Y), 
             s = c(rep(1, nrow(data_test$X)), rep(0, nrow(test$X))), 
             family = "gaussian", 
             cf = "cv+", 
             cf_score = "AR", 
             cf_model = "glm",
             split_train = 0.6, cv_fold = 4, sig_level = NA) |> unname())
  
  n <- withr::with_seed(
    23515,
    .conformalP.cv(data_test, test, outcome.type = "cont",
                   rct.trControl = append(caret::trainControl(method = "none"), 
                                          list("MoreArgs" = list("method" = "glm",
                                                                 family = "gaussian"))), 
                   cf.control = list(score = "AR", cv.fold = 4L, method = "glm")))
  expect_equal(o, n)
})

test_that("`.conformalP.jackknife()` returns expected results", {
  
  test <- .subset(data_test, 1:30)
  o <- withr::with_seed(
    23515,
    original(x = rbind(data_test$X, test$X), 
             y = c(data_test$Y, test$Y), 
             s = c(rep(1, nrow(data_test$X)), rep(0, nrow(test$X))), 
             family = "gaussian", 
             cf = "jackknife+", 
             cf_score = "AR", 
             cf_model = "glm",
             split_train = 0.6, cv_fold = 4, sig_level = NA) |> unname())
  
  n <- withr::with_seed(
    23515,
    .conformalP.jackknife(data_test, data.ec = test, outcome.type = "cont",
                          rct.trControl = append(caret::trainControl(method = "none"), 
                                                 list("MoreArgs" = list("method" = "glm",
                                                                        family = "gaussian"))), 
                          cf.control = list(score = "AR", method = "glm", cv.fold = 4)))

  expect_equal(o, n)
})

