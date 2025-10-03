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
      if (cf_score=="LC"){ # label conditional conformal
        # data split
        id_rc_Y0 <- id_rc[which(y[id_rc]==0)] # they should be larger than 3, ow, we cannot do split, and train set is not enough
        id_rc_Y1 <- id_rc[which(y[id_rc]==1)]
        
        # if (length(id_rc_Y0) < 3 || length(id_rc_Y1) < 3) {
        #   stop("Not enough reference controls for Y=0 or Y=1 to perform label-conditional conformal split.")
        # }
        id_test_Y0 <- id_test[which(y[id_test]==0)]
        id_test_Y1 <- id_test[which(y[id_test]==1)]

        split_id_rc_Y0 <- split(
          id_rc_Y0,
          (rep(1:cv_fold, ceiling(length(id_rc_Y0) / cv_fold))[1:length(id_rc_Y0)]) %>% sample
        )

        split_id_rc_Y1 <- split(
          id_rc_Y1,
          (rep(1:cv_fold, ceiling(length(id_rc_Y1) / cv_fold))[1:length(id_rc_Y1)]) %>% sample
        )
        
        # conformal score for Y=0
        compare_all_Y0 <- map(split_id_rc_Y0, function(id_cal) {
          id_train <- setdiff(id_rc_Y0, id_cal) # RC-Cali = train
          dat_train <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
          id_pred <- c(id_test_Y0, id_cal) # need predicted values
          dat_pred <- tibble(y = y[id_pred], x = x[id_pred, , drop = FALSE])
          # 1-nearest-neighbor
          d0 <- RANN::nn2(
            dat_train$x[dat_train$y == 0, , drop = FALSE],
            dat_pred$x[dat_pred$y == 0, , drop = FALSE],
            k = 1
          )$nn.dists %>% as.vector()
          # compute score
          score_pred_Y0 <- rep(0, nrow(dat_pred))
          score_pred_Y0[dat_pred$y == 0] <- d0
          
          score_test_k_Y0 <- head(score_pred_Y0, length(id_test_Y0))
          score_cal_k_Y0 <- tail(score_pred_Y0, length(id_cal))
          # compare
          map_dbl(score_test_k_Y0, function(score_test_l) {
            sum(score_cal_k_Y0 >= score_test_l)
          })
        }) %>% sapply(function(x) x)
        # conformal p-values for Y=0
        p_cf_Y0 <- map_dbl(1:length(id_test_Y0), function(l) {
          (sum(compare_all_Y0[l,]) + 1) / (length(id_rc_Y0) + 1)
        })

        # conformal score for Y=1
        compare_all_Y1 <- map(split_id_rc_Y1, function(id_cal) {
          id_train <- setdiff(id_rc_Y1, id_cal) # RC-Cali = train
          dat_train <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
          id_pred <- c(id_test_Y1, id_cal) # need predicted values
          dat_pred <- tibble(y = y[id_pred], x = x[id_pred, , drop = FALSE])
          # 1-nearest-neighbor
          d1 <- RANN::nn2(
            dat_train$x[dat_train$y == 1, , drop = FALSE],
            dat_pred$x[dat_pred$y == 1, , drop = FALSE],
            k = 1
          )$nn.dists %>% as.vector()
          # compute score
          score_pred_Y1 <- rep(0, nrow(dat_pred))
          score_pred_Y1[dat_pred$y == 1] <- d1
          
          score_test_k_Y1 <- head(score_pred_Y1, length(id_test_Y1))
          score_cal_k_Y1 <- tail(score_pred_Y1, length(id_cal))
          # compare
          map_dbl(score_test_k_Y1, function(score_test_l) {
            sum(score_cal_k_Y1 >= score_test_l)
          })
        }) %>% sapply(function(x) x)
        # conformal p-values for Y=1
        p_cf_Y1 <- map_dbl(1:length(id_test_Y1), function(l) {
          (sum(compare_all_Y1[l,]) + 1) / (length(id_rc_Y1) + 1)
        })

        # combine conformal p-values
        p_cf <- rep(NA,length(id_test))
        ind_Y0 <- match(id_test_Y0, id_test)
        ind_Y1 <- match(id_test_Y1, id_test)
        p_cf[ind_Y0] <- p_cf_Y0
        p_cf[ind_Y1] <- p_cf_Y1
      } else {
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
  models = list(outcome = Y~1,
                ps = A ~ 1,
                ss = ~ 1,
                cf = ~ X1*X2)))

data_test$outcome.type <- "cont"

test_that("`.conformalP_iteration()` returns expected errors", {
  expect_error(.conformalP_iteration(),
               "`train` must be a dataInput object")
  expect_error(.conformalP_iteration(data_test),
               "`test` must be a dataInput object")
  
  expect_error(.conformalP_iteration(data_test, data_test),
               "`score` must be provided")
  
  score <- structure("score", class = "score")
  expect_error(.conformalP_iteration(data_test, data_test, score),
               "`cf.regressor` must be provided")

  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm")),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 100),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), list(100)),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 1L:10L),
               "`n.test` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 0L),
               "`n.test` must be an integer")
  
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 10L),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 10L, 100),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 10L, list(100)),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 10L, 1L:10L),
               "`n.cal` must be an integer")
  expect_error(.conformalP_iteration(data_test, data_test, score, Regressor("glm"), 10L, 0L),
               "`n.cal` must be an integer")
  
  
})

test_that("`.conformalP_iteration()` returns expected results with AR", {
  score <- structure("AR", class = "AR")
  cf_score <- .cfScore.default(score, data_test, data_test,
                               cf.regressor = Regressor("glm"))

  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<"), 1) |> rowMeans()

  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     score = score,
                                     cf.regressor = Regressor("glm"), 
                                     n.test = 450L,
                                     n.cal = n - 450L),
               expected)
  
  
})

test_that("`.conformalP_iteration()` returns expected results localAR", {
  score <- structure("AR", class = "localAR")
  cf_score <- .cfScore.localAR(score, data_test, data_test,
                               cf.regressor = Regressor("glm"))

  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<"), 1) |> rowMeans()

  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     score = score,
                                     n.test = 450L,
                                     n.cal = n - 450L,
                                     cf.regressor = Regressor("glm")),
                                     expected)


})

test_that("`.conformalP_iteration()` returns expected results CQR", {
  score <- structure("AR", class = "CQR")
  cf_score <- .cfScore.CQR(score, data_test, data_test, 
                           cf.regressor = Regressor("rq", list(tau = 0.05)))
  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]
  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()

  expect_equal(.conformalP_iteration(train = data_test,
                                     test = data_test,
                                     score = score,
                                     n.test = 450L,
                                     n.cal = n - 450L,
                                     cf.regressor = Regressor("rq", list(tau = 0.05))),
                                     expected)


})

test_that("`.conformalP_iteration()` returns expected results CQR", {
  score <- structure("AR", class = "CQR")
  cf_score <- withr::with_seed(
    123,
    .cfScore.CQR(score, data_test, data_test, cf.regressor = Regressor("grf", list(quantiles = 0.05))))

  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]

  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()

  expect_equal(
    withr::with_seed(
      123,
      .conformalP_iteration(train = data_test,
                            test = data_test,
                            score = score,
                            n.test = 450L,
                            n.cal = n - 450L,
                            cf.regressor = Regressor("grf", list(quantiles = 0.05)))),
                            expected)


})

test_that("`.conformalP_iteration()` returns expected results NN", {
  score <- structure("AR", class = "NN")
  data_test$Y <- withr::with_seed(2341, stats::rbinom(n, 1, 0.6))
  attr(data_test$Y, "name") <- "Y"
  data_test$outcome.type <- "bin"

  cf_score <- withr::with_seed(
    123,
    .cfScore.NN(score, data_test, data_test, 
                cf.regressor = Regressor("NN", list(k = 2L))))

  score_test <- cf_score[1L:450L]
  score_cal <- cf_score[451L:n]

  expected <- cbind(outer(score_test, score_cal, FUN = "<="), 1) |> rowMeans()

  expect_equal(
    withr::with_seed(
      123,
      .conformalP_iteration(train = data_test,
                            test = data_test,
                            score = score,
                            n.test = 450L,
                            n.cal = n - 450L,
                            cf.regressor = Regressor("NN", list(k = 2L)))),
                            expected)


})

test_that("`.conformalP.full()` returns expected results", {

  test <- .subset(data_test, c(rep(TRUE, 10), rep(FALSE, n - 10)))
  X <- rbind(model.matrix(data_test$models$cf, data_test$data),
             model.matrix(data_test$models$cf, test$data))

  o <- original(x = X,
                y = c(data_test$Y, test$Y),
                s = c(rep(1, nrow(data_test$data)), rep(0, nrow(test$data))),
                family = "gaussian",
                cf = "full",
                cf_score = "AR",
                cf_model = "glm",
                split_train = NA, cv_fold = NA, sig_level = NA)

  score <- structure("AR", class = "AR")
  n <- .conformalP.full(data_test, test, outcome.type = "cont",
                        cf.control = list(score = score),
                        cf.regressor = Regressor("glm"))
  expect_equal(o, n)

})

test_that("`.conformalP.split()` returns expected results", {

  test <- data_test
  X <- rbind(model.matrix(data_test$models$cf, data_test$data),
             model.matrix(data_test$models$cf, test$data))
  o <- withr::with_seed(
    23515,
    original(x = X,
             y = c(data_test$Y, test$Y),
             s = c(rep(1, nrow(data_test$data)), rep(0, nrow(test$data))),
             family = "gaussian",
             cf = "split",
             cf_score = "AR",
             cf_model = "glm",
             split_train = 0.6, cv_fold = NA, sig_level = NA) |> unname())

  score <- structure("AR", class = "AR")
  n <- withr::with_seed(
    23515,
    .conformalP.split(data_test, test, 
                      cf.regressor = Regressor("glm"),
                      cf.control = list(score = score, "split.train" = 0.6)))

  expect_equal(o, n)
})

test_that("`.conformalP.cv()` returns expected results", {

  test <- data_test
  X <- rbind(model.matrix(data_test$models$cf, data_test$data),
             model.matrix(data_test$models$cf, test$data))
  o <- withr::with_seed(
    23515,
    original(x = X,
             y = c(data_test$Y, test$Y),
             s = c(rep(1, nrow(data_test$data)), rep(0, nrow(test$data))),
             family = "gaussian",
             cf = "cv+",
             cf_score = "AR",
             cf_model = "glm",
             split_train = 0.6, cv_fold = 4, sig_level = NA) |> unname())

  score = structure("AR", class = "AR")
  n <- withr::with_seed(
    23515,
    .conformalP.cv(data_test, test, outcome.type = "cont",
                   cf.regressor = Regressor("glm"),
                   cf.control = list(score = score, cv.fold = 4L)))
  expect_equal(o, n)
})

test_that("`.conformalP.cv()` returns expected results with LC", {
  data_test$Y <- withr::with_seed(2345, rbinom(nrow(data_test$data), 1, 0.4))
  attr(data_test$Y, "name") <- "Y"
  data_test$outcome.type <- "bin"

  test <- data_test
  X <- rbind(model.matrix(data_test$models$cf, data_test$data),
             model.matrix(data_test$models$cf, test$data))
  o <- withr::with_seed(
    23515,
    original(x = X,
             y = c(data_test$Y, test$Y),
             s = c(rep(1, nrow(data_test$data)), rep(0, nrow(test$data))),
             family = "binomial",
             cf = "cv+",
             cf_score = "LC",
             cf_model = "glm",
             split_train = 0.6, cv_fold = 4, sig_level = NA) |> unname())
  
  score = structure("NN", class = "NN")
  n <- withr::with_seed(
    23515,
    .conformalP.cv(data_test, test, outcome.type = "bin",
                   cf.regressor = Regressor("NN", list(k = 1L)),
                   cf.control = list(score = score, cv.fold = 4L, label.conditional = TRUE)))

  expect_equal(o, n)
})

test_that("`.conformalP.jackknife()` returns expected results", {

  test <- .subset(data_test, c(rep(TRUE, 30), rep(FALSE, n - 30)))
  X <- rbind(model.matrix(data_test$models$cf, data_test$data),
             model.matrix(data_test$models$cf, test$data))
  o <- withr::with_seed(
    23515,
    original(x = X,
             y = c(data_test$Y, test$Y),
             s = c(rep(1, nrow(data_test$data)), rep(0, nrow(test$data))),
             family = "gaussian",
             cf = "jackknife+",
             cf_score = "AR",
             cf_model = "glm",
             split_train = 0.6, cv_fold = 4, sig_level = NA) |> unname())

  score <- structure("AR", class = "AR")
  n <- withr::with_seed(
    23515,
    .conformalP.jackknife(data_test, data.ec = test,
                          cf.regressor = Regressor("glm"),
                          cf.control = list(score = score, cv.fold = 4)))

  expect_equal(o, n)
})

