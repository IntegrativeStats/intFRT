original <- function(x, y, s, family, cf_score, cf_model, sig_level, sd_est = "model") {
  
  fit_cf_model_mean <-function(dat_train, dat_pred, family, cf_model) {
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
  
  fit_cf_model_mean_sd <- function(dat_train, dat_pred) { 
    # mean model
    fit1 <- glm(y ~ x, family = "binomial", data = dat_train)
    ar_train <-abs(resid(fit1, type = "response")) # STH ASK ABOUT THIS!
    
    # absolute residual model
    fit2 <- glm(ar_train ~ x, family = gaussian(link = "log"), # ar are skewed, log is more helpful
                data = dat_train %>% mutate(ar_train))
    yhat <- predict(fit1, newdata = dat_pred, type = "response")
    sighat <- predict(fit2, newdata = dat_pred, type = "response")
    lst(yhat, sighat)
  }
  
  fit_cf_model_quantile <- function(dat_train, dat_pred, a, cf_model) { # family = "binomial"
    if (cf_model == "glm") {
      if (abs(sd(dat_train$x)) < 1e-8) {
        form <- y ~ 1
      } else {
        form <- y ~ x
      }
      fit_low <- quantreg::rq(form, tau = a/2, data = dat_train)
      fit_up <- quantreg::rq(form, tau = 1 - a/2, data = dat_train)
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
  id_pred <- which(s == 0) # test
  
  dat_train <-tibble(y = y[id_rc], x = x[id_rc, , drop = FALSE])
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
    d1 <- RANN::nn2(dat_train$x[dat_train$y == 1L, , drop = FALSE],
                    dat_pred$x[dat_pred$y == 1L, , drop = FALSE],
                    k = 1
    )$nn.dists %>% as.vector()
    d0 <- RANN::nn2(
      dat_train$x[dat_train$y == 0L, , drop = FALSE],
      dat_pred$x[dat_pred$y == 0L, , drop = FALSE],
      k = 1
    )$nn.dists %>% as.vector()
    # compute score
    score_pred <- rep(0, nrow(dat_pred))
    score_pred[dat_pred$y == 1] <- d1
    score_pred[dat_pred$y == 0] <- d0
  } else if (cf_score == "NNR"){
    # nearest-neighbor-ratio
    d11 <- RANN::nn2(
      dat_train$x[dat_train$y == 1L, , drop = FALSE],
      dat_pred$x[dat_pred$y == 1L, , drop = FALSE],
      k = 1
    )$nn.dists %>% as.vector()
    d00 <- RANN::nn2(
      dat_train$x[dat_train$y == 0L, , drop = FALSE],
      dat_pred$x[dat_pred$y == 0L, , drop = FALSE],
      k = 1
    )$nn.dists %>% as.vector()
    d10 <- RANN::nn2(
      dat_train$x[dat_train$y == 0L, , drop = FALSE],
      dat_pred$x[dat_pred$y == 1L, , drop = FALSE],
      k = 1
    )$nn.dists %>% as.vector()
    d01 <- RANN::nn2(
      dat_train$x[dat_train$y == 1L, , drop = FALSE],
      dat_pred$x[dat_pred$y == 0L, , drop = FALSE],
      k = 1
    )$nn.dists %>% as.vector()
    # compute score
    score_pred <- rep(0, nrow(dat_pred))
    score_pred[dat_pred$y == 1] <- d11/{d10 + 1e-8}
    score_pred[dat_pred$y == 0] <- d00/{d01 + 1e-8}
  } else if (cf_score == "HPS"){
    # high-probability score
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- rep(0, nrow(dat_pred))
    score_pred[dat_pred$y == 1] <- -yhat_pred[dat_pred$y == 1]
    score_pred[dat_pred$y == 0] <- -(1-yhat_pred[dat_pred$y == 0])
  } else if (cf_score == "Standardized AR"){
    # standardized absolute residual
    # prediction model
    hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
    
    # compute sd in different ways
    if (sd_est == "model"){
      score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
    } else if (sd_est == "direct"){
      # phat(1-phat)
      score_pred <- abs(hat_pred$yhat - y[id_pred]) / sqrt(hat_pred$yhat*(1-hat_pred$yhat))
    }
  } else if (cf_score == "APS"){
    # adaptive prediction sets
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- rep(0, nrow(dat_pred))
    score_pred[dat_pred$y == 1] <- -((1-yhat_pred[dat_pred$y == 1]) * 
                                       as.integer((1-yhat_pred[dat_pred$y == 1]) <= yhat_pred[dat_pred$y == 1]) + 
                                       yhat_pred[dat_pred$y == 1])
    score_pred[dat_pred$y == 0] <- -(yhat_pred[dat_pred$y == 0] * 
                                       as.integer(yhat_pred[dat_pred$y == 0] <= (1-yhat_pred[dat_pred$y == 0])) + 
                                       (1-yhat_pred[dat_pred$y == 0]))
  } else if (cf_score == "RANK"){
    # rank-based
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- rep(0, nrow(dat_pred))
    score_pred[dat_pred$y == 1] <- -as.integer((1-yhat_pred[dat_pred$y == 1]) < yhat_pred[dat_pred$y == 1])
    score_pred[dat_pred$y == 0] <- -as.integer(yhat_pred[dat_pred$y == 0] < (1-yhat_pred[dat_pred$y == 0]))
  } else if (cf_score == "BCE"){
    # binary cross-entropy loss
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- -(y[id_pred]*log(yhat_pred)+(1-y[id_pred])*log(1-yhat_pred))
  } else if (cf_score == "HL"){
    # hinge loss
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- pmax(0,1-y[id_pred]*log(yhat_pred/(1-yhat_pred))+(1-y[id_pred])*log(yhat_pred/(1-yhat_pred)))
  } else if (cf_score == "SHL"){
    # hinge loss
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- (pmax(0,1-y[id_pred]*log(yhat_pred/(1-yhat_pred))+(1-y[id_pred])*log(yhat_pred/(1-yhat_pred))))^2
  } else if (cf_score == "MSE"){
    # Mean Squared Error
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- (y[id_pred]-yhat_pred)^2
  } else if (cf_score == "EL"){
    # exponential loss
    yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
    # compute score
    score_pred <- exp(-(y[id_pred]-(1-y[id_pred]))*log(yhat_pred/(1-yhat_pred)))
  }
  score_pred
  
}

n <-1000L
data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rbinom(n, 1, 0.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  outcome.model = Y~1,
  ps.model = A ~ 1,
  ss.model = ~ X1*X2,
  cf.model = ~ X1*X2))

data_test <- .processDataInput(data_test, "Y", "A")

test_that("general", {
  
  for (cf in c("AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL")) {
    orig <- original(x = cbind(1.0, rbind(data_test$X, data_test$X)), 
                     y = c(data_test$Y, data_test$Y), 
                     s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                     family = "binomial", 
                     cf_score = cf, 
                     cf_model = "glm", 
                     sig_level = 0.05)
    
    new <-.cfScore.general(data_test, data_test, outcome.type = "bin",
                           rct.trControl = append(caret::trainControl(method = "none"), 
                                                  list("MoreArgs" = list("method" = "glm",
                                                                         family = "binomial"))), 
                           method = "glm", cfScore = cf)
    expect_equal(orig, new)
    
  }
})

test_that("localAR", {
  
  orig <- original(x = rbind(data_test$X, data_test$X), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "local AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = rbind(data_test$X, data_test$X), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = rbind(data_test$X, data_test$X), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05,
                   sd_est = "direct")
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "stdAR")
  expect_equal(orig, new)
  
})

test_that("CQR glm", {
  
  for (model in c("glm", "rf")) {
    orig <- original(x = rbind(data_test$X, data_test$X), 
                     y = c(data_test$Y, data_test$Y), 
                     s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                     family = "binomial", 
                     cf_score = "CQR", 
                     cf_model = model, 
                     sig_level = 0.05)
    
    new <-.cfScore.CQR(data_test, data_test, method = ifelse(model == "glm", "rq", "rf"), tau = 0.05)
    expect_equal(orig, new)
  }
})

test_that("NN", {
  
  for (score in c("NN", "NNR")) {
    orig <- withr::with_seed(
      123,
      original(x = cbind(1, rbind(data_test$X, data_test$X)), 
               y = c(data_test$Y, data_test$Y), 
               s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
               family = "bin", 
               cf_score = score, 
               cf_model = "rf", 
               sig_level = 0.05))
    
    new <-withr::with_seed(
      123,
      .cfScore.NN(data_test, data_test, outcome.type = "bin",
                  method = "rf", k = 1, cfScore = score))
    
    expect_equal(orig, new)
  }
})


### Intercept only communicated as an empty X matrix w/ NULL model

data_test$X <- matrix(1, n, 0L)
data_test$cfName <- NULL
data_test$mainName <- NULL
data_test$contName <- NULL
data_test$psName <- NULL
data_test$response.name <- "Y"
data_test$tx.name <- "A"

test_that("general - intercept only v1", {
  
  for (cf in c("AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL")) {
    orig <- original(x = matrix(1.0, 2*n, 1L), 
                     y = c(data_test$Y, data_test$Y), 
                     s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                     family = "binomial", 
                     cf_score = cf, 
                     cf_model = "glm", 
                     sig_level = 0.05)
    
    new <- .cfScore.general(data_test, data_test, outcome.type = "bin",
                            rct.trControl = append(caret::trainControl(method = "none"), 
                                                   list("MoreArgs" = list("method" = "glm",
                                                                          family = "binomial"))), 
                            method = "glm", cfScore = cf)
    expect_equal(orig, new)
    
  }
})

test_that("localAR - intercept only v1", {
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "local AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <- .cfScore.localAR(data_test, data_test, outcome.type = "bin",
                          rct.trControl = append(caret::trainControl(method = "none"), 
                                                 list("MoreArgs" = list("method" = "glm",
                                                                        family = "binomial"))), 
                          method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05,
                   sd_est = "direct")
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "stdAR")
  expect_equal(orig, new)
  
})

test_that("CQR - intercept only v1", {
  
  for (model in c("glm", "rf")) {
    ## warnings are generated by rq when intercept only
    orig <- suppressWarnings(
      original(x = matrix(1.0, 2*n, 1L),
               y = c(data_test$Y, data_test$Y), 
               s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
               family = "binomial", 
               cf_score = "CQR", 
               cf_model = model, 
               sig_level = 0.05))
    
    new <- suppressWarnings(
      .cfScore.CQR(data_test, data_test, 
                   method = ifelse(model == "glm", "rq", "rf"), 
                   tau = 0.05))
    expect_equal(orig, new)
  }
})

test_that("NN - intercept only v1", {
  
  for (score in c("NN", "NNR")) {
    orig <- withr::with_seed(
      123,
      original(x = matrix(1.0, 2*n, 1L), 
               y = c(data_test$Y, data_test$Y), 
               s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
               family = "bin", 
               cf_score = score, 
               cf_model = "rf", 
               sig_level = 0.05))
    
    new <-withr::with_seed(
      123,
      .cfScore.NN(data_test, data_test, outcome.type = "bin",
                  method = "rf", k = 1, cfScore = score))
    
    expect_equal(orig, new)
  }
})

### Intercept only communicated through model

data_test <- suppressWarnings(dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rbinom(n, 1, .7),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  outcome.model = Y~1,
  ps.model = A ~ 1,
  ss.model = ~ 1,
  cf.model = ~ 1))

data_test <- .processDataInput(data_test, "Y", "A")

test_that("general - intercept only v2", {
  
  for (cf in c("AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL")) {
    orig <- original(x = matrix(1.0, 2*n, 1L), 
                     y = c(data_test$Y, data_test$Y), 
                     s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                     family = "binomial", 
                     cf_score = cf, 
                     cf_model = "glm", 
                     sig_level = 0.05)
    
    new <- .cfScore.general(data_test, data_test, outcome.type = "bin",
                            rct.trControl = append(caret::trainControl(method = "none"), 
                                                   list("MoreArgs" = list("method" = "glm",
                                                                          family = "binomial"))), 
                            method = "glm", cfScore = cf)
    expect_equal(orig, new)
    
  }
})

test_that("localAR - intercept only v2", {
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "local AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <- .cfScore.localAR(data_test, data_test, outcome.type = "bin",
                          rct.trControl = append(caret::trainControl(method = "none"), 
                                                 list("MoreArgs" = list("method" = "glm",
                                                                        family = "binomial"))), 
                          method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05)
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "localAR")
  expect_equal(orig, new)
  
  orig <- original(x = matrix(1.0, 2*n, 1L), 
                   y = c(data_test$Y, data_test$Y), 
                   s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
                   family = "binomial", 
                   cf_score = "Standardized AR", 
                   cf_model = "glm", 
                   sig_level = 0.05,
                   sd_est = "direct")
  
  new <-.cfScore.localAR(data_test, data_test, outcome.type = "bin",
                         rct.trControl = append(caret::trainControl(method = "none"), 
                                                list("MoreArgs" = list("method" = "glm",
                                                                       family = "binomial"))), 
                         method = "glm", cfScore = "stdAR")
  expect_equal(orig, new)
  
})

test_that("CQR - intercept only v2", {
  
  for (model in c("glm", "rf")) {
    ## warnings are generated by rq when intercept only
    orig <- suppressWarnings(
      original(x = matrix(1.0, 2*n, 1L),
               y = c(data_test$Y, data_test$Y), 
               s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
               family = "binomial", 
               cf_score = "CQR", 
               cf_model = model, 
               sig_level = 0.05))
    
    new <- suppressWarnings(
      .cfScore.CQR(data_test, data_test, 
                   method = ifelse(model == "glm", "rq", "rf"), 
                   tau = 0.05))
    expect_equal(orig, new)
  }
})

test_that("NN - intercept only v2", {
  
  for (score in c("NN", "NNR")) {
    orig <- withr::with_seed(
      123,
      original(x = matrix(1.0, 2*n, 1L), 
               y = c(data_test$Y, data_test$Y), 
               s = c(rep(1L, nrow(data_test$X)), rep(0L,nrow(data_test$X))), 
               family = "bin", 
               cf_score = score, 
               cf_model = "rf", 
               sig_level = 0.05))
    
    new <-withr::with_seed(
      123,
      .cfScore.NN(data_test, data_test, outcome.type = "bin",
                  method = "rf", k = 1, cfScore = score))
    
    expect_equal(orig, new)
  }
})