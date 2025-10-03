library(dplyr)
library(tibble)
library(purrr)

fit_outcome_model <- function(dat, family, outcome_model) {
  if (outcome_model == "glm") {
    m1 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 1))

    m1 <- predict(m1, dat, "response")
    m0 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 0))

    m0 <- predict(m0, dat, "response")
  } else if (outcome_model == "rf") {
    rlang::check_installed("randomForest", reason = "to use `randomForest()`")
    if (family == "gaussian") {
      m1 <- randomForest::randomForest(dat$X[dat$A == 1, , drop = FALSE], dat$Y[dat$A == 1]) %>%
        predict(dat$X)
      m0 <- randomForest::randomForest(dat$X[dat$A == 0, , drop = FALSE], dat$Y[dat$A == 0]) %>%
        predict(dat$X)
    } else if (family == "binomial") {
      m1 <- randomForest::randomForest(
        dat$X[dat$A == 1, , drop = FALSE], as.factor(dat$Y[dat$A == 1])
      ) %>%
        predict(dat$X, type = "prob") %>%
        {.[, 2]}
      m0 <- randomForest::randomForest(
        dat$X[dat$A == 0, , drop = FALSE], as.factor(dat$Y[dat$A == 0])
      ) %>%
        predict(dat$X, type = "prob") %>%
        {.[, 2]}
    }
  }
  lst(m1, m0)
}

compute_cw <- function(S, X) {
  n_rct <- sum(S == 1)
  n_ec <- sum(S == 0)
  
  dat_df <- as.data.frame(X)
  dat_df$S <- S
  W.out <- WeightIt::weightit(
    as.formula(paste("S ~", paste(names(dat_df)[-ncol(dat_df)], collapse = " + "))),
    data = dat_df, estimand = "ATT", method = "ebal", include.obj = T
  )
  w <- W.out$weights / n_ec
#  X <- X[, -1L, drop = FALSE]
  Xscale <- WeightIt:::.make_closer_to_1(X)
  Xtarget <- purrr::map(1:ncol(Xscale), function(j) {
    Xscale[,j] - colMeans(Xscale[S == 1, , drop=F])[j]
  }) %>% sapply(function(x) x)
  ww_init <- exp(-Xtarget[, tail(1:ncol(Xtarget), length(W.out$obj$`0`$par))] %*% W.out$obj$`0`$par)
  ww <- ww_init / sum(ww_init[S == 0])
  w[S == 1] <- ww[S == 1]
  qhat <- w * n_rct
  
  if (any(is.na(qhat) | is.nan(qhat) | is.infinite(qhat))) {
    pS <- glm(S ~ X, family = "binomial", tibble(S, X)) %>%
      predict(tibble(S, X), "response")
    qhat <- pS / (1 - pS)
  }
  
  qhat
}

rct_aipw <- function(dat, family, outcome_model, small_n_adj) {
  n_rt <- sum(dat$A == 1 & dat$S == 1)
  n_rct <- sum(dat$S == 1)
  dat_rct <- tibble(Y = dat$Y[dat$S == 1],
                    A = dat$A[dat$S == 1],
                    S = dat$S[dat$S == 1],
                    X = dat$X[dat$S == 1, , drop = FALSE])
  
  m10 <- fit_outcome_model(dat_rct, family, outcome_model)
  m1 <- m10$m1
  m0 <- m10$m0
  
  pA <- n_rt / n_rct

  d <- with(
    dat_rct,
    m1 + A / pA * (Y - m1) - m0 - (1 - A) / (1 - pA) * (Y - m0)
  )

  if (small_n_adj) {
    dof <- max(n_rct - ncol(dat$X) * 2, 1)
    se <- sqrt(sum((d - mean(d))^2) / dof^2)
  } else {
    se <- sqrt(sum((d - mean(d))^2) / n_rct^2)
  }

  tibble(
    est = mean(d),
    se = se
  )
}

rct_ec_aipw_acw <- function(dat, family, outcome_model, max_r, small_n_adj, cw = FALSE) {
  n_rt <- sum(dat$A == 1 & dat$S == 1)
  n_rc <- sum(dat$A == 0 & dat$S == 1)
  n_rct <- sum(dat$S == 1)
  n_all <- dat %>% nrow
  m10 <- fit_outcome_model(dat, family, outcome_model)
  m1 <- m10$m1
  m0 <- m10$m0
  pA <- n_rt / n_rct

  w1 <- with(
    dat,
    S * A / pA
  )
  d1 <- with(
    dat,
    (n_all / n_rct) * (S * m1 +  w1 * (Y - m1))
  )
  
  if (family == "gaussian") {
    r1 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 0 & dat$S == 1)) %>%
      resid(type = "response") %>% var
    r0 <- glm(Y ~ X, family = family, dat, subset = (dat$S == 0)) %>%
      resid(type = "response") %>% var
    r <- min(r1 / r0, max_r)
  } else if (family == "binomial") {
    r <- 1
  }
  if (cw) {
    qhat <- compute_cw(dat$S, dat$X)
  } else {
    pS <- glm(S ~ X, family = "binomial", dat) %>% predict(dat, "response")
    qhat <- pS / (1 - pS)
  }
  w0init <- with(
    dat,
    qhat * (S * (1 - A) + (1 - S) * r) / (qhat * (1 - pA) + r)
  )
  w0 <- w0init / sum(w0init) * n_rct
  d0 <- with(
    dat,
    (n_all / n_rct) * (S * m0 +  w0 * (Y - m0))
  )

  d <- d1 - d0
  est <- mean(d)

  if (small_n_adj) {
    if (any(colMeans(dat$X) == 1.0)) {
      nx <- ncol(dat$X)
    } else {
      nx <- ncol(dat$X) + 1
    }
    dof <- max(n_all - nx * 2, 1)
    se <- sqrt(sum((d - dat$S * (n_all) / n_rct * mean(d))^2) / dof^2)
  } else {
    se <- sqrt(sum((d - dat$S * (n_all) / n_rct * mean(d))^2) / n_all^2)
  }

  tibble(est, se, ess_sel = max(0, ESS(w0) - n_rc))
}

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
  fit1 <- glm(y ~ x, family = "gaussian", data = dat_train)
  ar_train <- abs(resid(fit1))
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

conformal_p <- function(x, y, s, family, cf, cf_score, cf_model,
                        split_train, cv_fold, sig_level) {
  id_rc <- which(s == 1) # train & cal
  id_test <- which(s == 0) # test
  
  if (cf == "jackknife+") {
    cv_fold <- length(id_rc)
    cf <- "cv+"
  }
  
  if (cf == "full") {
    p_cf <- purrr::map_dbl(id_test, function(j) { # for every EC j
      id_train <- id_pred <- c(j, id_rc)
      dat_train <- dat_pred <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
      if (cf_score == "AR") {
        yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
        score_pred <- abs(yhat_pred - y[id_pred])
      } else if (cf_score == "local AR") {
        hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
        score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
      } else if (cf_score == "CQR") {
        qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
        score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
      } else if (cf_score == "NN") {
        rlang::check_installed("RANN", reason = "to use `nn2()`")
        d1 <- RANN::nn2(
          dat_train$x[dat_train$y == 1, , drop = FALSE],
          k = 2
        )$nn.dists[,2]
        d0 <- RANN::nn2(
          dat_train$x[dat_train$y == 1, , drop = FALSE],
          k = 2
        )$nn.dists[,2]
        score_pred <- rep(0, nrow(dat_pred))
        score_pred[dat_pred$y == 1] <- d1
        score_pred[dat_pred$y == 0] <- d0
      }
      score_test_j <- score_pred[1]
      score_cal <- score_pred[-1]
      mean(c(score_cal >= score_test_j, 1))
    })
  } else if (cf == "split") {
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
    if (cf_score == "AR") {
      yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
      score_pred <- abs(yhat_pred - y[id_pred])
    } else if (cf_score == "local AR") {
      hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
      score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
    } else if (cf_score == "CQR") {
      qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
      score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
    } else if (cf_score == "NN") {
      d1 <- RANN::nn2(
        dat_train$x[dat_train$y == 1, , drop = FALSE],
        dat_pred$x[dat_pred$y == 1, , drop = FALSE],
        k = 1
      )$nn.dists %>% as.vector()
      d0 <- RANN::nn2(
        dat_train$x[dat_train$y == 0, , drop = FALSE],
        dat_pred$x[dat_pred$y == 0, , drop = FALSE],
        k = 1
      )$nn.dists %>% as.vector()
      score_pred <- rep(0, nrow(dat_pred))
      score_pred[dat_pred$y == 1] <- d1
      score_pred[dat_pred$y == 0] <- d0
    }
    score_test <- head(score_pred, length(id_test))
    score_cal <- tail(score_pred, length(id_cal))
    p_cf <- purrr::map_dbl(score_test, function(score_test_j) {
      mean(c(score_cal >= score_test_j, 1))
    })
  } else if (cf == "cv+") {

    split_id_rc <- split(
      id_rc,
      (rep(1:cv_fold, ceiling(length(id_rc) / cv_fold))[1:length(id_rc)]) %>% sample
    )
    
    compare_all <- purrr::map(split_id_rc, function(id_cal) {
      id_train <- setdiff(id_rc, id_cal)
      dat_train <- tibble(y = y[id_train], x = x[id_train, , drop = FALSE])
      id_pred <- c(id_test, id_cal)
      dat_pred <- tibble(y = y[id_pred], x = x[id_pred, , drop = FALSE])
      if (cf_score == "AR") {
        yhat_pred <- fit_cf_model_mean(dat_train, dat_pred, family, cf_model)
        score_pred <- abs(yhat_pred - y[id_pred])
      } else if (cf_score == "local AR") {
        hat_pred <- fit_cf_model_mean_sd(dat_train, dat_pred)
        score_pred <- abs(hat_pred$yhat - y[id_pred]) / hat_pred$sighat
      } else if (cf_score == "CQR") {
        qhat_pred <- fit_cf_model_quantile(dat_train, dat_pred, sig_level, cf_model)
        score_pred <- pmax(qhat_pred[,1] - y[id_pred], y[id_pred] - qhat_pred[,2])
      } else if (cf_score == "NN") {
        d1 <- RANN::nn2(
          dat_train$x[dat_train$y == 1, , drop = FALSE],
          dat_pred$x[dat_pred$y == 1, , drop = FALSE],
          k = 1
        )$nn.dists %>% as.vector()
        d0 <- RANN::nn2(
          dat_train$x[dat_train$y == 0, , drop = FALSE],
          dat_pred$x[dat_pred$y == 0, , drop = FALSE],
          k = 1
        )$nn.dists %>% as.vector()
        score_pred <- rep(0, nrow(dat_pred))
        score_pred[dat_pred$y == 1] <- d1
        score_pred[dat_pred$y == 0] <- d0
      }
      score_test_k <- head(score_pred, length(id_test))
      score_cal_k <- tail(score_pred, length(id_cal))
      purrr::map_dbl(score_test_k, function(score_test_l) {
        sum(score_cal_k >= score_test_l)
      })
    }) %>% sapply(function(x) x)
    p_cf <- purrr::map_dbl(1:length(id_test), function(l) {
      (sum(compare_all[l,]) + 1) / (length(id_rc) + 1)
    })
  }
  p_cf
}

ESS <- function (w) {
  sum(w)^2 / sum(w^2)
}

add_name <- function(l, new) {
  l$res <- l$res %>% mutate(method = paste0(method, " ", new))
  l
}

ec_borrow_orig <- function(
    Y, A, S, X,
    method = "Conformal Selective Borrow AIPW",
    family = "gaussian",
    n_fisher = NULL,
    n_boot = NULL,
    gamma_sel = 0.6,
    cf = "cv+",
    cf_score = "AR",
    cf_model = "glm",
    split_train = 0.75,
    cv_fold = 10,
    outcome_model = "glm",
    max_r = Inf,
    sig_level = 0.05,
    small_n_adj = TRUE,
    parallel = FALSE,
    n_cores = parallel::detectCores(logical = FALSE),
    output_frt = FALSE,
    sd_est = NULL,
    seed = NULL
) {
  
  if (missing(seed) || is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, size = 1L)
  }
  seeds_steps <- withr::with_seed(seed,
                                  sample.int(.Machine$integer.max, size = 3L))
  dat_origin <- tibble(Y, A, S, X)
  rm(Y, A, S, X)
  
  if (identical(method, "No Borrow DiM")) {
    est_fun <- function(dat) {
      fit <- t.test(
        x = dat$Y[dat$A == 1 & dat$S == 1],
        y = dat$Y[dat$A == 0 & dat$S == 1]
      )
      tibble(
        est = -(fit$estimate %>% diff %>% unname),
        se = fit$stderr,
        ci_l = fit$conf.int[1],
        ci_u = fit$conf.int[2],
        p_value = fit$p.value,
        # borrow no EC
        ess_sel = 0,
        id_sel = list(NULL)
      )
    }
    gamma_sel <- 1
  }
  
  if (identical(method, "No Borrow AIPW")) {
    est_fun <- function(dat) {
      rct_aipw(dat, family, outcome_model, small_n_adj) %>%
        # borrow no EC
        mutate(
          ess_sel = 0,
          id_sel = list(NULL)
        )
    }
    gamma_sel <- 1
  }
  
  if (identical(method, "Borrow Naive")) {
    est_fun <- function(dat) {
      n_ec <- sum(dat$A == 0 & dat$S == 0)
      dat_naive <- dat %>% mutate(S = 1)
      rct_aipw(dat_naive, family, outcome_model, small_n_adj) %>%
        # borrow no EC
        mutate(
          ess_sel = n_ec,
          id_sel = list(which(dat$S == 0))
        )
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow OM")) {
    est_fun <- function(dat) {
      n_ec <- sum(dat$A == 0 & dat$S == 0)
      
      m10 <- fit_outcome_model(dat, family, outcome_model)
      m1 <- m10$m1
      m0 <- m10$m0
      d <- m1[dat$S == 1L] - m0[dat$S == 1L]
      tibble(
        est = mean(d),
        # borrow all ECs
        ess_sel = n_ec,
        id_sel = list(which(dat$S == 0))
      )
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow IPW")) {
    est_fun <- function(dat) {
      n_rt <- sum(dat$A == 1 & dat$S == 1)
      n_rc <- sum(dat$A == 0 & dat$S == 1)
      n_rct <- sum(dat$S == 1)
      n_all <- dat %>% nrow
      
      pA <- n_rt / n_rct
      w1 <- with(
        dat,
        S * A / pA
      )
      d1 <- with(
        dat,
        (n_all / n_rct) * w1 * Y
      )
      
      if (family == "gaussian") {
        r1 <- glm(Y ~ X, family = family, dat, subset = dat$A == 0 & dat$S == 1) %>%
          resid(type = "response") %>% var
        r0 <- glm(Y ~ X, family = family, dat, subset = dat$S == 0) %>%
          resid(type = "response") %>% var
        r <- min(r1 / r0, max_r)
      } else if (family == "binomial") {
        r <- 1
      }
      pS <- glm(S ~ X, family = "binomial", dat) %>% predict(dat, "response")
      qhat <- pS / (1 - pS)
      w0 <- with(
        dat,
        qhat * (S * (1 - A) + (1 - S) * r) / (qhat * (1 - pA) + r)
      )
      d0 <- with(
        dat,
        (n_all / n_rct) * w0 * Y
      )
      
      d <- d1 - d0
      tibble(
        est = mean(d),
        ess_sel = max(0, ESS(w0) - n_rc),
        id_sel = list(which(dat$S == 0))
      )
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow staIPW")) {
    est_fun <- function(dat) {
      n_rt <- sum(dat$A == 1 & dat$S == 1)
      n_rc <- sum(dat$A == 0 & dat$S == 1)
      n_rct <- sum(dat$S == 1)
      n_all <- dat %>% nrow
      
      pA <- n_rt / n_rct
      w1 <- with(
        dat,
        S * A / pA
      )
      d1 <- with(
        dat,
        (n_all / n_rct) * w1 * Y
      )
      
      if (family == "gaussian") {
        r1 <- glm(Y ~ X, family = family, dat, subset = dat$A == 0 & dat$S == 1) %>%
          resid(type = "response") %>% var
        r0 <- glm(Y ~ X, family = family, dat, subset = dat$S == 0) %>%
          resid(type = "response") %>% var
        r <- min(r1 / r0, max_r)
      } else if (family == "binomial") {
        r <- 1
      }
      pS <- glm(S ~ X, family = "binomial", dat) %>% predict(dat, "response")
      qhat <- pS / (1 - pS)
      w0init <- with(
        dat,
        qhat * (S * (1 - A) + (1 - S) * r) / (qhat * (1 - pA) + r)
      )
      w0 <- w0init / sum(w0init) * n_rct
      d0 <- with(
        dat,
        (n_all / n_rct) * w0 * Y
      )
      
      d <- d1 - d0
      tibble(
        est = mean(d),
        ess_sel = max(0, ESS(w0) - n_rc),
        id_sel = list(which(dat$S == 0))
      )
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow CW")) {
    est_fun <- function(dat) {
      n_rt <- sum(dat$A == 1 & dat$S == 1)
      n_rc <- sum(dat$A == 0 & dat$S == 1)
      n_rct <- sum(dat$S == 1)
      n_all <- dat %>% nrow
      
      pA <- n_rt / n_rct
      w1 <- with(
        dat,
        S * A / pA
      )
      d1 <- with(
        dat,
        (n_all / n_rct) * w1 * Y
      )
      
      if (family == "gaussian") {
        r1 <- glm(Y ~ X, family = family, dat, subset = dat$A == 0 & dat$S == 1) %>%
          resid(type = "response") %>% var
        r0 <- glm(Y ~ X, family = family, dat, subset = dat$S == 0) %>%
          resid(type = "response") %>% var
        r <- min(r1 / r0, max_r)
      } else if (family == "binomial") {
        r <- 1
      }
      qhat <- compute_cw(dat$S, dat$X)
      w0init <- with(
        dat,
        qhat * (S * (1 - A) + (1 - S) * r) / (qhat * (1 - pA) + r)
      )
      w0 <- w0init / sum(w0init) * n_rct
      d0 <- with(
        dat,
        (n_all / n_rct) * w0 * Y
      )
      
      d <- d1 - d0
      tibble(
        est = mean(d),
        ess_sel = max(0, ESS(w0) - n_rc),
        id_sel = list(which(dat$S == 0))
      )
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow AIPW")) {
    est_fun <- function(dat) {
      rct_ec_aipw_acw(dat, family, outcome_model, max_r, small_n_adj) %>%
        mutate(id_sel = list(which(dat$S == 0)))
    }
    gamma_sel <- 0
  }
  
  if (identical(method, "Borrow ACW")) {
    est_fun <- function(dat) {
      rct_ec_aipw_acw(dat, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
        mutate(id_sel = list(which(dat$S == 0)))
    }
    gamma_sel <- 0
  }
  
  if (identical(method, c("Conformal Selective Borrow AIPW"))) { # proposed method
    est_fun <- function(dat) {
      x <- dat$X[dat$A == 0, , drop = FALSE]
      y <- dat$Y[dat$A == 0]
      s <- dat$S[dat$A == 0]
      p_cf <- conformal_p(
        x, y, s, family,
        cf, cf_score, cf_model, split_train, cv_fold, sig_level
      )

      bias_ec <- ifelse(p_cf >= gamma_sel, 0, 1)

      if (sum(bias_ec == 0) < 5) {
        rct_aipw(dat, family, outcome_model, small_n_adj) %>%
          mutate(
            ess_sel = 0,
            id_sel = list(NULL)
          )
      } else {
        bias <- rep(0, nrow(dat$X))
        bias[dat$S == 0] <- bias_ec
        dat_sel <- tibble(Y = dat$Y[bias == 0],
                          A = dat$A[bias == 0],
                          S = dat$S[bias == 0],
                          X = dat$X[bias == 0, , drop = FALSE])
        rct_ec_aipw_acw(dat_sel, family, outcome_model, max_r, small_n_adj) %>%
          mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
      }
    }
  }
  
  if (identical(method, c("Conformal Selective Borrow ACW"))) { # proposed method
    est_fun <- function(dat) {
      x <- dat$X[dat$A == 0, , drop = FALSE]
      y <- dat$Y[dat$A == 0]
      s <- dat$S[dat$A == 0]
      p_cf <- conformal_p(
        x, y, s, family,
        cf, cf_score, cf_model, split_train, cv_fold, sig_level
      )

      bias_ec <- ifelse(p_cf >= gamma_sel, 0, 1)
 
      if (sum(bias_ec == 0) < 5) {
        rct_aipw(dat, family, outcome_model, small_n_adj) %>%
          mutate(
            ess_sel = 0,
            id_sel = list(NULL)
          )
      } else {
        bias <- rep(0, nrow(dat))
        bias[dat$S == 0] <- bias_ec
        dat_sel <- tibble(Y = dat$Y[bias == 0],
                          A = dat$A[bias == 0],
                          S = dat$S[bias == 0],
                          X = dat$X[bias == 0, , drop = FALSE])
        rct_ec_aipw_acw(dat_sel, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
          mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
      }
    }
  }
  
  runtime <- system.time(
    out <- withr::with_seed(seeds_steps[1L], est_fun(dat_origin))
  )[3] %>% unname
  
  if (method %in% c("Borrow OM", "Borrow IPW", "Borrow staIPW", "Borrow CW", "No Borrow DiM")) {
    if (!is.null(n_boot)) {
      runtime_boot <- system.time(withr::with_seed(seeds_steps[2L], {
        if (parallel) {
          out_boot <- parallel::mclapply(1:n_boot, function(i) {
            dat_boot <- dat_origin %>%
              group_by(A, S) %>%
              slice_sample(prop = 1, replace = TRUE) %>%
              ungroup()
            tryCatch({
              est_fun(dat_boot)$est
            }, error = function(e) {
              NA
            })
          }, mc.cores = n_cores) %>%
            purrr::map_dbl(~.)
        } else {
          seed_boot <- sample.int(.Machine$integer.max, size = 1L)
          
          seeds <- withr::with_seed(seed_boot,
                                    sample.int(.Machine$integer.max, size = n_boot))
          # five estimands
          out_boot <- list()
          for (i in 1L:n_boot) {
            out_boot[[i]] <- withr::with_seed(
              seeds[i],
              {
                rct_a1 <- sample(which(dat_origin$A == 1L & dat_origin$S == 1L), replace = TRUE)
                rct_a0 <- sample(which(dat_origin$A == 0L & dat_origin$S == 1L), replace = TRUE)
                ec_a0 <- sample(which(dat_origin$S == 0L), replace = TRUE)
                
                dat_boot <- dat_origin %>% slice(c(rct_a1, rct_a0, ec_a0))
                
                tryCatch({
                  est_fun(dat_boot)$est  # Returns a vector of length 5
                }, error = function(e) {
                  rep(NA, 5)  # Ensure error handling returns a vector of length 5
                })
              })
          } 
          out_boot <-  do.call(rbind, out_boot)
        }})
      )[3] %>% unname
      out$se <- sd(out_boot, na.rm = TRUE)
      if (any(is.na(out_boot))) {
        warning(paste0("There are ", sum(is.na(out_boot)),
                       " NA in bootstrap for ", method))
      }
      res <- tibble(
        method,
        est = out$est,
        se = out$se,
        ci_l = est - qnorm(1 - sig_level / 2) * se,
        ci_u = est + qnorm(1 - sig_level / 2) * se,
        p_value = (1 - pnorm(abs(est / se))) * 2,
        n_sel = purrr::map_dbl(out$id_sel, length),
        ess_sel = out$ess_sel,
        runtime = runtime + runtime_boot
      )
    } else {
      res <- tibble(
        method,
        est = out$est,
        se = NA,
        ci_l = NA,
        ci_u = NA,
        p_value = NA,
        n_sel = purrr::map_dbl(out$id_sel, length),
        ess_sel = out$ess_sel,
        runtime = runtime
      )
    }
  } else {
    res <- tibble(
      method,
      est = out$est,
      se = out$se,
      ci_l = est - qnorm(1 - sig_level / 2) * se,
      ci_u = est + qnorm(1 - sig_level / 2) * se,
      p_value = (1 - pnorm(abs(est / se))) * 2,
      n_sel = purrr::map_dbl(out$id_sel, length),
      ess_sel = out$ess_sel,
      runtime
    )
  }
  
  if (!is.null(n_fisher)) {
    if (identical(method, "No Borrow DiM") & family == "binomial") {
      x1 <- dat_origin %>% filter(S == 1, A == 0, Y == 1) %>% nrow()
      n1 <- dat_origin %>% filter(S == 1, A == 0) %>% nrow()
      x2 <- dat_origin %>% filter(S == 1, A == 1, Y == 1) %>% nrow()
      n2 <- dat_origin %>% filter(S == 1, A == 1) %>% nrow()
      runtime_frt <- system.time(
        fit <- matrix(
          c(x2, x1, n2 - x2, n1 - x1), 2, 2,
          dimnames = list(c("t", "c"), c("Event", "No Event"))
        ) %>% fisher.test()
      )[3] %>% unname
      res_frt <- tibble(
        method = paste0(method, "+FRT"),
        est = NA,
        se = NA,
        ci_l = NA,
        ci_u = NA,
        p_value = fit$p.value,
        n_sel = NA,
        ess_sel = NA,
        runtime = runtime_frt
      )
    } else {
      runtime_frt <- system.time(withr::with_seed(seeds_steps[3L], {
        if (parallel) {
          cat(paste0("parallel computing enabled with ", n_cores,
                     " cores for ", method, "+FRT\n\n"))
          out_frt <- parallel::mclapply(1:n_fisher, function(i) {
            dat_rand <- dat_origin %>%
              mutate(A = {A[S == 1] <- sample(A[S == 1]); A})
            tryCatch({
              est_fun(dat_rand)
            }, error = function(e) {
              NULL
            })
          }, mc.cores = n_cores) %>%
            purrr::map_dfr(~.) %>%
            mutate(
              cond = floor(purrr::map_dbl(id_sel, length) / 10) == floor(res$n_sel / 10)
            )
        } else {
          seed_fisher <- sample.int(.Machine$integer.max, size = 1L)
          
          seeds <- withr::with_seed(seed_fisher,
                                    sample.int(.Machine$integer.max, size = n_fisher))
          
          out_frt <- list()
          for (i in seq_along(seeds)) {
            withr::with_seed(
              seeds[i], 
              {
                dat_rand <- dat_origin
                dat_rand$A[dat_rand$S == 1] <- sample(dat_origin$A[dat_rand$S == 1])
                out_frt[[i]] <- est_fun(dat_rand)
              })
          }
        }
      })
      )[3] %>% unname
      out_frt <- lapply(out_frt, "[[", "est") |> unlist()
      out_frt <- data.frame("est" = matrix(out_frt, ncol = 1))
      if (nrow(out_frt) < n_fisher) {
        warning(paste0("nrow(out_frt) is ", nrow(out_frt), " for ",
                       method, "+FRT"))
      }
      if (any(is.na(out_frt$est))) {
        warning(paste0("There are ", sum(is.na(out_frt$est)), " NA in ",
                       method, "+FRT"))
      }
      res_frt <- tibble(
        method = paste0(method, "+FRT"),
        est = NA,
        se = NA,
        ci_l = NA,
        ci_u = NA,
        p_value = mean(c(abs(out_frt$est) >= abs(out$est), 1), na.rm = T),
        n_sel = NA,
        ess_sel = NA,
        runtime = runtime_frt
      )
    }
    res <- rbind(res, res_frt)
  } else {
    out_frt <- NULL
  }

  dat_info <- tibble(
    n_rt = sum(dat_origin$A == 1 & dat_origin$S == 1),
    n_rc = sum(dat_origin$A == 0 & dat_origin$S == 1),
    n_rct = n_rt + n_rc,
    n_ec = sum(dat_origin$A == 0 & dat_origin$S == 0),
    id_ec = list(which(dat_origin$S == 0))
  )
  if (output_frt) {
    lst(res, id_sel = out$id_sel[[1]], dat_info, gamma_sel, out, out_frt)
  } else {
    lst(res, id_sel = out$id_sel[[1]], dat_info, gamma_sel, out)
  }
}

compute_ada_gamma_orig <- function(Y, A, S, X,
                              family = "gaussian",
                              gamma_grid = c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1),
                              measure = "mse_hat", n_rep_gamma = 100,
                              parallel = F,
                              n_cores = parallel::detectCores(logical = FALSE),
                              ...) {
  if (!parallel) {n_cores <- 1}
  res_grid <- parallel::mclapply(gamma_grid, function(g) {
    dat_rct <- tibble(Y, A, S, X) %>% filter(S == 1)
    dat_ec <- tibble(Y, A, S, X) %>% filter(S == 0)
    n_rt1 <- floor(0.5 * sum(dat_rct$A == 1))
    n_rc1 <- floor(0.5 * sum(dat_rct$A == 0))
    est_rep <- purrr::map(1:n_rep_gamma, ~ {
      fold1_id <- c(
        sample(which(dat_rct$A == 1), size = n_rt1),
        sample(which(dat_rct$A == 0), size = n_rc1)
      )
      dat1 <- bind_rows(dat_rct[fold1_id,], dat_ec)
      dat2 <- bind_rows(dat_rct[-fold1_id,], dat_ec)
      est_csb <- ec_borrow_orig(
        dat1$Y, dat1$A, dat1$S, dat1$X,
        "Conformal Selective Borrow AIPW", family, n_fisher = NULL,
        gamma_sel = g, ...
      )$res$est[1]
      est_nb <- ec_borrow(
        dat2$Y, dat2$A, dat2$S, dat2$X,
        "No Borrow AIPW", family, n_fisher = NULL
      )$res$est[1]
      lst(est_csb, est_nb)
    })
    var_hat <- purrr::map_dbl(est_rep, ~ {.$est_csb}) %>% var
    bias2_hat <- mean(purrr::map_dbl(est_rep, ~ {.$est_csb - .$est_nb}), na.rm = T)^2
    mse_hat <- var_hat + bias2_hat
    # output
    cat(paste0("For gamma_sel = ", g,
               ", MSE = ", mse_hat, "\n\n"))
    lst(mse_hat, var_hat, bias2_hat)
  }, mc.cores = n_cores)
  gamma_grid[which.min(purrr::map_dbl(res_grid, measure))]
}


n <- 1000L
data_rct <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 3, 10),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  models = list(outcome = Y~X1*X2 + A*X1 + A*X2,
                ps = A ~ 1,
                ss = ~ X1*X2,
                cf = ~ X1*X2))

n_ec <- 100L
data_ec <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n_ec, 2, 10),
               X1 = rnorm(n_ec),
               X2 = rnorm(n_ec, 3, 8),
               A = 0L)),
  models = list(outcome = Y~X1*X2 + A*X1 + A*X2,
                ps = A ~ 1,
                ss = ~ X1*X2,
                cf = ~ X1*X2))
