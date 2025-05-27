data_rct <- .processDataInput(data_rct, "Y", "A")
data_ec <- .processDataInput(data_ec, "Y", "A")

test_that("estFun.NoBorrowDiM returns expected errors", {
  
  expect_error(estFun.NoBorrowDiM(),
               "`data.rct` must be a dataInput object")
  
  dt <- data_rct
  dt$A <- dt$A[-1L]
  
  expect_warning(out <- estFun.NoBorrowDiM(dt, outcome.type = "cont"),
                 "unable to perform t-test for NoBorrowDiM estimating function\n\t")

  expect_equal(out, list("tau.hat" = NA_real_, "sd.hat" = NA_real_, 
                         "ci" = c(NA_real_, NA_real_), 
                         "p.value" = NA_real_, 
                         "ess.sel" = 0L, "id.sel" = list()))
  
})

test_that("estFun.NoBorrowDiM returns expected results", {
  
  fit <- stats::t.test(data_rct$Y[data_rct$A == 0L], 
                       data_rct$Y[data_rct$A == 1L])
  expected <- list("tau.hat" = unname(fit$estimate[2L] - fit$estimate[1L]),
                   "sd.hat" = fit$stderr,
                   "ci" = c(-fit$conf.int[2L], -fit$conf.int[1L]),
                   "p.value" = fit$p.value,
                   "ess.sel" = 0L,
                   "id.sel" = list())
  expect_equal(estFun.NoBorrowDiM(data_rct, outcome.type = "cont"),
               expected)
})

test_that("estFun.NoBorrowDiM returns expected results", {
  
  dt <- data_rct

  fit <- stats::t.test(dt$Y[data_rct$A == 0L], 
                       dt$Y[data_rct$A == 1L])
  expected <- list("tau.hat" = unname(fit$estimate[2L] - fit$estimate[1L]),
                   "sd.hat" = fit$stderr,
                   "ci" = c(-fit$conf.int[2L], -fit$conf.int[1L]),
                   "p.value" = fit$p.value,
                   "ess.sel" = 0L,
                   "id.sel" = list())
  expect_equal(estFun.NoBorrowDiM(dt, outcome.type = "cont"),
               expected)
  
  original <- function(dat) {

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
  
  org <- original(tibble(A = data_rct$A, Y = data_rct$Y, 
                         X = cbind(1.0, data_rct$X), S = rep(1.0, nrow(data_rct$X))))
  cur <- estFun.NoBorrowDiM(data_rct, outcome.type = "cont")

  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$se, cur$sd.hat)
  expect_equal(c(org$ci_l, org$ci_u), as.numeric(cur$ci))
  expect_equal(org$p_value, cur$p.value)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(list(), cur$id.sel)
  
})


test_that("estFun.NoBorrowAIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  
  aip <- .aipw(data.rct = dt, data.ec = NULL, stable = FALSE, small.n.adj = TRUE, 
               ps.method = "glm",
               rct.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm"))),
               outcome.type = "cont")
  expected <- aip
  expected$ess.sel <- 0L
  expected$id.sel <- list()
  
  expect_equal(estFun.NoBorrowAIPW(dt, 
                                   ps.method = "glm",
                                   rct.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm"))),
                                   outcome.type = "cont",
                                   small.n.adj = TRUE),
               expected)
  
  original <- function(dat, outcome_model, family, small_n_adj) {
    rct_aipw(dat, family, outcome_model, small_n_adj) %>%
      # borrow no EC
      mutate(
        ess_sel = 0,
        id_sel = list(NULL)
      )
  }
  
  org <- original(tibble(A = dt$A, Y = dt$Y, 
                         X = cbind(1, dt$X), S = rep(1.0, nrow(dt$X))),
                  outcome_model = "glm", family = "gaussian", small_n_adj = TRUE)

  cur <- estFun.NoBorrowAIPW(dt, 
                             ps.method = "glm",
                             rct.trControl = append(caret::trainControl(method = "none"),
                                                    list("MoreArgs" = list(method = "glm"))),
                             outcome.type = "cont",
                             small.n.adj = TRUE)
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$se, cur$sd.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(list(), cur$id.se)
  
})

test_that("estFun.BorrowNaive returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  
  aip <- .aipw(data.rct = .combine(dt, data_ec), data.ec = NULL, stable = FALSE, small.n.adj = TRUE, 
               ps.method = "glm",
               rct.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm"))),
               outcome.type = "cont")
  expected <- aip
  expected$ess.sel <- n_ec
  expected$id.sel <- seq_len(n_ec)
  
  expect_equal(estFun.BorrowNaive(dt, data_ec, 
                                  ps.method = "glm",
                                  rct.trControl = append(caret::trainControl(method = "none"),
                                                         list("MoreArgs" = list(method = "glm"))),
                                  outcome.type = "cont",
                                  small.n.adj = TRUE),
               expected)
  
  original <- function(dat, outcome_model, family, small_n_adj) {

    n_ec <- sum(dat$A == 0 & dat$S == 0)
    dat_naive <- dat
    dat_naive$S[] <- 1
    rct_aipw(dat_naive, family, outcome_model, small_n_adj) %>%
      # borrow no EC
      mutate(
        ess_sel = n_ec,
        id_sel = list(which(dat$S == 0))
      )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  outcome_model = "glm", family = "gaussian", small_n_adj = TRUE)

  cur <- estFun.BorrowNaive(dt, data_ec,
                            ps.method = "glm",
                            rct.trControl = append(caret::trainControl(method = "none"),
                                                   list("MoreArgs" = list(method = "glm"))),
                            outcome.type = "cont",
                            small.n.adj = TRUE)

  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$se, cur$sd.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})

test_that("estFun.BorrowOM returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowOM")
  
  original <- function(dat, outcome_model, family, small_n_adj) {
    n_ec <- sum(dat$A == 0 & dat$S == 0)
    
    m10 <- fit_outcome_model(dat, family, outcome_model)
    m1 <- m10$m1
    m0 <- m10$m0
    d <- {m1 - m0}[dat$S == 1]
    tibble(
      est = mean(d),
      # borrow all ECs
      ess_sel = n_ec,
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  outcome_model = "glm", family = "gaussian", small_n_adj = TRUE)

  cur <- estFun.BorrowOM(dt, data_ec,
                         ps.method = "glm",
                         rct.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm"))),
                         outcome.type = "cont")
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})

test_that("estFun.BorrowIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowIPW")
  
  original <- function(dat, small_n_adj, family, max_r) {
    n_rt <- sum(dat$A == 1 & dat$S == 1)
    n_rc <- sum(dat$A == 0 & dat$S == 1)
    n_rct <- sum(dat$S == 1)
    n_all <- nrow(dat$X)
    
    # treatment group
    # use true propensity score
    pA <- n_rt / n_rct
    w1 <- with(
      dat,
      S * A / pA
    )
    d1 <- with(
      dat,
      (n_all / n_rct) * w1 * Y
    )
    
    # control group
    # compute r
    if (family == "gaussian") {
      r1 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 0 & dat$S == 1)) %>%
        resid(type = "response") %>% var
      r0 <- glm(Y ~ X, family = family, dat, subset = (dat$S == 0)) %>%
        resid(type = "response") %>% var
      r <- min(r1 / r0, max_r)
    } else if (family == "binomial") {
      # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
      r <- 1
    }
    # compute qhat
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
    
    # compute est
    d <- d1 - d0
    # output
    tibble(
      est = mean(d),
      # borrow all ECs
      ess_sel = max(0, ESS(w0) - n_rc),
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1)
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowIPW(dt, data_ec,
                          ps.method = "glm",
                          rct.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm"))),
                          ec.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm"))),
                          outcome.type = "cont",
                          max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})

test_that("estFun.BorrowStableIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowStableIPW")
  
  original <- function(dat, small_n_adj, family, max_r) {
    n_rt <- sum(dat$A == 1 & dat$S == 1)
    n_rc <- sum(dat$A == 0 & dat$S == 1)
    n_rct <- sum(dat$S == 1)
    n_all <- nrow(dat$X)
    
    # treatment group
    # use true propensity score
    pA <- n_rt / n_rct
    w1 <- with(
      dat,
      S * A / pA
    )
    d1 <- with(
      dat,
      (n_all / n_rct) * w1 * Y
    )
    
    # control group
    # compute r
    if (family == "gaussian") {
      r1 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 0 & dat$S == 1)) %>%
        resid(type = "response") %>% var
      r0 <- glm(Y ~ X, family = family, dat, subset = (dat$S == 0)) %>%
        resid(type = "response") %>% var
      r <- min(r1 / r0, max_r)
    } else if (family == "binomial") {
      # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
      r <- 1
    }
    # compute qhat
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
    
    # compute est
    d <- d1 - d0
    # output
    tibble(
      est = mean(d),
      # borrow all ECs
      ess_sel = max(0, ESS(w0) - n_rc),
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1)
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowStableIPW(dt, data_ec,
                                ps.method = "glm",
                                rct.trControl = append(caret::trainControl(method = "none"),
                                                       list("MoreArgs" = list(method = "glm"))),
                                ec.trControl = append(caret::trainControl(method = "none"),
                                                      list("MoreArgs" = list(method = "glm"))),
                                outcome.type = "cont",
                                max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})

test_that("estFun.BorrowCW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowCW")
  
  original <- function(dat, small_n_adj, family, max_r) {
    
    n_rt <- sum(dat$A == 1 & dat$S == 1)
    n_rc <- sum(dat$A == 0 & dat$S == 1)
    n_rct <- sum(dat$S == 1)
    n_all <- nrow(dat$X)
    
    # treatment group
    # use true propensity score
    pA <- n_rt / n_rct
    w1 <- with(
      dat,
      S * A / pA
    )
    d1 <- with(
      dat,
      (n_all / n_rct) * w1 * Y
    )
    
    # control group
    # compute r
    if (family == "gaussian") {
      r1 <- glm(Y ~ X, family = family, dat, subset = (dat$A == 0 & dat$S == 1)) %>%
        resid(type = "response") %>% var
      r0 <- glm(Y ~ X, family = family, dat, subset = (dat$S == 0)) %>%
        resid(type = "response") %>% var
      r <- min(r1 / r0, max_r)
    } else if (family == "binomial") {
      # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
      r <- 1
    }
    # compute qhat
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
    
    # compute est
    d <- d1 - d0
    # output
    tibble(
      est = mean(d),
      # borrow all ECs
      ess_sel = max(0, ESS(w0) - n_rc),
      id_sel = list(which(dat$S == 0))
    )
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(dt$X, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1)
  
  cur <- estFun.BorrowCW(dt, data_ec,
                         ps.method = "glm",
                         rct.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm"))),
                         ec.trControl = append(caret::trainControl(method = "none"),
                                               list("MoreArgs" = list(method = "glm"))),
                         outcome.type = "cont",
                         max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})

test_that("estFun.BorrowAIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowAIPW")
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model) {
 
    rct_ec_aipw_acw(dat, family, outcome_model, max_r, small_n_adj) %>%
      # borrow all ECs
      mutate(id_sel = list(which(dat$S == 0)))
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(1, dt$X), cbind(1, data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm")
  
  cur <- estFun.BorrowAIPW(dt, data_ec,
                           ps.method = "glm",
                           rct.trControl = append(caret::trainControl(method = "none"),
                                                  list("MoreArgs" = list(method = "glm"))),
                           ec.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm"))),
                           outcome.type = "cont",
                           max.r = 1,
                           small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})


test_that("estFun.BorrowACW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowACW")
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model) {
    
    rct_ec_aipw_acw(dat, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
      # borrow all ECs
      mutate(id_sel = list(which(dat$S == 0)))
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(dt$X), cbind(data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm")
  
  cur <- estFun.BorrowACW(dt, data_ec,
                           ps.method = "glm",
                           rct.trControl = append(caret::trainControl(method = "none"),
                                                  list("MoreArgs" = list(method = "glm"))),
                           ec.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm"))),
                           outcome.type = "cont",
                           max.r = 1,
                           small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))

  cur <- estFun(dt, data_ec,
                ps.method = "glm",
                rct.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "gaussian"))),
                ec.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm",
                                                             family = "gaussian"))),
                outcome.type = "cont",
                max.r = 1,
                small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})


test_that("estFun.ConformalBorrowAIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "ConformalBorrowAIPW")
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model, 
                       cf, cf_score, cf_model,
                       split_train = NULL, cv_fold = NULL, sig_level = 0.05,
                       gamma_sel = 0.5) {

    x <- dat$X[dat$A == 0, , drop = FALSE]
    y <- dat$Y[dat$A == 0]
    s <- dat$S[dat$A == 0]
    p_cf <- conformal_p(
      x, y, s, family,
      cf, cf_score, cf_model, split_train, cv_fold, sig_level
    )
    # biased or unbiased
    bias_ec <- ifelse(p_cf >= gamma_sel, 0, 1)
    # estimation
    if (sum(bias_ec == 0) < 5) {
      # if n_sel < 5, do not borrow anyone
      rct_aipw(dat, family, outcome_model, small_n_adj) %>%
        mutate(
          ess_sel = 0,
          id_sel = list(NULL)
        )
    } else {
      # if n_sel >= 5, borrow them
      bias <- rep(0, nrow(dat))
      bias[dat$S == 0] <- bias_ec
      dat_sel <- tibble(Y = dat$Y[bias == 0],
                        A = dat$A[bias == 0],
                        S = dat$S[bias == 0],
                        X = dat$X[bias == 0,, drop = FALSE])
      rct_ec_aipw_acw(dat_sel, family, outcome_model, max_r, small_n_adj) %>%
        mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
    }
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(dt$X), cbind(data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm", cf = "full", cf_score = "AR", cf_model = "glm",
                  gamma_sel = 0.5)
  
  class(dt) <- c(class(dt), "full")
  
  cur <- estFun.ConformalBorrowAIPW(dt, data_ec,
                                    ps.method = "glm",
                                    rct.trControl = append(caret::trainControl(method = "none"),
                                                           list("MoreArgs" = list(method = "glm",
                                                                                  family = "gaussian"))),
                                    ec.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm",
                                                                                 family = "gaussian"))),
                                    outcome.type = "cont",
                                    max.r = 1,
                                    small.n.adj = TRUE,
                                    cf.control = list(type = "full", score = "AR", "method" = "glm"),
                                    gamma.sel = 0.5)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
  cur <- estFun(dt, data_ec,
                ps.method = "glm",
                rct.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "gaussian"))),
                ec.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm",
                                                             family = "gaussian"))),
                outcome.type = "cont",
                max.r = 1,
                small.n.adj = TRUE,
                cf.control = list(type = "full", score = "AR", "method" = "glm"),
                gamma.sel = 0.5)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
  
  
})


test_that("estFun.ConformalBorrowACW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c("ConformalBorrowACW", class(dt))
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model, 
                       cf, cf_score, cf_model,
                       split_train = NULL, cv_fold = NULL, sig_level = 0.05,
                       gamma_sel = 0.5) {
    
    x <- dat$X[dat$A == 0, , drop = FALSE]
    y <- dat$Y[dat$A == 0]
    s <- dat$S[dat$A == 0]
    p_cf <- conformal_p(
      x, y, s, family,
      cf, cf_score, cf_model, split_train, cv_fold, sig_level
    )
    # biased or unbiased
    bias_ec <- ifelse(p_cf >= gamma_sel, 0, 1)
    # estimation
    if (sum(bias_ec == 0) < 5) {
      # if n_sel < 5, do not borrow anyone
      rct_aipw(dat, family, outcome_model, small_n_adj) %>%
        mutate(
          ess_sel = 0,
          id_sel = list(NULL)
        )
    } else {
      # if n_sel >= 5, borrow them
      bias <- rep(0, nrow(dat))
      bias[dat$S == 0] <- bias_ec
      dat_sel <- tibble(Y = dat$Y[bias == 0],
                        A = dat$A[bias == 0],
                        S = dat$S[bias == 0],
                        X = dat$X[bias == 0,, drop = FALSE])
      rct_ec_aipw_acw(dat_sel, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
        mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
    }
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(dt$X), cbind(data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm", cf = "full", cf_score = "AR", cf_model = "glm",
                  gamma_sel = 0.5)
  
  cur <- estFun.ConformalBorrowACW(dt, data_ec,
                                    ps.method = "glm",
                                    rct.trControl = append(caret::trainControl(method = "none"),
                                                           list("MoreArgs" = list(method = "glm",
                                                                                  family = "gaussian"))),
                                    ec.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm",
                                                                                 family = "gaussian"))),
                                    outcome.type = "cont",
                                    max.r = 1,
                                    small.n.adj = TRUE,
                                    cf.control = list(type = "full", score = "AR", method = "glm"),
                                    gamma.sel = 0.5)

  cur2 <- estFun(dt, data_ec,
                 ps.method = "glm",
                 rct.trControl = append(caret::trainControl(method = "none"),
                                        list("MoreArgs" = list(method = "glm",
                                                               family = "gaussian"))),
                 ec.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "gaussian"))),
                 outcome.type = "cont",
                 max.r = 1,
                 small.n.adj = TRUE,
                 cf.control = list(type = "full", score = "AR", "method" = "glm"),
                 gamma.sel = 0.5)
  
  expect_equal(cur, cur2)  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel, cur$ess.sel)
  expect_equal(org$id_sel, list(cur$id.se + n))
  
})