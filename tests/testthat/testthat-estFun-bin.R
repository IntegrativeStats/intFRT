data_rct$Y <- rbinom(length(data_rct$Y), 1, 0.4)
data_rct <- .processDataInput(data_rct, "Y", "A")
data_ec$Y <- rbinom(length(data_ec$Y), 1, 0.6)
data_ec <- .processDataInput(data_ec, "Y", "A")

test_that("estFun.NoBorrowDiM returns expected errors", {
  
  expect_error(estFun.NoBorrowDiM(),
               "`data.rct` must be a dataInput object")
  
  dt <- data_rct
  dt$A <- dt$A[-1L]
  
  expect_warning(out <- estFun.NoBorrowDiM(dt, outcome.type = "bin"),
                 "unable to perform t-test for NoBorrowDiM estimating function\n\t")

  expect_equal(out, list("tau.hat" = c("RD" = NA_real_,
                                       "RR" = NA_real_,
                                       "OR" = NA_real_),
                         "ess.sel" = 0L, "id.sel" = list()))
  
})

test_that("estFun.NoBorrowDiM returns expected results", {
  
  fit <- stats::t.test(data_rct$Y[data_rct$A == 0L], 
                       data_rct$Y[data_rct$A == 1L])
  expected <- list("tau.hat" = c("RD" = unname(fit$estimate[2L] - fit$estimate[1L]),
                                 "RR" = unname(fit$estimate[2L] / fit$estimate[1L]),
                                 "OR" = unname(fit$estimate[2L] / (1.0 - fit$estimate[2L]) / (fit$estimate[1L] / (1.0 - fit$estimate[1L])))),
                   "ess.sel" = 0L,
                   "id.sel" = list())
  
  expect_equal(estFun.NoBorrowDiM(data_rct, outcome.type = "bin"),
               expected)
})

test_that("estFun.NoBorrowDiM returns expected results", {
  
  dt <- data_rct

  fit <- stats::t.test(dt$Y[data_rct$A == 0L], 
                       dt$Y[data_rct$A == 1L])
  expected <- list("tau.hat" = c("RD" = unname(fit$estimate[2L] - fit$estimate[1L]),
                                 "RR" = unname(fit$estimate[2L] / fit$estimate[1L]),
                                 "OR" = unname(fit$estimate[2L] / (1.0 - fit$estimate[2L]) / (fit$estimate[1L] / (1.0 - fit$estimate[1L])))),
                   "ess.sel" = 0L,
                   "id.sel" = list())
  
  expect_equal(estFun.NoBorrowDiM(dt, outcome.type = "bin"),
               expected)
  
  original <- function(dat) {
    fit <- t.test(
      x = dat$Y[dat$A == 1L & dat$S == 1L],
      y = dat$Y[dat$A == 0L & dat$S == 1L]
    )
    
    mean_d1 <- fit$estimate[1] %>% unname
    mean_d0 <- fit$estimate[2] %>% unname
    d_rd <- mean_d1 - mean_d0
    d_rr <- mean_d1 / mean_d0
    d_or <- (mean_d1/(1-mean_d1)) / (mean_d0/(1-mean_d0))
    est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
    
    list(
      est = est,
      # borrow no EC
      ess_sel = 0,
      id_sel = list()
    )
  }
  
  org <- original(tibble(A = data_rct$A, Y = data_rct$Y, 
                         X = data_rct$X, S = rep(1.0, nrow(data_rct$X))))
  cur <- estFun.NoBorrowDiM(data_rct, outcome.type = "bin")
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel, cur$id.se)
  
})

rct_aipw_bin <- function(dat, family, outcome_model, small_n_adj) {
  n_rt <- sum(dat$A == 1L & dat$S == 1L)
  n_rct <- sum(dat$S)
  dat_rct <- tibble("A" = dat$A[dat$S == 1L],
                    "Y" = dat$Y[dat$S == 1L],
                    "X" = dat$X[dat$S == 1L,],
                    "S" = dat$S[dat$S == 1L])
  
  # outcome model
  m10 <- fit_outcome_model(dat_rct, family, outcome_model)
  m1 <- m10$m1
  m0 <- m10$m0

  pA <- n_rt / n_rct
  d1 <- with(
    dat_rct,
    m1 + A / pA * (Y - m1)
  )
  d0 <- with(
    dat_rct,
    m0 + (1 - A) / (1 - pA) * (Y - m0)
  )
  d_rd <- mean(d1) - mean(d0)
  d_rr <- mean(d1) / mean(d0)
  d_or <- (mean(d1)/(1-mean(d1))) / (mean(d0)/(1-mean(d0)))
  est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
  
  # d <- with(
  #   dat_rct,
  #   m1 + A / pA * (Y - m1) - m0 - (1 - A) / (1 - pA) * (Y - m0) # d1-d0, take mean then RR,OR,RD
  # )
  
  dd_rd <- d1 - d0 - d_rd
  dd_rr <- (d1 - d0*d_rr) / mean(d0)
  dd_or <- (1-mean(d0))/(mean(d0)) * ((d1 - mean(d1))/(1-mean(d1))^2 - (d0 - mean(d0))/(1-mean(d0))^2 * d_or)
  
  if (small_n_adj) {
    dof <- max(n_rct - ncol(dat$X) * 2, 1)
    
    se_rd <- sqrt(sum((dd_rd - mean(dd_rd))^2) / dof^2)
    se_rr <- sqrt(sum((dd_rr - mean(dd_rr))^2) / dof^2)
    se_or <- sqrt(sum((dd_or - mean(dd_or))^2) / dof^2)
    
  } else {
    se_rd <- sqrt(sum((dd_rd - mean(dd_rd))^2) / n_rct^2)
    se_rr <- sqrt(sum((dd_rr - mean(dd_rr))^2) / n_rct^2)
    se_or <- sqrt(sum((dd_or - mean(dd_or))^2) / n_rct^2)
  }
  se <- c("RD" = se_rd, "RR" = se_rr, "OR" = se_or)
  
  tibble(
    # est = mean(d),
    est = est,
    se = se
    # d = list(d0,d1),
    # d = list(d) # newly added in utils
  )
}
test_that("estFun.NoBorrowAIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  
  aip <- .aipw(data.rct = dt, data.ec = NULL, stable = FALSE, small.n.adj = TRUE, 
               ps.method = "glm",
               rct.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm"))),
               outcome.type = "bin")
  expected <- aip
  expected$ess.sel <- 0L
  expected$id.sel <- list()
  
  expect_equal(estFun.NoBorrowAIPW(dt, 
                                   ps.method = "glm",
                                   rct.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm"))),
                                   outcome.type = "bin",
                                   small.n.adj = TRUE),
               expected)
  
  original <- function(dat, outcome_model, family, small_n_adj) {
    rct_aipw_bin(dat, family, outcome_model, small_n_adj) %>%
      # borrow no EC
      mutate(
        ess_sel = 0,
        id_sel = list(NULL)
      )
  }
  
  org <- original(tibble(A = dt$A, Y = dt$Y, 
                         X = cbind(1, dt$X), S = rep(1.0, nrow(dt$X))),
                  outcome_model = "glm", family = "binomial", small_n_adj = TRUE)

  cur <- estFun.NoBorrowAIPW(dt, 
                             ps.method = "glm",
                             rct.trControl = append(caret::trainControl(method = "none"),
                                                    list("MoreArgs" = list(method = "glm",
                                                                           family = "binomial"))),
                             outcome.type = "bin",
                             small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$se, cur$sd.hat)
  expect_equal(0, cur$ess.sel)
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
               outcome.type = "bin")
  expected <- aip
  expected$ess.sel <- n_ec
  expected$id.sel <- seq_len(n_ec)
  
  expect_equal(estFun.BorrowNaive(dt, data_ec, 
                                  ps.method = "glm",
                                  rct.trControl = append(caret::trainControl(method = "none"),
                                                         list("MoreArgs" = list(method = "glm"))),
                                  outcome.type = "bin",
                                  small.n.adj = TRUE),
               expected)
  
  original <- function(dat, outcome_model, family, small_n_adj) {

    n_ec <- sum(dat$A == 0 & dat$S == 0)
    dat_naive <- dat
    dat_naive$S[] <- 1
    rct_aipw_bin(dat_naive, family, outcome_model, small_n_adj) %>%
      # borrow no EC
      mutate(
        ess_sel = n_ec,
        id_sel = list(which(dat$S == 0))
      )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  outcome_model = "glm", family = "binomial", small_n_adj = TRUE)

  cur <- estFun.BorrowNaive(dt, data_ec,
                            ps.method = "glm",
                            rct.trControl = append(caret::trainControl(method = "none"),
                                                   list("MoreArgs" = list(method = "glm",
                                                                          family = "binomial"))),
                            outcome.type = "bin",
                            small.n.adj = TRUE)

  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$se, cur$sd.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
})

test_that("estFun.BorrowOM returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowOM")
  
  original <- function(dat, outcome_model, family, small_n_adj) {
    n_ec <- sum(dat$A == 0 & dat$S == 0)
    
    m10 <- fit_outcome_model(dat, family, outcome_model)
    m1 <- m10$m1[dat$S == 1]
    m0 <- m10$m0[dat$S == 1]

    d_rd <- mean(m1) - mean(m0)
    d_rr <- mean(m1) / mean(m0)
    d_or <- (mean(m1)/(1-mean(m1))) / (mean(m0)/(1-mean(m0)))
    est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
    tibble(
      est = est,
      # borrow all ECs
      ess_sel = n_ec,
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  outcome_model = "glm", family = "binomial", small_n_adj = TRUE)

  cur <- estFun.BorrowOM(dt, data_ec,
                         ps.method = "glm",
                         rct.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm",
                                                                       family = "binomial"))),
                         outcome.type = "bin")
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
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
    d_rd <- mean(d1) - mean(d0)
    d_rr <- mean(d1) / mean(d0)
    d_or <- (mean(d1)/(1-mean(d1))) / (mean(d0)/(1-mean(d0)))
    est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
    # output
    tibble(
      est = est,
      # borrow all ECs
      ess_sel = max(0, ESS(w0) - n_rc),
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1)
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowIPW(dt, data_ec,
                          ps.method = "glm",
                          rct.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm",
                                                                        family = "binomial"))),
                          ec.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm",
                                                                       family = "binomial"))),
                          outcome.type = "bin",
                          max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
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
    d_rd <- mean(d1) - mean(d0)
    d_rr <- mean(d1) / mean(d0)
    d_or <- (mean(d1)/(1-mean(d1))) / (mean(d0)/(1-mean(d0)))
    est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
    # output
    tibble(
      est = est,
      # borrow all ECs
      ess_sel = max(0, ESS(w0) - n_rc),
      id_sel = list(which(dat$S == 0))
    )
  }
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1)
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowStableIPW(dt, data_ec,
                                ps.method = "glm",
                                rct.trControl = append(caret::trainControl(method = "none"),
                                                       list("MoreArgs" = list(method = "glm",
                                                                              family = "binomial"))),
                                ec.trControl = append(caret::trainControl(method = "none"),
                                                      list("MoreArgs" = list(method = "glm",
                                                                             family = "binomial"))),
                                outcome.type = "bin",
                                max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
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
    d_rd <- mean(d1) - mean(d0)
    d_rr <- mean(d1) / mean(d0)
    d_or <- (mean(d1)/(1-mean(d1))) / (mean(d0)/(1-mean(d0)))
    est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
    # output
    tibble(
      est = est,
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
                  family = "binomial", small_n_adj = TRUE, max_r = 1)
  
  cur <- estFun.BorrowCW(dt, data_ec,
                         ps.method = "glm",
                         rct.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list(method = "glm",
                                                                       family = "binomial"))),
                         ec.trControl = append(caret::trainControl(method = "none"),
                                               list("MoreArgs" = list(method = "glm",
                                                                      family = "binomial"))),
                         outcome.type = "bin",
                         max.r = 1)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
})

rct_ec_aipw_acw_bin <- function(dat, family, outcome_model, max_r, small_n_adj, cw = FALSE) {
  n_rt <- sum(dat$A == 1 & dat$S == 1)
  n_rc <- sum(dat$A == 0 & dat$S == 1)
  n_rct <- sum(dat$S == 1)
  n_all <- nrow(dat$X)
  
  # outcome model
  m10 <- fit_outcome_model(dat, family, outcome_model)
  m1 <- m10$m1
  m0 <- m10$m0
  
  # treatment group
  # use true propensity score
  pA <- n_rt / n_rct
  w1 <- with(
    dat,
    S * A / pA
  )
  d1 <- with(
    dat,
    (n_all / n_rct) * (S * m1 +  w1 * (Y - m1))
  )
  
  # control group
  # compute r
  if (family == "gaussian") {
    r1 <- glm(Y ~ X, family = family, dat %>% filter(A == 0, S == 1)) %>%
      resid(type = "response") %>% var
    r0 <- glm(Y ~ X, family = family, dat %>% filter(S == 0)) %>%
      resid(type = "response") %>% var
    r <- min(r1 / r0, max_r)
  } else if (family == "binomial") {
    # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
    r <- 1
  }
  # compute qhat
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
  
  # compute est
  d_rd <- mean(d1) - mean(d0)
  d_rr <- mean(d1) / mean(d0)
  d_or <- (mean(d1)/(1-mean(d1))) / (mean(d0)/(1-mean(d0)))
  est <- c("RD" = d_rd, "RR" = d_rr, "OR" = d_or)
  
  # compute se
  dd_rd <- d1 - d0 - dat$S/(n_rct/n_all)*d_rd
  dd_rr <- (d1 - d0*d_rr) / mean(d0)
  dd_or <- (1-mean(d0))/(mean(d0)) * ((d1 - dat$S/(n_rct/n_all)*mean(d1))/(1-mean(d1))^2 - (d0 - dat$S/(n_rct/n_all)*mean(d0))/(1-mean(d0))^2 * d_or)
  
  if (small_n_adj) {
    dof <- max(n_all - ncol(dat$X) * 3, 1)
    
    se_rd <- sqrt(sum((dd_rd - mean(dd_rd))^2) / dof^2)
    se_rr <- sqrt(sum((dd_rr - mean(dd_rr))^2) / dof^2)
    se_or <- sqrt(sum((dd_or - mean(dd_or))^2) / dof^2)
    
  } else {
    se_rd <- sqrt(sum((dd_rd - mean(dd_rd))^2) / n_all^2)
    se_rr <- sqrt(sum((dd_rr - mean(dd_rr))^2) / n_all^2)
    se_or <- sqrt(sum((dd_or - mean(dd_or))^2) / n_all^2)
  }
  se <- c("RD" = se_rd, "RR" = se_rr, "OR" = se_or)

  # output
  # tibble(est, se, ess_sel = max(0, ESS(w0) - n_rc))
  tibble(est,
         se,
         ess_sel = max(0, ESS(w0) - n_rc)
         # d = list(d0, d1)
         ) # newly added
}
test_that("estFun.BorrowAIPW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowAIPW")
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model) {
 
    rct_ec_aipw_acw_bin(dat, family, outcome_model, max_r, small_n_adj) %>%
      # borrow all ECs
      mutate(id_sel = list(which(dat$S == 0)))
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(1, dt$X), cbind(1, data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm")
  
  cur <- estFun.BorrowAIPW(dt, data_ec,
                           ps.method = "glm",
                           rct.trControl = append(caret::trainControl(method = "none"),
                                                  list("MoreArgs" = list(method = "glm",
                                                                         family = "binomial"))),
                           ec.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm",
                                                                        family = "binomial"))),
                           outcome.type = "bin",
                           max.r = 1,
                           small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
})


test_that("estFun.BorrowACW returns expected results", {
  
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  class(dt) <- c(class(dt), "BorrowACW")
  
  original <- function(dat, small_n_adj, family, max_r, outcome_model) {
    
    rct_ec_aipw_acw_bin(dat, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
      # borrow all ECs
      mutate(id_sel = list(which(dat$S == 0)))
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(dt$X), cbind(data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm")
  
  cur <- estFun.BorrowACW(dt, data_ec,
                           ps.method = "glm",
                           rct.trControl = append(caret::trainControl(method = "none"),
                                                  list("MoreArgs" = list(method = "glm",
                                                                         family = "binomial"))),
                           ec.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list(method = "glm",
                                                                        family = "binomial"))),
                           outcome.type = "bin",
                           max.r = 1,
                           small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))

  cur <- estFun(dt, data_ec,
                ps.method = "glm",
                rct.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "binomial"))),
                ec.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm",
                                                             family = "binomial"))),
                outcome.type = "bin",
                max.r = 1,
                small.n.adj = TRUE)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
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
      rct_aipw_bin(dat, family, outcome_model, small_n_adj) %>%
        mutate(
          ess_sel = 0,
          id_sel = list()
        )
    } else {
      # if n_sel >= 5, borrow them
      bias <- rep(0, nrow(dat))
      bias[dat$S == 0] <- bias_ec
      dat_sel <- tibble(Y = dat$Y[bias == 0],
                        A = dat$A[bias == 0],
                        S = dat$S[bias == 0],
                        X = dat$X[bias == 0,, drop = FALSE])
      rct_ec_aipw_acw_bin(dat_sel, family, outcome_model, max_r, small_n_adj) %>%
        mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
    }
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = rbind(cbind(dt$X), cbind(data_ec$X)), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm", cf = "full", cf_score = "AR", cf_model = "glm",
                  gamma_sel = 0.5)
  
  class(dt) <- c(class(dt), "full")
  
  cur <- estFun.ConformalBorrowAIPW(dt, data_ec,
                                    ps.method = "glm",
                                    rct.trControl = append(caret::trainControl(method = "none"),
                                                           list("MoreArgs" = list(method = "glm",
                                                                                  family = "binomial"))),
                                    ec.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm",
                                                                                 family = "binomial"))),
                                    outcome.type = "bin",
                                    max.r = 1,
                                    small.n.adj = TRUE,
                                    cf.control = list(type = "full", score = "AR", "method" = "glm", family = "binomial", n.min = 3L),
                                    gamma.sel = 0.5)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
  cur <- estFun(dt, data_ec,
                ps.method = "glm",
                rct.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "binomial"))),
                ec.trControl = append(caret::trainControl(method = "none"),
                                      list("MoreArgs" = list(method = "glm",
                                                             family = "binomial"))),
                outcome.type = "bin",
                max.r = 1,
                small.n.adj = TRUE,
                cf.control = list(type = "full", score = "AR", "method" = "glm", n.min = 3L),
                gamma.sel = 0.5)
  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
  
  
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
      rct_aipw_bin(dat, family, outcome_model, small_n_adj) %>%
        mutate(
          ess_sel = 0,
          id_sel = list()
        )
    } else {
      # if n_sel >= 5, borrow them
      bias <- rep(0, nrow(dat))
      bias[dat$S == 0] <- bias_ec
      dat_sel <- tibble(Y = dat$Y[bias == 0],
                        A = dat$A[bias == 0],
                        S = dat$S[bias == 0],
                        X = dat$X[bias == 0,, drop = FALSE])
      rct_ec_aipw_acw_bin(dat_sel, family, outcome_model, max_r, small_n_adj, cw = TRUE) %>%
        mutate(id_sel = list(which(dat$S == 0 & bias == 0)))
    }
  }
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  org <- original(tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(dt$X), cbind(data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "binomial", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm", cf = "full", cf_score = "AR", cf_model = "glm",
                  gamma_sel = 0.5)
  
  cur <- estFun.ConformalBorrowACW(dt, data_ec,
                                    ps.method = "glm",
                                    rct.trControl = append(caret::trainControl(method = "none"),
                                                           list("MoreArgs" = list(method = "glm",
                                                                                  family = "binomial"))),
                                    ec.trControl = append(caret::trainControl(method = "none"),
                                                          list("MoreArgs" = list(method = "glm",
                                                                                 family = "binomial"))),
                                    outcome.type = "bin",
                                    max.r = 1,
                                    small.n.adj = TRUE,
                                    cf.control = list(type = "full", score = "AR", method = "glm", n.min = 3L),
                                    gamma.sel = 0.5)

  cur2 <- estFun(dt, data_ec,
                 ps.method = "glm",
                 rct.trControl = append(caret::trainControl(method = "none"),
                                        list("MoreArgs" = list(method = "glm",
                                                               family = "binomial"))),
                 ec.trControl = append(caret::trainControl(method = "none"),
                                       list("MoreArgs" = list(method = "glm",
                                                              family = "binomial"))),
                 outcome.type = "bin",
                 max.r = 1,
                 small.n.adj = TRUE,
                 cf.control = list(type = "full", score = "AR", "method" = "glm", n.min = 3L),
                 gamma.sel = 0.5)
  
  expect_equal(cur, cur2)  
  expect_equal(org$est, cur$tau.hat)
  expect_equal(org$ess_sel[1L], cur$ess.sel)
  expect_equal(org$id_sel[1L], list(cur$id.se + n))
  
})