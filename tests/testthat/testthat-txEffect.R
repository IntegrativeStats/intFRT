n <- 1000L
data_rct <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  outcome.model = Y~X1*X2 + A*X1 + A*X2,
  ps.model = A ~ X1*X2)

data_rct$cfName <- c("X1", "X2", "X1:X2")
data_rct$mainName <- c("X1", "X2", "X1:X2")
data_rct$contName <- c("X1", "X2", "X1:X2")
data_rct$psName <- NULL
data_rct$response.name <- "Y"
data_rct$tx.name <- "A"
data_rct$qName <- c("X1", "X2", "X1:X2")


n_ec <- 100L
data_ec <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n_ec, 10, 1.4),
               X1 = rnorm(n_ec),
               X2 = rnorm(n_ec, 3, 8),
               A = 0L)),
  outcome.model = Y~X1*X2 + A*X1 + A*X2,
  ps.model = A ~ X1*X2)

data_ec$cfName <- c("X1", "X2", "X1:X2")
data_ec$mainName <- c("X1", "X2", "X1:X2")
data_ec$contName <- c("X1", "X2", "X1:X2")
data_ec$psName <- NULL
data_ec$qName <- c("X1", "X2", "X1:X2")
data_ec$response.name <- "Y"
data_ec$tx.name <- "A"

test_that("`.d1()` returns expected", {
  
  Y_hat <- withr::with_seed(2341, rnorm(n))
  pa <- rep(mean(data_rct$A == 1L), n+n_ec)
  
  expected <- c({n_ec + n} / n * {Y_hat + data_rct$A / pa[1:n] * {data_rct$Y - Y_hat}},
                rep(0.0, n_ec))
  
  expect_equal(.d1(data_rct, data_ec, pa, Y_hat), expected)
})

test_that("`.ess()` returns expected results", {
  w <- withr::with_seed(3421, rnorm(1000))
  expected <- drop(sum(w) * sum(w) / crossprod(w))
  expect_equal(.ess(w), expected)
  expect_equal(.ess(c(w, rep(NA, 10))), expected)
})

dat <- tibble(X = rbind(data_rct$X, data_ec$X),
           A = c(data_rct$A, data_ec$A),
           Y = c(data_rct$Y, data_ec$Y),
           S = c(rep(1L, n), rep(0L, n_ec)))

original <- function(dat, method, max_r, family, cf, cf_score, cf_model, 
                     split_train, cv_fold, sig_level, gamma_sel = 0.5, outcome_model) {
  
  Y <- dat$Y
  A <- dat$A
  X <- dat$X
  S <- dat$S
  
  if (identical(method, "Borrow IPW")) {
      n_rt <- dat %>% filter(A == 1, S == 1) %>% nrow
      n_rc <- dat %>% filter(A == 0, S == 1) %>% nrow
      n_rct <- dat %>% filter(S == 1) %>% nrow
      n_all <- dat %>% nrow
      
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
      
      return(list(d1 = d1, d0 = d0))
  }
  
  if (identical(method, "Borrow staIPW")) {
      n_rt <- dat %>% filter(A == 1, S == 1) %>% nrow
      n_rc <- dat %>% filter(A == 0, S == 1) %>% nrow
      n_rct <- dat %>% filter(S == 1) %>% nrow
      n_all <- dat %>% nrow
      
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
      
      return(list(d1 = d1, d0 = d0))
  }
  
  if (identical(method, "Borrow CW")) {
      n_rt <- dat %>% filter(A == 1, S == 1) %>% nrow
      n_rc <- dat %>% filter(A == 0, S == 1) %>% nrow
      n_rct <- dat %>% filter(S == 1) %>% nrow
      n_all <- dat %>% nrow
      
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
      
      return(list(d1 = d1, d0 = d0))
  }
}

test_that("`.d0()` matches original code - BorrowIPW", {
  
  class(data_rct) <- c(class(data_rct), "BorrowIPW")
  
  pa <- rep(mean(data_rct$A), n + n_ec)

  tst <- .d0(data.rct = data_rct, data.ec = data_ec, prob.a1 = pa, stable = FALSE, 
             Y.hat = rep(0.0, n + n_ec), outcome.type = "cont", max.r = 1,
             rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
             ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))))
  attr(tst, "ESS") <- NULL

  expect_equal(unname(original(dat, method = "Borrow IPW", family = "gaussian", max_r = 1)$d0),
               unname(tst))
  
})

test_that("`.d0()` matches original code - BorrowStableIPW", {
  
  class(data_rct) <- c(class(data_rct), "BorrowStableIPW")
  
  pa <- rep(mean(data_rct$A), n + n_ec)
  
  tst <- .d0(data.rct = data_rct, data.ec = data_ec, prob.a1 = pa, stable = TRUE, 
             Y.hat = rep(0.0, n + n_ec), outcome.type = "cont", max.r = 1,
             rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
             ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))))
  attr(tst, "ESS") <- NULL
  
  expect_equal(unname(original(dat, method = "Borrow staIPW", family = "gaussian", max_r = 1)$d0),
               unname(tst))
  
})