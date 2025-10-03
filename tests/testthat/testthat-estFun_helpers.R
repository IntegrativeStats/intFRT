n <- 1000L
data_rct <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n, 10, 1.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  models = list(outcome = Y~X1*X2 + A*X1*X2,
                ps = A ~ 1,
                ss = ~ X1*X2,
                cf = ~X1*X2))
data_rct$outcome.type <- "cont"

n_ec <- 100L
data_ec <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rnorm(n_ec, 10, 1.4),
               X1 = rnorm(n_ec),
               X2 = rnorm(n_ec, 3, 8),
               A = 0L)),
  models = list(outcome = Y~X1*X2 + A*X1*X2,
                ps = A ~ 1,
                ss = ~ X1*X2,
                cf = ~X1*X2))
data_ec$outcome.type <- "cont"
ss.regressor <- Regressor("glm", list(family = "binomial"))
ps.regressor <- Regressor("glm", list(family = "binomial"))
cf.regressor <- Regressor("glm")
outcome.regressor <- Regressor("glm")


test_that("`.ipw()` returns expected results", {
  
  class(data_rct) <- c(class(data_rct), "BorrowIPW")
  
  prob_a1 <- rep(mean(data_rct$A), n + n_ec)
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = rep(0.0, n))
  
  d0 <- .d0(data.rct = data_rct, data.ec = data_ec, prob.a1 = prob_a1, stable = FALSE, 
            Y.hat = rep(0.0, n + n_ec), outcome.type = "cont", max.r = 1,
            ss.regressor = ss.regressor,
            ps.regressor = ps.regressor,
            cf.regressor = cf.regressor,
            outcome.regressor = outcome.regressor)
  
  expected <- list("tau.hat" = mean(d1 - d0),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)),
                   "id.sel" = seq_len(n_ec))
  
  expect_equal(.ipw(data.rct = data_rct, data.ec = data_ec,
                    stable = FALSE, max.r = 1.0,
                    ss.regressor = ss.regressor,
                    ps.regressor = ps.regressor,
                    cf.regressor = cf.regressor,
                    outcome.regressor = outcome.regressor),
               expected)
  
})

test_that("`.ipw()` returns expected results 2", {
  class(data_rct) <- c(class(data_rct), "BorrowIPW")

  prob_a1 <- rep(mean(data_rct$A), n + n_ec)
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = rep(0.0, n))
  
  d0 <- .d0(data.rct = data_rct, data.ec = data_ec, prob.a1 = prob_a1, stable = TRUE, 
            Y.hat = rep(0.0, n + n_ec), max.r = 1,
            ss.regressor = ss.regressor,
            ps.regressor = ps.regressor,
            cf.regressor = cf.regressor,
            outcome.regressor = outcome.regressor)
  
  expected <- list("tau.hat" = mean(d1 - d0),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)),
                   "id.sel" = seq_len(n_ec))
  
  expect_equal(.ipw(data.rct = data_rct, data.ec = data_ec,
                    stable = TRUE, max.r = 1.0,
                    ss.regressor = ss.regressor,
                    ps.regressor = ps.regressor,
                    cf.regressor = cf.regressor,
                    outcome.regressor = outcome.regressor),
               expected)
  
})

test_that("`.aipw()` returns expected results 2", {

  class(data_rct) <- c("BorrowAIPW", class(data_rct))

  data_ec <- data_rct
  data_ec$data <- data.frame(matrix(NA_real_, nrow = 0L, ncol = ncol(data_rct$data),
                                    dimnames = list(NULL, colnames(data_rct$data))))
  data_ec$Y <- numeric(0L)
  data_ec$A <- integer(0L)
  
  prob_a1 <- rep(mean(data_rct$A), n + 0)

  fit_m1 <- glm(update.formula(data_rct$roles$main, Y~.),
                data = as.data.frame.dataInput(.subset(data_rct, data_rct$A == 1L)),
                family = "gaussian")
  
  m1 <- predict(fit_m1, newdata = as.data.frame.dataInput(data_rct), type = "response")

  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1)
  
  fit_m0 <- glm(update.formula(data_rct$roles$main, Y~.),
                data = as.data.frame.dataInput(.subset(data_rct, data_rct$A == 0L)),
                family = "gaussian")
  
  m0 <- predict(fit_m0, newdata = as.data.frame.dataInput(data_rct), type = "response")
  
  d0 <- .d0(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = FALSE, 
            Y.hat = m0, max.r = 1.0)


  expected <- list("tau.hat" = mean(d1 - d0),
                   "sd.hat" = sqrt(sum((d1 - d0 - mean(d1 - d0))^2)) / n)
  
  expect_equal(.aipw(data.rct = data_rct, data.ec = data_ec,
                    stable = TRUE, max.r = 1.0,
                    ss.regressor = ss.regressor,
                    ps.regressor = ps.regressor,
                    cf.regressor = cf.regressor,
                    outcome.regressor = outcome.regressor,
                    small.n.adj = FALSE),
               expected)
  
})

test_that("`.aipwACW()` returns expected results 2", {
  
  class(data_rct) <- c(class(data_rct), "BorrowAIPW")
  
  data_combined <- .combine(data_rct, data_ec)
  
  prob_a1 <- rep(mean(data_rct$A), n + n_ec)
  
  fit_m1 <- glm(update.formula(data_combined$roles$main, Y~.),
                data = as.data.frame.dataInput(.subset(data_combined, data_combined$A == 1L)),
                family = "gaussian")
  
  m1 <- predict(fit_m1, newdata = as.data.frame.dataInput(data_combined), type = "response")
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1[1:n])
  
  fit_m0 <- glm(update.formula(data_combined$roles$main, Y~.),
                data = as.data.frame.dataInput(.subset(data_combined, data_combined$A == 0L)),
                family = "gaussian")
  
  m0 <- predict(fit_m0, newdata = as.data.frame.dataInput(data_combined), type = "response")
  
  d0 <- .d0(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = TRUE, 
            Y.hat = m0, max.r = 1.0,
            ss.regressor = ss.regressor,
            ps.regressor = ps.regressor,
            cf.regressor = cf.regressor,
            outcome.regressor = outcome.regressor)
  
  S <- c(rep(1L, n), rep(0L, n_ec)) * (n + n_ec) / n
  expected <- list("tau.hat" = mean(d1 - d0),
                   "sd.hat" = sqrt(sum((d1 - d0 - S * mean(d1 - d0))^2)) / (n + n_ec),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)))
  
  expect_equal(.aipwACW(data.rct = data_rct, data.ec = data_ec,
                     stable = TRUE, max.r = 1.0,
                     ss.regressor = ss.regressor,
                     ps.regressor = ps.regressor,
                     cf.regressor = cf.regressor,
                     outcome.regressor = outcome.regressor,
                     small.n.adj = FALSE),
               expected)
  
})