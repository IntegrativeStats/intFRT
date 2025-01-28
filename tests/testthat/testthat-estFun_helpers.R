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

test_that("`.ipw()` returns expected results", {
  
  class(data_rct) <- c(class(data_rct), "BorrowIPW")
  
  prob_a1 <- rep(mean(data_rct$A), n + n_ec)
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = rep(0.0, n))
  
  d0 <- .d0(data.rct = data_rct, data.ec = data_ec, prob.a1 = prob_a1, stable = FALSE, 
            Y.hat = rep(0.0, n + n_ec), outcome.type = "cont", max.r = 1,
            rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
            ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))))
  
  expected <- list("tau.hat" = mean(d1 - d0),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)),
                   "id.sel" = seq_len(n_ec))
  
  expect_equal(.ipw(data.rct = data_rct, data.ec = data_ec,
                    ps.method = "glm",
                    stable = FALSE, outcome.type = "cont", max.r = 1.0,
                    rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                    ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm")))),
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
            Y.hat = rep(0.0, n + n_ec), outcome.type = "cont", max.r = 1,
            rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
            ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))))
  
  expected <- list("tau.hat" = mean(d1 - d0),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)),
                   "id.sel" = seq_len(n_ec))
  
  expect_equal(.ipw(data.rct = data_rct, data.ec = data_ec,
                    stable = TRUE, outcome.type = "cont", max.r = 1.0,
                    ps.method = "glm",
                    rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                    ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm")))),
               expected)
  
})

test_that("`.aipw()` returns expected results 2", {
  
  class(data_rct) <- c("BorrowAIPW", class(data_rct))
  
  data_ec <- list(X = matrix(NA_real_, nrow = 0L, ncol = ncol(data_rct$X),
                             dimnames = list(NULL, colnames(data_rct$X))), 
                  Y = numeric(0L),
                  A = integer(0L))
  
  prob_a1 <- rep(mean(data_rct$A), n + 0)

  m1 <- .fitWithCaret_1model(data.train = .subset(data_rct, data_rct$A == 1L), 
                             data.test = data_rct,
                             trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))), 
                             outcome.type = "cont",
                             outcome.name = "response.name",
                             model.name = "mainName")
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1$outcome.hat)
  
  m0 <- .fitWithCaret_1model(data.train = .subset(data_rct, data_rct$A == 0L), 
                             data.test = data_rct,
                             trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))), 
                             outcome.type = "cont",
                             outcome.name = "response.name",
                             model.name = "mainName")
  
  d0 <- .d0(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = FALSE, 
            Y.hat = m0$outcome.hat, max.r = 1.0)


  expected <- list("tau.hat" = mean(d1 - d0),
                   "sd.hat" = sqrt(sum((d1 - d0 - mean(d1 - d0))^2)) / n)
  
  expect_equal(.aipw(data.rct = data_rct, data.ec = data_ec,
                    stable = TRUE, outcome.type = "cont", max.r = 1.0,
                    ps.method = "glm",
                    rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                    ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                    small.n.adj = FALSE),
               expected)
  
})

test_that("`.aipwACW()` returns expected results 2", {
  
  class(data_rct) <- c(class(data_rct), "BorrowAIPW")
  
  data_combined <- .combine(data_rct, data_ec)
  
  prob_a1 <- rep(mean(data_rct$A), n + n_ec)
  
  m1 <- .fitWithCaret_1model(data.train = .subset(data_combined, data_combined$A == 1L), 
                             data.test = data_combined,
                             trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))), 
                             outcome.type = "cont",
                             outcome.name = "response.name",
                             model.name = "mainName")
  
  d1 <- .d1(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1$outcome.hat[1:n])
  
  m0 <- .fitWithCaret_1model(data.train = .subset(data_combined, data_combined$A == 0L), 
                             data.test = data_combined,
                             trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))), 
                             outcome.type = "cont",
                             outcome.name = "response.name",
                             model.name = "mainName")
  
  d0 <- .d0(data.rct = data_rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = TRUE, 
            outcome.type = "cont", 
            Y.hat = m0$outcome.hat, max.r = 1.0,
            rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
            ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))))
  
  expected <- list("tau.hat" = mean(d1 - d0),
                   "sd.hat" = sqrt(sum((d1 - d0 - mean(d1 - d0))^2)) / (n + n_ec),
                   "ess.sel" = max(0.0, attr(d0, "ESS") - sum(data_rct$A == 0L)))
  
  expect_equal(.aipwACW(data.rct = data_rct, data.ec = data_ec,
                     stable = TRUE, outcome.type = "cont", max.r = 1.0,
                     ps.method = "glm",
                     rct.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                     ec.trControl = append(caret::trainControl(method = "none"), list("MoreArgs" = list("method" = "glm"))),
                     small.n.adj = FALSE),
               expected)
  
})