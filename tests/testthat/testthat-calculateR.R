original <- function(dat, max_r, family) {
  if (family == "gaussian") {
    r1 <- glm(Y ~ X1*X2, family = family, dat %>% filter(A == 0, S == 1)) %>%
      resid(type = "response") %>% var
    r0 <- glm(Y ~ X1*X2, family = family, dat %>% filter(S == 0)) %>%
      resid(type = "response") %>% var
    r <- min(r1 / r0, max_r)
    r
  } else if (family == "binomial") {
    # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
    r <- 1
  }
  
}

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

dat <- as.data.frame(rbind(data_rct$X, data_ec$X))
dat$A <- c(data_rct$A, data_ec$A)
dat$Y <- c(data_rct$Y, data_ec$Y)
dat$S <- c(rep(1L, n), rep(0L, n_ec))

test_that("`.calculateR()` returns expected results", {
  expect_equal(unname(original(dat, 0.001, "gaussian")), 
               unname(.calculateR(data_rct, data_ec,
                                  outcome.type = "cont",
                                  max.r = 0.001,
                                  rct.trControl = append(caret::trainControl(method = "none"),
                                                         list("MoreArgs" = list("method" = "glm"))),
                                  
                                  ec.trControl = append(caret::trainControl(method = "none"),
                                                        list("MoreArgs" = list("method" = "glm"))))))
})

test_that("`.calculateR()` returns expected results", {
  expect_equal(unname(original(dat, 1, "gaussian")), 
               unname(.calculateR(data_rct, data_ec,
                                  outcome.type = "cont",
                                  max.r = 1,
                                  rct.trControl = append(caret::trainControl(method = "none"),
                                                         list("MoreArgs" = list("method" = "glm"))),
                                  ec.trControl = append(caret::trainControl(method = "none"),
                                                        list("MoreArgs" = list("method" = "glm"))))))
})

test_that("`.calculateR()` returns expected results", {
  expect_equal(unname(original(dat, Inf, "gaussian")), 
               unname(.calculateR(data_rct, data_ec,
                                  outcome.type = "cont",
                                  max.r = Inf,
                                  rct.trControl = append(caret::trainControl(method = "none"),
                                                         list("MoreArgs" = list("method" = "glm"))),
                                  
                                  ec.trControl = append(caret::trainControl(method = "none"),
                                                        list("MoreArgs" = list("method" = "glm"))))))
})