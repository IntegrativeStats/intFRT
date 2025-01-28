original1 <- function(dat) {
  # compute qhat
  pS <- glm(S ~ X1*X2, family = "binomial", dat)
  pS <- pS %>% predict(dat, "response")
  
  qhat <- pS / (1 - pS)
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
  Xscale <- WeightIt:::.make_closer_to_1(X)
  Xtarget <- map(1:ncol(Xscale), function(j) {
    Xscale[,j] - colMeans(Xscale[S == 1, , drop=F])[j]
  }) %>% sapply(function(x) x)
  ww_init <- exp(-Xtarget %*% W.out$obj$`0`$par)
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
data_rct$mainName <- NULL
data_rct$contName <- NULL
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
               A = rbinom(n_ec, 1, 0.2))),
  outcome.model = Y~X1*X2 + A*X1 + A*X2,
  ps.model = A ~ X1*X2)

data_ec$cfName <- c("X1", "X2", "X1:X2")
data_ec$mainName <- NULL
data_ec$contName <- NULL
data_ec$psName <- NULL
data_ec$qName <- c("X1", "X2", "X1:X2")
data_ec$response.name <- "Y"
data_ec$tx.name <- "A"


dat <- as.data.frame(rbind(data_rct$X, data_ec$X))
dat$A <- c(data_rct$A, data_ec$A)
dat$Y <- c(data_rct$Y, data_ec$Y)
dat$S <- c(rep(1L, n), rep(0L, n_ec))

test_that("`.qhat.BorrowIPW()` returns expected results", {
  expect_equal(unname(original1(dat)), unname(.qhat.BorrowIPW(data_rct, data_ec)))
})

test_that("`.qhat.BorrowCW()` returns expected results", {
  expect_equal(unname(compute_cw(dat$S, data.matrix(dat[, c("X1", "X2", "X1:X2")]))), 
               unname(.qhat.BorrowCW(data_rct, data_ec)))
})