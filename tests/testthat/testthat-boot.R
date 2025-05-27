nms <- c("mainName", "contName", "psName", "ssName", "cfName")
data_rct[nms] <- lapply(data_rct[nms],
                        .adjustModelCoding, colnames(data_rct$X))

data_ec[nms] <- lapply(data_ec[nms],
                        .adjustModelCoding, colnames(data_ec$X))

test_that("`.boot.default()` returns expected results", {
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  dt$ssName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  class(dt) <- c(class(dt), "ConformalBorrowACW")
  class(dt) <- c(class(dt), "full")
  withr::with_seed(3245, {
  est_result <- estFun.ConformalBorrowACW(dt, data_ec,
                                          ps.method = "glm",
                                          rct.trControl = append(caret::trainControl(method = "none"),
                                                                 list(MoreArgs = list("method" = "glm",
                                                                                      "family" = "gaussian"))),
                                          ec.trControl = append(caret::trainControl(method = "none"),
                                                                list(MoreArgs = list("method" = "glm",
                                                                                     "family" = "gaussian"))),
                                          outcome.type = "cont",
                                          max.r = 1,
                                          small.n.adj = TRUE,
                                          cf.control = list("type" = "full",
                                                            "score" = "AR",
                                                            "method" = "glm"),
                                          gamma.sel = 0.5)
  
  expected <- list("tau.hat" = est_result$tau.hat,
                   "sd.hat" = est_result$sd.hat,
                   "ci" = c(est_result$tau.hat - stats::qnorm(1.0 - 0.05 / 2.0) * est_result$sd.hat,
                            est_result$tau.hat + stats::qnorm(1.0 - 0.05 / 2.0) * est_result$sd.hat),
                   "p.value" = matrix(c(stats::pnorm(est_result$tau.hat / est_result$sd.hat),
                                        (1.0 - stats::pnorm(abs(est_result$tau.hat / est_result$sd.hat))) * 2.0,
                                        1.0 - stats::pnorm(est_result$tau.hat / est_result$sd.hat)), nrow = 1L,
                                      dimnames = list(NULL, c("lower", "est", "upper"))),
                   "n.sel" = length(est_result$id.sel),
                   "ess.sel" = est_result$ess.sel)
  }) 

  expect_equal(.boot.default(data.rct = dt, est.result = est_result, sig.level = 0.05),
               expected)

  original <- function(dat, small_n_adj, family, max_r, outcome_model, 
                       cf, cf_score, cf_model,
                       split_train = NULL, cv_fold = NULL, sig_level = 0.05,
                       gamma_sel = 0.5) {

    d0 <- subset(dat, dat$A == 0)
    x <- d0$X
    y <- d0$Y
    s <- d0$S
    p_cf <- conformal_p(
      x, y, s, family,
      cf, cf_score, cf_model, split_train, cv_fold, sig_level
    )
    # biased or unbiased
    bias_ec <- ifelse(p_cf >= gamma_sel, 0, 1)
    # estimation
    if (sum(bias_ec == 0) < 5) {
      # if n_sel < 5, do not borrow anyone
      append(rct_aipw(dat, family, outcome_model, small_n_adj),
             list(ess_sel = 0,
                  id_sel = list(NULL)))
    } else {
      # if n_sel >= 5, borrow them
      bias <- rep(0, nrow(dat))
      bias[dat$S == 0] <- bias_ec
      dat_sel <- subset(dat, bias == 0)
      append(rct_ec_aipw_acw(dat_sel, family, outcome_model, max_r, small_n_adj, cw = TRUE),
             list(id_sel = list(which(dat$S == 0 & bias == 0))))
    }
  }
  withr::with_seed(3245, {
    
  out <- original(tibble::tibble(A = c(dt$A, data_ec$A), Y = c(dt$Y, data_ec$Y), 
                         X = cbind(1.0, rbind(cbind(dt$X), cbind(data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1,
                  outcome_model = "glm", cf = "full", cf_score = "AR", cf_model = "glm",
                  gamma_sel = 0.5)
})
  expect_equal(out$est, expected$tau.hat)
  expect_equal(out$se, expected$sd.hat)
  expect_equal(c(out$est - qnorm(1 - 0.05 / 2) * out$se, out$est + qnorm(1 - 0.05 / 2) * out$se),
               expected$ci)
  expect_equal(unname((1 - pnorm(abs(out$est / out$se))) * 2), unname(expected$p.value[,2L]))
  expect_equal(map_dbl(out$id_sel, length), expected$n.sel)
  expect_equal(out$ess_sel, expected$ess.sel)

  
})

test_that("`.boot.default()` returns expected results", {
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  class(dt) <- c(class(dt), "BorrowIPW")
  
  original <- function(dat, small_n_adj, family, max_r) {
    n_rt <- subset(dat, dat$A == 1 & dat$S == 1) |> nrow()
    n_rc <- subset(dat, dat$A == 0 & dat$S == 1) |> nrow()
    n_rct <- subset(dat, dat$S == 1) |> nrow()
    n_all <- dat |> nrow()
    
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
      r1 <- glm(Y ~ X, family = family, subset(dat, dat$A == 0 & dat$S == 1)) |>
        resid(type = "response") |> var()
      r0 <- glm(Y ~ X, family = family, subset(dat, dat$S == 0)) |>
        resid(type = "response") |> var()
      r <- min(r1 / r0, max_r)
    } else if (family == "binomial") {
      # for binary outcome, under exchangeablity assumption, r=1 (Li et al., 2023)
      r <- 1
    }
    # compute qhat
    pS <- glm(S ~ X, family = "binomial", dat) |> predict(dat, "response")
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
                         X = cbind(1.0, rbind(cbind(1, dt$X), cbind(1, data_ec$X))), 
                         S = c(rep(1.0, n), rep(0.0, n_ec))),
                  family = "gaussian", small_n_adj = TRUE, max_r = 1)
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowIPW(data.rct = dt, data.ec = data_ec,
                          ps.method = "glm",
                          rct.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list("method" = "glm",
                                                                        "family" = "gaussian"))),
                          ec.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list("method" = "glm",
                                                                       "family" = "gaussian"))),
                          outcome.type = "cont",
                          max.r = 1)
  
  expect_equal(.boot.BorrowIPW(data.rct = dt, 
                               data.ec = data_ec, 
                               est.result = cur, 
                               n.boot = 0L, 
                               n.cores = 1L, 
                               ps.method = "glm",
                               rct.trControl = append(caret::trainControl(method = "none"),
                                                      list("MoreArgs" = list("method" = "glm",
                                                                             "family" = "gaussian"))),
                               ec.trControl = append(caret::trainControl(method = "none"),
                                                     list("MoreArgs" = list("method" = "glm",
                                                                            "family" = "gaussian"))),
                               outcome.type = "cont",
                               max.r = 1,
                               sig.level = 0.7),
               .boot.default(data_rct = dt, est.result = cur, runtime = 10, sig.level = 0.7))
  
})

test_that("`.boot.default()` returns expected results", {
  dt <- data_rct
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  class(dt) <- c(class(dt), "BorrowIPW")
  
  dt$qName <- c("X1", "X2", "X1:X2")
  data_ec$response.name <- "Y"
  data_ec$tx.name <- "A"
  
  cur <- estFun.BorrowIPW(dt, data_ec,
                          ps.method = "glm",
                          rct.trControl = append(caret::trainControl(method = "none"),
                                                 list("MoreArgs" = list("method" = "glm",
                                                                        "family" = "gaussian"))),
                          ec.trControl = append(caret::trainControl(method = "none"),
                                                list("MoreArgs" = list("method" = "glm",
                                                                       "family" = "gaussian"))),
                          outcome.type = "cont",
                          max.r = 1)
  
  expect_no_error(new2 <- withr::with_seed(
    123,
    .boot.BorrowIPW(data.rct = dt, 
                    data.ec = data_ec, 
                    est.result = cur, 
                    n.boot = 5L, 
                    n.cores = 2L, 
                    runtime = 10,
                    rct.method = "glm",
                    rct.trControl = caret::trainControl(method = "none"),
                    ec.method = "glm",
                    ec.trControl = caret::trainControl(method = "none"),
                    outcome.type = "cont",
                    max.r = 1,
                    sig.level = 0.7)))
  
})