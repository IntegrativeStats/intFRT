test_that("CSB with threshold tuning records saturated candidate fits and keeps FB separate", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  trial <- intFRTToy.rct
  ec <- intFRTToy.ec
  set.seed(6)
  for (j in 3:5) {
    trial[[paste0("X", j)]] <- rnorm(nrow(trial))
    ec[[paste0("X", j)]] <- rnorm(nrow(ec))
  }
  models <- list(outcome = Y ~ A + X1 + X2 + X3 + X4 + X5, ps = A ~ 1,
                 ss = ~ X2, cf = ~ X1 + X2)
  d <- dataInput(trial, ec, models = models)
  for (method in c("CfAIPW", "CfACW")) {
    run <- function(d, B = 0L) ec_borrow(d[[1]], d[[2]], method = method, adaptive = TRUE,
                                         cf.control = list(score = "AR"), n.fisher = B,
                                         seed = 1234, fisher.seed = 2026)
    fit <- run(d, 3L)
    flags <- fit$fallback$ec.residual.df
    expect_equal(sum(fit$p.ec > .8), 6L)
    expect_true(flags$observed[["0.8"]])
    expect_equal(fit$id.grid[[9]], integer())
    expect_equal(fit$grid$n.sel[9], 0L)
    expect_equal(fit$grid$vdiff[9], 0)
    expect_equal(fit$grid$ate[9], fit$frt["NB", "ATE"])
    expect_equal(fit$grid$se[9], fit$grid$se[11])
    expect_equal(fit$grid$n.sel[1L], nrow(ec))
    expect_equal(fit$grid$ate[1L], fit$frt["FB", "ATE"])
    expect_equal(dim(flags$permutations), c(3L, 11L))
    expect_equal(flags$count, sum(rowSums(flags$permutations) > 0L))
    a <- withr::with_seed(2026, replicate(3L, sample(trial$A), simplify = FALSE))
    for (i in seq_along(a)) {
      permuted <- trial
      permuted$A <- a[[i]]
      z <- run(dataInput(permuted, ec, models = models))
      expect_identical(flags$permutations[i, ], z$fallback$ec.residual.df$observed)
      expect_equal(fit$permutations[i, "CSB"][[1]], z[[method]]$tau.hat[[1]])
    }
    expect_error(run(dataInput(trial, ec[1:6, ], models = models)),
                 class = "intFRT_ec_no_df")
  }
})
