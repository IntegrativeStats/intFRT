data_rct$outcome.type <- "cont"
data_ec$outcome.type <- "cont"
ss.regressor <- Regressor("glm", list(family = "binomial"))
ps.regressor <- Regressor("glm", list(family = "binomial"))
cf.regressor <- Regressor("glm")
outcome.regressor <- Regressor("glm")

test_that(".fisher.default returns expected result", {
  
  combined_data <- .combine(data_rct, data_ec)
  dat_origin <- tibble(Y = combined_data$Y,
                       A = combined_data$A,
                       S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
                       X = model.matrix(combined_data$models$ss, combined_data$data))
  
  est_fun <- function(dat) {
    fit <- t.test(
      x = dat$Y[(dat$A == 1 &  dat$S == 1)],
      y = dat$Y[(dat$A == 0 &  dat$S == 1)]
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
  
  out <- est_fun(dat_origin)
  n_fisher <- 10
  method <- "NoBorrowDiM"
  
  withr::with_seed(23424, {
    seeds <- sample.int(.Machine$integer.max, size = n_fisher)
    
    out_frt <- list()
    for(i in 1:n_fisher) {
      dat_rand <- dat_origin %>%
        mutate(A = {A[S == 1] <- withr::with_seed(seeds[i], sample(A[S == 1])); A})
      
      out_frt[[i]] <- tryCatch({
        est_fun(dat_rand)
        }, error = function(e) {
          NULL
          })
    }
    out_frt <- as.data.frame(do.call(rbind, out_frt))

    if (nrow(out_frt) < n_fisher) {
      warning(paste0("nrow(out_frt) is ", nrow(out_frt), " for ",
                     method, "+FRT"))
    }

    if (any(is.na(out_frt$est))) {
      warning(paste0("There are ", sum(is.na(out_frt$est)), " NA in ",
                     method, "+FRT"))
    }

    # organize
    res_frt <- list(
      method = paste0(method, "+FRT"),
      est = out_frt$est,
      p.value = mean(c(abs(out_frt$est) >= abs(out$est), 1), na.rm = T)
    )
    
  })
  
  class(data_rct) <- c("NoBorrowDiM", class(data_rct))
  new <- .fisher.default(data.rct = data_rct, data.ec = data_ec, n.fisher = 10L, 
                         n.cores = 1L, 
                         est.result = estFun.NoBorrowDiM(data.rct = data_rct),
                         seed = 23424)

  expect_equal(new$method, res_frt$method)
  expect_equal(unname(drop(new$est)), unname(res_frt$est))
  expect_equal(unname(new$p.value[2L]), res_frt$p.value)
})


test_that(".fisher.default returns expected result 2", {

  combined_data <- .combine(data_rct, data_ec)
  dat_origin <- tibble(Y = combined_data$Y,
                       A = combined_data$A,
                       S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
                       X = model.matrix(combined_data$models$ss, combined_data$data))
  
  est_fun <- function(dat, outcome_model, family, small_n_adj) {

    n_ec <- sum(dat$A == 0 & dat$S == 0)
    dat_naive <- dat %>% mutate(S = 1)
    rct_aipw(dat_naive, family, outcome_model, small_n_adj) %>%
      # borrow no EC
      mutate(
        ess_sel = n_ec,
        id_sel = list(which(dat$S == 0))
      )
  }


  out <- est_fun(dat_origin, outcome_model = "glm", family = "gaussian", small_n_adj = TRUE)
  n_fisher <- 10
  method <- "BorrowNaive"

  withr::with_seed(23424, {
    seeds <- sample.int(.Machine$integer.max, size = n_fisher)

    out_frt <- list()
    for(i in 1:n_fisher) {
      dat_rand <- dat_origin %>%
        mutate(A = {A[S == 1] <- withr::with_seed(seeds[i], sample(A[S == 1])); A})

      out_frt[[i]] <- tryCatch({
        est_fun(dat_rand,
                outcome_model = "glm", family = "gaussian", small_n_adj = TRUE)
      }, error = function(e) {
        NULL
      })
    }
    out_frt <- as.data.frame(do.call(rbind, out_frt))

    if (nrow(out_frt) < n_fisher) {
      warning(paste0("nrow(out_frt) is ", nrow(out_frt), " for ",
                     method, "+FRT"))
    }

    if (any(is.na(out_frt$est))) {
      warning(paste0("There are ", sum(is.na(out_frt$est)), " NA in ",
                     method, "+FRT"))
    }

    # organize
    res_frt <- list(
      method = paste0(method, "+FRT"),
      est = out_frt$est,
      p.value = mean(c(abs(out_frt$est) >= abs(out$est), 1), na.rm = T)
    )

  })
  dt <- data_rct

  class(dt) <- c("BorrowNaive", class(dt))
  new <- .fisher.default(data.rct = dt, data.ec = data_ec, n.fisher = 10L,
                         n.cores = 1L,
                         est.result = estFun.BorrowNaive(data.rct = dt, data.ec = data_ec,
                                                         ss.regressor = ss.regressor,
                                                         ps.regressor = ps.regressor,
                                                         cf.regressor = cf.regressor,
                                                         outcome.regressor = outcome.regressor,
                                                         small.n.adj = TRUE),
                         seed = 23424,
                         ss.regressor = ss.regressor,
                         ps.regressor = ps.regressor,
                         cf.regressor = cf.regressor,
                         outcome.regressor = outcome.regressor,
                         small.n.adj = TRUE)

  expect_equal(new$method, res_frt$method)
  expect_equal(unname(drop(new$est)), unname(res_frt$est))
  expect_equal(unname(new$p.value[2L]), res_frt$p.value)
})

test_that(".fisher.default returns expected result 3", {
  skip_if_not_installed("future")
  skip_if_not_installed("doFuture")
  skip_if_not_installed("foreach")
  
  
  class(data_rct) <- c("NoBorrowDiM", class(data_rct))
  new <- .fisher.default(data.rct = data_rct, data.ec = data_ec, n.fisher = 10L,
                         n.cores = 1L,
                         est.result = estFun.NoBorrowDiM(data.rct = data_rct),
                         seed = 23424)

  doFuture::registerDoFuture()
  
  old <- future::plan()
  withr::defer(future::plan(old))
  
  if (future::supportsMulticore()) {
    future::plan(future::multicore, workers = 2)
  } else {
    ensure_pkg_for_workers("intFRT")
    future::plan(future::multisession, workers = 2)
  }
  
  new2 <- .fisher.default(data.rct = data_rct, data.ec = data_ec, n.fisher = 10L,
                         n.cores = 2L,
                         est.result = estFun.NoBorrowDiM(data.rct = data_rct),
                         seed = 23424)

  expect_equal(new$method, new2$method)
  expect_equal(unname(drop(new$est)), unname(drop(new2$est)))
  expect_equal(unname(new$p.value), unname(new2$p.value))
})

# test_that(".fisher.NoBorrowDiM returns expected results", {
#   testthat::expect_null(.fisher.NoBorrowDiM(data_rct, "cont", 0L, "whatever"))
#
#   original <- function(dat_origin, method) {
#     x1 <- sum(dat_origin$S == 1 & dat_origin$A == 0 & dat_origin$Y == 1)
#     n1 <- sum(dat_origin$S == 1 & dat_origin$A == 0)
#     x2 <- sum(dat_origin$S == 1 & dat_origin$A == 1 & dat_origin$Y == 1)
#     n2 <- sum(dat_origin$S == 1 & dat_origin$A == 1)
#
#       fit <- matrix(
#         c(x2, x1, n2 - x2, n1 - x1), 2, 2,
#         dimnames = list(c("t", "c"), c("Event", "No Event"))
#       ) %>% fisher.test()
#
#     res_frt <- list(
#       method = paste0(method, "+FRT"),
#       p.value = fit$p.value)
#
#   }
#
#   data_rct$Y <- withr::with_seed(23523, rbinom(length(data_rct$Y), 1, 0.3))
#   data_ec$Y <- withr::with_seed(2342, rbinom(length(data_ec$Y), 1, 0.4))
#   combined_data <- .combine(data_rct, data_ec)
#
#   dat_origin <- tibble(Y = combined_data$Y,
#                        A = combined_data$A,
#                        S = c(rep(1, nrow(data_rct$X)), rep(0, nrow(data_ec$X))),
#                        X = combined_data$X)
#   class(data_rct) <- c("NoBorrowDiM", class(data_rct))
#   expect_equal(original(dat_origin, "NoBorrowDiM"),
#                .fisher.NoBorrowDiM(data_rct, "bin", 100L, "whatever"))
#
# })