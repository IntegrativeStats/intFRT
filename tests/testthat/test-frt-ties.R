test_that("FRT ties use the statistic and trial scales, preserving signed tails", {
  geq <- get(".frt_geq", envir = asNamespace("intFRT"))
  eps <- .Machine$double.eps
  expect_equal(geq(c(.3 - eps, .3 - 1e-10, .3 + 1e-10), .3, "bin"),
               c(TRUE, FALSE, TRUE))
  expect_true(geq(-eps, 0, "bin"))
  expect_false(geq(-1e-10, 0, "bin"))
  for (unit in c(1e-15, 1, 1e15)) {
    # Rescaling a continuous outcome must not change the comparison.
    expect_equal(geq(unit * c(-eps, -1e-10, 1e-10), 0, "cont", trial.sd = unit),
                 c(TRUE, FALSE, TRUE))
    expect_true(geq(unit * (.3 - eps), unit * .3, "cont", trial.sd = unit))
    expect_false(geq(unit * .2, unit * .3, "cont", trial.sd = unit))
  }
  expect_equal(geq(c(NA_real_, -Inf, 1, Inf), c(1, 1, Inf, Inf), "bin"),
               c(NA, FALSE, FALSE, TRUE))
})

test_that("FRT with threshold tuning counts tied binary statistics from exact event totals", {
  trial <- data.frame(arm = rep(0:1, each = 20L),
                      outcome = rep(c(0L, 1L, 0L, 1L), c(13L, 7L, 7L, 13L)))
  external <- data.frame(arm = 0L, outcome = rep(0:1, each = 10L))
  x <- withr::with_seed(41, rnorm(60))
  trial$x <- x[1:40]
  external$x <- x[41:60]
  models <- list(outcome = outcome ~ arm, ps = arm ~ 1, ss = ~ 1, cf = ~ x)
  d <- dataInput(trial, external, models = models)
  B <- 99L
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", d[[1L]], d[[2L]], n.fisher = B,
                            seed = 123, fisher.seed = 2026)
  expect_equal(fit$gamma.select, 0)
  expect_equal(fit$frt$RD, c(3/10, 9/40, 9/40))

  # With t treated events the no-borrowing RD is (t - 10)/10 and
  # the full-borrowing RD is 3(t - 10)/40. Test the integer numerators.
  assignments <- withr::with_seed(2026, replicate(B, sample(trial$arm)))
  t <- as.vector(crossprod(assignments, trial$outcome))
  expect_equal(sum(abs(t - 10) == 3), 12)
  nb <- abs(t - 10) >= 3
  m <- rep(20L, B)
  events <- rep(10L, B)
  for (i in which(fit$permutations[, "index"] != 1L)) {
    trial_i <- trial
    trial_i$arm <- assignments[, i]
    di <- dataInput(trial_i, external, models = models)
    ids <- ec_borrow(adaptive = TRUE, outcome.type = "bin", di[[1L]], di[[2L]], seed = 123)$id.sel
    m[i] <- length(ids)
    events[i] <- sum(external$outcome[ids])
  }
  # The CSB control risk is (20 - t + events)/(20 + m).
  num <- t * (20 + m) - 20 * (20 - t + events)
  den <- 20 * (20 + m)
  csb <- 40 * abs(num) >= 9 * den
  expect_equal(unname(fit$permutations[, 1:3]),
               cbind((t - 10)/10, 3 * (t - 10)/40, num/den), tolerance = 1e-13)
  expect_equal(fit$frt$exceed, c(sum(nb), sum(nb), sum(csb)))
  expect_equal(fit$frt$p, rep(.14, 3))

  # The original interface uses a separate seed per assignment.
  legacy <- suppressMessages(ec_borrow(d[[1L]], d[[2L]], outcome.type = "bin",
                                        method = "NbCovAdj", seed = 123,
                                        n.fisher = B))[["NbCovAdj+FRT"]]
  root <- withr::with_seed(123, sample.int(.Machine$integer.max, 3L)[3L])
  seed <- withr::with_seed(root, sample.int(.Machine$integer.max, 1L))
  seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, B))
  events <- vapply(seeds, function(s)
    withr::with_seed(s, sum(trial$outcome * sample(trial$arm))), numeric(1L))
  expect_equal(unname(legacy$est["RD", ]), (events - 10)/10, tolerance = 1e-13)
  tails <- c(sum(events <= 13), sum(abs(events - 10) >= 3), sum(events >= 13))
  expect_equal(unname(legacy$p.value["RD", ]), (tails + 1)/(B + 1))
})
