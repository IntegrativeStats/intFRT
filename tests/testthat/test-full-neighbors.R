# Full conformal scores are computed on one augmented sample at a time.
# Remove by row index so distinct subjects with identical covariates remain.
full_reference <- function(trial, ec, score, k) {
  vapply(seq_len(nrow(ec)), function(j) {
    augmented <- rbind(ec[j, ], trial)
    distances <- as.matrix(dist(augmented[c("X", "Z")]))
    s <- vapply(seq_len(nrow(augmented)), function(i) {
      d <- distances[i, -i]
      same <- augmented$Y[-i] == augmented$Y[i]
      within <- sort(d[same])[k]
      if (score == "NN") return(within)
      within / (sort(d[!same])[k] + 1e-8)
    }, numeric(1L))
    mean(s >= s[1L])
  }, numeric(1L))
}

full_ranks <- function(trial, ec, score = NULL, k = NULL) {
  d <- dataInput(trial, ec, models = list(
    outcome = Y ~ A, ps = A ~ 1, ss = ~ 1, cf = ~ X + Z))
  d[[1]]$outcome.type <- d[[2]]$outcome.type <- "bin"
  control <- list(type = "full")
  control$score <- score
  reg <- if (!is.null(k)) Regressor("NN", list(k = k))
  cfg <- intFRT:::.conformalControls(control, "bin", reg)
  intFRT:::.conformalP(cfg$cf.control, data.rct = d[[1]], data.ec = d[[2]],
                      cf.regressor = cfg$cf.regressor)
}

test_that("full NN and NNR exclude only the query row and rank across labels", {
  trial <- data.frame(A = 0L, Y = rep(0:1, c(6, 4)),
                      X = c(1, 1, 3, 6, 10, 16, 3, 9, 11, 18),
                      Z = c(0, 0, 1, 0, 2, 1, 1, 3, 4, 1))
  ec <- data.frame(A = 0L, Y = rep(0:1, 4),
                   X = c(1, 3, 4, 10, 13, 30, 11, 0),
                   Z = c(0, 1, 1, 4, 0, 1, 4, 3))
  # The first EC has two distinct same-label neighbors at distance zero.
  # The sixth EC is isolated. Comparing it to itself would give p = 1.
  expected <- full_reference(trial, ec, "NN", 1L)
  expect_equal(expected[c(1, 6)], c(1, 1/11))
  expect_equal(full_ranks(trial, ec), expected)
  for (score in c("NN", "NNR")) {
    for (k in 1:2) {
      target <- full_reference(trial, ec, score, k)
      expect_equal(full_ranks(trial, ec, score, k), target)
      expect_equal(full_ranks(trial, ec[8:1, ], score, k), rev(target))
    }
    # With an EC of label 0, each control of label 1 has only three
    # same-label neighbors once its own row is removed.
    expect_error(full_ranks(trial, ec[1, ], score, 4L), "at least k")
  }
})

test_that("full NN and NNR keep the trial factor coding for every EC", {
  withr::with_seed(98, {
    trial <- data.frame(A = 0L, Y = rep(0:1, each = 15),
                        Z = factor(rep(letters[1:3], 10)), X = runif(30, 0, 10))
    ec <- data.frame(A = 0L, Y = rep(0:1, each = 6),
                     Z = factor(rep(letters[1:3], 4)), X = runif(12, 0, 10))
  })
  other <- transform(ec, Z = factor(Z, levels = rev(levels(Z))))
  for (score in c("NN", "NNR")) {
    expect_identical(full_ranks(trial, ec, score), full_ranks(trial, other, score))
  }
})
