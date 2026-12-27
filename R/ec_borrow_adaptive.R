# Match the trial mean difference (continuous) or RD (binary) in
# .seOfInterest, including each fitted model's finite-sample divisor.
.difference_contribution <- function(d1, d0, tau, n.rct, dof) {
  v <- as.numeric(d1 - d0)
  v[seq_len(n.rct)] <- v[seq_len(n.rct)] - length(v) / n.rct * tau[1L]
  if (length(tau) > 1L) v <- v - mean(v)
  v / dof
}

# Check the number of training observations for the label-specific folds.
.adaptive_ranks <- function(controls, external, cc, regressor) {
  if (controls$outcome.type == "bin") {
    for (y in unique(external$Y)) {
      n <- sum(controls$Y == y)
      if (regressor$args$k > n - ceiling(n / cc$cv.folds))
        stop("k exceeds the number of controls in a training fold.")
    }
  }
  .conformalP.cv(controls, external, cc, regressor)
}

# Evaluate every nested subset once. NB is always computed independently,
# including when several thresholds produce the empty set.
.adaptive_grid <- function(trial, external, gamma, cc, regressors, score.seed,
                           small.n.adj, sig.level, observed, max.r) {
  controls <- .subset(trial, trial$A == 0L)
  binary <- trial$outcome.type == "bin"
  sparse <- binary && min(tabulate(controls$Y + 1L, nbins = 2L)) < cc$n.min
  p <- if (sparse) rep(NA_real_, external$n) else withr::with_seed(
    score.seed, .adaptive_ranks(controls, external, cc, regressors$cf))
  ids <- if (sparse) rep(list(integer()), length(gamma)) else
    lapply(gamma, function(g) .csb_indices(p, g))

  fit <- function(keep) {
    if (!length(keep)) {
      z <- estFun.NoBorrowAIPW(trial, small.n.adj = small.n.adj,
        outcome.regressor = regressors$outcome, ps.regressor = regressors$ps,
        keep.difference = TRUE)
    } else {
      z <- estFun.BorrowAIPW(trial, .subset(external, keep),
        small.n.adj = small.n.adj, max.r = max.r, keep.difference = TRUE,
        outcome.regressor = regressors$outcome, ps.regressor = regressors$ps,
        ss.regressor = regressors$ss)
    }
    z$id.sel <- keep
    z
  }
  n <- lengths(ids)
  nb <- fit(integer())
  fb <- fit(seq_len(external$n))
  by.size <- unique(n)
  fits <- lapply(by.size, function(k) {
    if (k == 0L) return(nb)
    if (k == external$n) return(fb)
    fit(ids[[match(k, n)]])
  })
  fits <- fits[match(n, by.size)]
  effect <- vapply(fits, function(x) x$tau.hat[1L], numeric(1L))
  se <- vapply(fits, function(x) x$sd.hat[1L], numeric(1L))
  # The first n.rct rows are shared. NB assigns zero contribution to every EC.
  vdiff <- vapply(fits, function(x) {
    h <- x$h
    h[seq_len(trial$n)] <- h[seq_len(trial$n)] - nb$h
    sum(h^2)
  }, numeric(1L))
  gap2 <- (effect - nb$tau.hat[1L])^2
  corrected <- pmax(0, gap2 - vdiff) + se^2
  if (!all(is.finite(c(corrected, fb$tau.hat[1L]))))
    stop("Non-finite effect or tuning criterion. Check the fitted models and residual variances.")
  k <- if (sparse) length(gamma) else which.min(corrected)
  statistic <- c(NB = nb$tau.hat[[1L]], FB = fb$tau.hat[[1L]],
                 CSB = effect[[k]], index = k)
  if (!observed) return(c(statistic, sparse = sparse))
  margin <- stats::qnorm(1 - sig.level / 2) * se
  grid <- data.frame(gamma, effect, se, ci.lower = effect - margin,
                     ci.upper = effect + margin, n.sel = n, vdiff, gap2,
                     corrected, raw = gap2 - vdiff + se^2)
  names(grid)[2L] <- if (binary) "rd" else "ate"
  list(estimate = .boot.default(trial, fits[[k]], sig.level),
       statistic = statistic, grid = grid, p = p, ids = ids, sparse = sparse)
}

.adaptive_frt <- function(observed, draws, outcome.type) {
  obs <- observed[c("NB", "FB", "CSB")]
  exceed <- colSums(sweep(abs(draws[, names(obs), drop = FALSE]), 2L,
                          abs(obs), FUN = ">="))
  p <- (exceed + 1) / (nrow(draws) + 1)
  out <- data.frame(RD = obs, exceed, p, mcse = sqrt(p * (1 - p) / nrow(draws)))
  if (outcome.type == "cont") names(out)[1L] <- "ATE"
  out
}

.adaptive_integer <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= 0 && x <= .Machine$integer.max && x == floor(x)
}

#' Adaptive conformal selective borrowing for continuous and binary outcomes
#'
#' Estimate a mean difference or risk difference in the trial population.
#' Optionally run two-sided Fisher randomization tests for no borrowing (NB),
#' full borrowing (FB) and adaptive conformal selective borrowing (CSB).
#'
#' @param data.rct,data.ec Trial and external-control objects returned together
#'   by [dataInput()]. Provide finite numeric outcomes, a binary trial assignment,
#'   untreated external controls and outcome, ps, ss and cf models.
#' @param outcome.type Use `"cont"` for a continuous mean difference (ATE)
#'   or `"bin"` (default) for a risk difference (RD) with outcomes coded 0/1.
#' @param method The adaptive estimator is `"CfAIPW"`.
#' @param gamma.grid Numeric vector of thresholds from 0 to 1, including both
#'   endpoints. Duplicate thresholds are removed and the grid is sorted.
#' @param cf.regressor Optional scoring [Regressor()]. The default is a Gaussian
#'   GLM for continuous absolute residual scores and nearest neighbors with
#'   `k = 1` for binary outcomes. Each training fold must have at least `k`
#'   observations of the required label. For CQR use an rq or grf regressor.
#' @param cf.control Named list of scoring options. Both outcome types use
#'   `type = "cv+"` with `cv.folds = 10` by default. Continuous outcomes
#'   use `score = "AR"` by default and also support `"localAR"` and `"CQR"`.
#'   Binary outcomes use `score = "NN"`, `label.conditional = TRUE` and
#'   `n.min = 3`. The fold count and `n.min` must be at least two.
#' @param n.fisher Number of complete randomizations preserving trial arm sizes.
#'   The default of zero skips testing.
#' @param seed Nonnegative integer for the conformal folds. When NULL, a seed
#'   is sampled. The same scoring seed is used for every assignment.
#' @param fisher.seed Optional separate seed for treatment permutations. By
#'   default it is derived from `seed`.
#' @param small.n.adj Use the degrees-of-freedom adjustment of [ec_borrow()].
#' @param sig.level Significance level for pointwise Wald intervals.
#'
#' @param max.r Positive upper bound on the continuous residual variance ratio.
#'   The default `Inf` leaves the ratio uncapped. It is one for binary outcomes.
#'
#' @details
#' Continuous fits use Gaussian outcome models and calibrate scores on all
#' randomized controls. For each borrowed set the residual variance ratio
#' compares the randomized controls with those external controls. Each group
#' requires at least two observations for its variance. Binary fits use
#' logistic outcome models and calibrate within each outcome label.
#'
#' A candidate retains external controls with conformal p-values strictly
#' greater than the threshold. Fewer than five qualifying controls gives NB.
#' For binary outcomes, if either label occurs fewer than `n.min` times
#' among randomized controls, CSB skips calibration and uses NB (threshold 1).
#' The separate FB estimate always uses all external controls.
#'
#' The criterion adds the squared standard error to the positive part of
#' the squared difference from NB minus the variance of that difference.
#' The latter uses paired contributions on shared trial rows and zero NB
#' contributions on external rows. The smallest minimizer wins.
#' Wald intervals treat the selected set and threshold as fixed.
#'
#' Under the sharp null, each permutation of trial treatment labels repeats
#' calibration, screening, fitting and tuning. Outcomes and external data
#' stay fixed. This test assumes complete randomization with fixed arm sizes.
#' A failed fit stops the test and identifies the assignment.
#'
#' @return An `ecBorrow` object. `CfAIPW` contains the selected fit.
#'   `gamma.select`, `id.sel`, `id.grid` and `p.ec` give the selected threshold,
#'   borrowed external row indices, indices by threshold and external p-values
#'   (NA if calibration was skipped). `grid` contains the continuous mean
#'   difference (`ate`) or binary risk difference (`rd`), standard errors,
#'   intervals, retained counts, paired variances (`vdiff`), squared differences
#'   (`gap2`), and criteria with (`corrected`) and without (`raw`) truncation.
#'   `frt` reports observed estimates (`ATE` or `RD`), absolute exceedance
#'   counts, plus-one p-values and Monte Carlo standard errors. `permutations`
#'   contains NB, FB, CSB and a one-based grid index per assignment. Both
#'   objects are NULL if no test was requested.
#'   `fallback` records sparse-label calibration skips for the observed data
#'   (`observed`), each permutation (`permutations`) and their total excluding
#'   the observed data (`count`). `seed` and `fisher.seed` record the seeds used.
#' @examples
#' data(intFRTToy)
#' d <- dataInput(intFRTToy.rct, intFRTToy.ec, models = list(
#'   outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
#' fit <- ec_borrow_adaptive(d[[1]], d[[2]], outcome.type = "cont",
#'   n.fisher = 5, seed = 1234, fisher.seed = 2026)
#' fit$frt
#' fit$grid$gamma[fit$permutations[, "index"]]
#'
#' set.seed(17)
#' trial <- data.frame(A = rep(0:1, each = 40), Y = rbinom(80, 1, .5), X = rnorm(80))
#' external <- data.frame(A = 0, Y = rbinom(40, 1, .5), X = rnorm(40))
#' d <- dataInput(trial, external, models = list(
#'   outcome = Y ~ A * X, ps = A ~ 1, ss = ~ X, cf = ~ X))
#' fit <- ec_borrow_adaptive(d[[1]], d[[2]], n.fisher = 5, seed = 123)
#' fit$gamma.select
#' fit$grid
#' fit$frt
#' fit$fallback$count
#' @include ec_borrow.R
#' @export
ec_borrow_adaptive <- function(data.rct, data.ec, outcome.type = "bin",
                               method = "CfAIPW", gamma.grid = (0:10) / 10,
                               cf.regressor = NULL, cf.control = list(),
                               n.fisher = 0L, seed = NULL, fisher.seed = NULL,
                               small.n.adj = TRUE, sig.level = 0.05, max.r = Inf) {
  stopifnot(
    "Use dataInput() for both groups." = is.dataInput(data.rct) && is.dataInput(data.ec),
    "outcome.type must be 'bin' or 'cont'." =
      identical(outcome.type, "bin") || identical(outcome.type, "cont"),
    "Adaptive borrowing supports CfAIPW." = identical(method, "CfAIPW"),
    "max.r must be positive." = is.numeric(max.r) && length(max.r) == 1L &&
      !is.na(max.r) && max.r > 0,
    "cf.regressor must be a Regressor or NULL." =
      is.null(cf.regressor) || is.Regressor(cf.regressor),
    "Specify outcome, ps, ss and cf formulas." =
      all(c("outcome", "ps", "ss", "cf") %in% names(data.rct$models)),
    "Both groups require finite numeric outcomes." =
      is.numeric(data.rct$Y) && is.numeric(data.ec$Y) &&
      all(is.finite(c(data.rct$Y, data.ec$Y))),
    "Use numeric binary outcomes (0/1)." =
      outcome.type != "bin" || all(c(data.rct$Y, data.ec$Y) %in% 0:1),
    "Both trial arms and untreated external controls are required." =
      all(data.rct$A %in% 0:1) && all(0:1 %in% data.rct$A) &&
       data.ec$n > 0L && all(data.ec$A == 0L),
    "gamma.grid must be in [0, 1] and include 0 and 1." =
      .isNumericVector(gamma.grid) && all(is.finite(gamma.grid)) &&
      all(gamma.grid >= 0 & gamma.grid <= 1) && all(0:1 %in% gamma.grid),
    "n.fisher must be a nonnegative integer." = .adaptive_integer(n.fisher),
    "seed must be a nonnegative integer or NULL." =
      is.null(seed) || .adaptive_integer(seed),
    "fisher.seed must be a nonnegative integer or NULL." =
      is.null(fisher.seed) || .adaptive_integer(fisher.seed),
    "sig.level must be in (0, 1)." =
      .isNumericVector(sig.level, 1L) && sig.level > 0 && sig.level < 1,
    "small.n.adj must be TRUE or FALSE." =
      is.logical(small.n.adj) && length(small.n.adj) == 1L && !is.na(small.n.adj),
    "Provide cf.control as a named list." = is.list(cf.control) &&
      length(names(cf.control)) == length(cf.control) && !anyDuplicated(names(cf.control)) &&
      all(names(cf.control) %in% c("type", "score", "label.conditional", "cv.folds", "n.min"))
  )
  gamma <- sort(unique(gamma.grid))
  for (field in intersect(names(cf.control), c("cv.folds", "n.min"))) {
    if (!.adaptive_integer(cf.control[[field]]) || cf.control[[field]] < 2L)
      stop(field, " must be an integer of at least two.")
  }
  binary <- outcome.type == "bin"
  if (binary) {
    defaults <- list(score = "NN", label.conditional = TRUE)
  } else {
    if (sum(data.rct$A == 0L) < 2L || data.ec$n < 2L)
      stop("Continuous outcomes require at least two trial controls and two external controls.")
    if (!is.null(cf.control$n.min) ||
        (!is.null(cf.control$label.conditional) && !isFALSE(cf.control$label.conditional)))
      stop("Label-conditional calibration and n.min are for binary outcomes only.")
    if (inherits(cf.regressor, "Regressor.NN"))
      stop("NN scores are for binary outcomes only.")
    defaults <- list(score = "AR", label.conditional = FALSE)
  }
  defaults[names(cf.control)] <- cf.control
  config <- .conformalControls(defaults, outcome.type, cf.regressor)
  cc <- config$cf.control
  if (cc$type != "cv" || !.adaptive_integer(cc$cv.folds) || cc$cv.folds < 2L)
    stop("Use type = 'cv+' with at least two folds.")
  if (binary) {
    if (!identical(as.character(cc$score), "NN") || !isTRUE(cc$label.conditional))
      stop("Use the label-conditional NN score.")
    k <- config$cf.regressor$args$k
    if (!.adaptive_integer(k) || k < 1L) stop("k must be a positive integer.")
  }
  logit <- Regressor("glm", list(family = "binomial"))
  outcome <- if (binary) logit else Regressor("glm", list(family = "gaussian"))
  regressors <- list(outcome = outcome, ps = logit, ss = logit, cf = config$cf.regressor)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, 3L))
  if (is.null(fisher.seed)) fisher.seed <- seeds[3L]
  data.rct$outcome.type <- data.ec$outcome.type <- outcome.type
  class(data.rct) <- c("ConformalBorrowAIPW", class(data.rct))
  evaluate <- function(a, observed = FALSE) {
    trial <- data.rct
    nm <- attr(trial$A, "name")
    trial$A <- a
    attr(trial$A, "name") <- nm
    trial$data[[nm]] <- a
    .adaptive_grid(trial, data.ec, gamma, cc, regressors, seeds[1L],
                   small.n.adj, sig.level, observed, max.r)
  }
  obs <- evaluate(data.rct$A, TRUE)
  draws <- frt <- NULL
  sparse <- logical()
  if (n.fisher > 0L) {
    draws <- withr::with_seed(fisher.seed, t(vapply(seq_len(n.fisher), function(b) {
      tryCatch(evaluate(sample(data.rct$A)), error = function(e) {
        stop("Randomization ", b, " failed: ", conditionMessage(e), call. = FALSE)
      })
    }, numeric(5L))))
    sparse <- as.logical(draws[, "sparse"])
    draws <- draws[, c("NB", "FB", "CSB", "index"), drop = FALSE]
    frt <- .adaptive_frt(obs$statistic, draws, outcome.type)
  }
  k <- obs$statistic[["index"]]
  structure(list(CfAIPW = obs$estimate, id.sel = obs$ids[[k]],
                 gamma.select = gamma[k], grid = obs$grid, id.grid = obs$ids,
                 p.ec = obs$p, frt = frt, permutations = draws,
                 fallback = list(observed = obs$sparse, permutations = sparse,
                                 count = sum(sparse)),
                 seed = seed, fisher.seed = fisher.seed, outcome.type = outcome.type),
            class = c("ecBorrow", "list"), method = method, regressors = regressors)
}
