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

  borrow <- if (inherits(trial, "ConformalBorrowACW")) estFun.BorrowACW else estFun.BorrowAIPW
  fit <- function(keep) {
    if (!length(keep)) {
      z <- estFun.NoBorrowAIPW(trial, small.n.adj = small.n.adj,
        outcome.regressor = regressors$outcome, ps.regressor = regressors$ps,
        keep.difference = TRUE)
    } else {
      z <- borrow(trial, .subset(external, keep),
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
    tryCatch(fit(ids[[match(k, n)]]), intFRT_ec_no_df = function(e) {
      z <- nb
      z$fallback.reason <- "no_ec_residual_df"
      z
    })
  })
  fits <- fits[match(n, by.size)]
  no.df <- vapply(fits, function(z) identical(z$fallback.reason, "no_ec_residual_df"),
                  logical(1L))
  ids[no.df] <- list(integer())
  n[no.df] <- 0L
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
  if (!observed) return(c(statistic, sparse = sparse, if (!binary) no.df))
  margin <- stats::qnorm(1 - sig.level / 2) * se
  grid <- data.frame(gamma, effect, se, ci.lower = effect - margin,
                     ci.upper = effect + margin, n.sel = n, vdiff, gap2,
                     corrected, raw = gap2 - vdiff + se^2)
  names(grid)[2L] <- if (binary) "rd" else "ate"
  list(estimate = .boot.default(trial, fits[[k]], sig.level),
       statistic = statistic, grid = grid, p = p, ids = ids, sparse = sparse, no.df = no.df)
}

.adaptive_frt <- function(observed, draws, outcome.type, trial.sd = 0) {
  obs <- observed[c("NB", "FB", "CSB")]
  exceed <- colSums(sweep(abs(draws[, names(obs), drop = FALSE]), 2L,
                          abs(obs), FUN = .frt_geq, outcome.type = outcome.type,
                          trial.sd = trial.sd))
  p <- (exceed + 1) / (nrow(draws) + 1)
  out <- data.frame(RD = obs, exceed, p, mcse = sqrt(p * (1 - p) / nrow(draws)))
  if (outcome.type == "cont") names(out)[1L] <- "ATE"
  out
}

.adaptive_integer <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= 0 && x <= .Machine$integer.max && x == floor(x)
}

# Adaptive branch of ec_borrow(). The trial class selects the matching
# sampling odds (AIPW) or calibration weights (ACW) in .qhat().
#' @include ec_borrow.R
.adaptive_csb <- function(data.rct, data.ec, method, gamma.grid, cf.regressor,
                          cf.control, n.fisher, seed, seeds, fisher.seed,
                          small.n.adj, sig.level, max.r, outcome.regressor,
                          ps.regressor, ss.regressor) {
  outcome.type <- data.rct$outcome.type
  stopifnot(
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
  regressors <- list(outcome = outcome.regressor, ps = ps.regressor,
                     ss = ss.regressor, cf = config$cf.regressor)
  if (is.null(fisher.seed)) fisher.seed <- seeds[3L]
  evaluate <- function(a, observed = FALSE) {
    force(a)
    trial <- data.rct
    nm <- attr(trial$A, "name")
    trial$A <- a
    attr(trial$A, "name") <- nm
    trial$data[[nm]] <- a
    # Keep any estimator randomness separate from the treatment stream.
    withr::with_seed(seeds[1L], .adaptive_grid(
      trial, data.ec, gamma, cc, regressors, seeds[1L],
      small.n.adj, sig.level, observed, max.r))
  }
  start <- proc.time()[["elapsed"]]
  obs <- evaluate(data.rct$A, TRUE)
  estimated <- proc.time()[["elapsed"]]
  draws <- frt <- NULL
  sparse <- logical()
  if (!binary) no.df <- matrix(FALSE, 0L, length(gamma))
  if (n.fisher > 0L) {
    width <- if (binary) 5L else 5L + length(gamma)
    draws <- withr::with_seed(fisher.seed, t(vapply(seq_len(n.fisher), function(b) {
      tryCatch(evaluate(sample(data.rct$A)), error = function(e) {
        stop("Randomization ", b, " failed: ", conditionMessage(e), call. = FALSE)
      })
    }, numeric(width))))
    sparse <- as.logical(draws[, "sparse"])
    if (!binary) no.df <- draws[, 5L + seq_along(gamma), drop = FALSE] != 0
    draws <- draws[, c("NB", "FB", "CSB", "index"), drop = FALSE]
    frt <- .adaptive_frt(obs$statistic, draws, outcome.type, stats::sd(data.rct$Y))
  }
  fallback <- list(observed = obs$sparse, permutations = sparse, count = sum(sparse))
  if (!binary) {
    names(obs$no.df) <- colnames(no.df) <- as.character(gamma)
    fallback$ec.residual.df <- list(observed = obs$no.df, permutations = no.df,
                                    count = sum(rowSums(no.df) > 0L))
  }
  k <- obs$statistic[["index"]]
  times <- c(est = estimated - start, boot = 0, fisher = proc.time()[["elapsed"]] - estimated)
  res <- list(id.sel = obs$ids[[k]], gamma.select = gamma[k], grid = obs$grid,
              id.grid = obs$ids, p.ec = obs$p, frt = frt, permutations = draws,
              fallback = fallback, seed = seed, fisher.seed = fisher.seed,
              outcome.type = outcome.type, times = times)
  res[[method]] <- obs$estimate
  structure(res, class = c("ecBorrow", "list"), method = method, regressors = regressors)
}
