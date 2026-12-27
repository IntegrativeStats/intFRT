#' Fisher Randomization Test and Conformal Selective Borrowing
#'
#' This function implements Fisher randomization tests (FRT) and Conformal
#' Selective Borrowing (CSB) in hybrid controlled trials. This function also
#' includes a series of external control borrowing estimators and their
#' inference results based on asymptotic normality for comparison (see the
#' `method` argument). Set `adaptive = TRUE` to select the threshold for
#' CfAIPW or CfACW and repeat selection in every randomization.
#'
#' @param data.rct The value object returned by \code{dataInput()} for the
#'   data from a randomized clinical trial (RCT). See \link{dataInput} for
#'   further details.
#' @param data.ec NULL or the value object returned by \code{dataInput()} for the
#'   data from an external control. See \link{dataInput} for
#'   further details.
#' @param method A character object. The estimator. Choose one of
#'   "NbUnadj", "NbCovAdj", "Naive", "OM", "IPW", "sIPW",
#'   "CW", "AIPW", "ACW", "CfAIPW", or "CfACW". See Details.
#' @param outcome.type A character object. The type of outcome. Must be one of
#'   "cont", "bin" indicating continuous or binary, respectively.
#' @param outcome.regressor A Regressor object. Defines the regression method
#'   for main effects regression steps.
#' @param ps.regressor A Regressor object. Defines the regression method
#'   for propensity score regression steps.
#' @param ss.regressor A Regressor object. Defines the regression method
#'   for sampling score regression. Defaults to ps.regressor. For CW, ACW
#'   and CfACW, a model with `ss = ~ 1` gives equal calibration weights.
#' @param cf.regressor Scoring model for CSB. If `NULL`, use a quantile
#'   forest for CQR, one nearest neighbor for NN or NNR, and a GLM for
#'   residual scores. For the continuous diagnostic plot, supply a
#'   `"grf"` or `"rq"` regressor to change the displayed quantile curves.
#' @param n.fisher Integer specifying the number of randomizations for the
#'   Fisher randomization test (FRT). Default is 0, meaning FRT is skipped
#'   to avoid long computation times without the user's permission. For reliable
#'   FRT, set `n.fisher > 5000`.
#' @param n.boot Integer specifying the number of bootstrap samples for
#'   computing standard errors (SE), only applicable for method = 'NbUnadj',
#'   'OM', 'IPW', 'sIPW' and 'CW'. The default is 0. Without a bootstrap,
#'   OM, IPW, sIPW and CW report NA for SEs, Wald intervals and Wald tests.
#'   To obtain
#'   reliable SE, set `n.boot > 5000`.
#' @param gamma.select Numeric value controlling the conformal selective borrowing
#'   threshold when `adaptive = FALSE` (default 0.6). Both CfAIPW and CfACW retain only external
#'   controls with conformal p-values strictly greater than the threshold.
#'   Ties are excluded. The method uses no borrowing if fewer than five
#'   controls qualify, as always occurs at threshold 1.
#' @param cf.control Named list for CSB scoring and calibration. The defaults
#'   depend on `outcome.type` and apply to both threshold options.
#'   \describe{
#'     \item{type}{Calibration method. With `adaptive = TRUE` use `"cv+"`.
#'       \describe{
#'         \item{`"cv+"`}{Default. Hold out each fold of trial controls in turn.
#'         Fit on the other folds, score the held-out controls and ECs with
#'         the same fit, and pool comparison counts across folds.}
#'         \item{`"split"`}{Split trial controls once. Train on one set and
#'         compare EC scores with scores in the held-out calibration set.}
#'         \item{`"full"`}{Augment the trial controls with one EC at a time.
#'         Fit on the augmented sample and rank that EC against the trial
#'         controls using the same fit. For binary outcomes, NN (default)
#'         and NNR omit each observation from its own neighbors. Distinct
#'         subjects with identical predictors remain eligible. Full
#'         conformal ranks pool both outcome labels.}
#'         \item{`"jackknife+"`}{Hold out one trial control at a time.}
#'       }
#'     }
#'     \item{score}{Choose `"CQR"` (continuous default), `"AR"` for absolute
#'     residuals or `"localAR"` for locally scaled residuals. CQR uses
#'     `Regressor("grf", list(quantiles = 0.05))` by default. The alternative
#'     `Regressor("rq", list(tau = 0.05))` uses linear quantile regression.
#'     Both settings fit the 0.025 and 0.975 quantiles.
#'     For binary outcomes the default is `"NN"`, the distance to the
#'     k-th nearest training control with the same outcome (default k = 1).
#'     With a prespecified threshold, binary outcomes also allow `"NNR"`
#'     (same-label distance divided by the opposite-label distance with a
#'     small offset), `"stdAR"`, `"AR"`, `"localAR"`, `"CQR"`, `"HPS"`, `"APS"`,
#'     `"RANK"`, `"BCE"`, `"HL"`, `"SHL"`, `"MSE"` and `"EL"`.}
#'     \item{label.conditional}{Defaults to `TRUE` for binary NN and NNR with
#'     `"cv+"` or `"split"`. Use only calibration controls with the EC's
#'     observed outcome in both the count and the denominator. Set `FALSE`
#'     for pooled calibration with a prespecified threshold. Other scores
#'     and calibration methods use pooled ranks.}
#'     \item{cv.folds}{Number of CV+ folds (default 10), capped at the
#'     available number of controls in each calibration group.}
#'     \item{split.train}{Training fraction in (0, 1), default 0.75.
#'     Label-conditional splits reserve at least one calibration control
#'     per label. Each training group must support the chosen `k`.}
#'     \item{n.min}{Minimum trial controls in each binary outcome category
#'     before calibration (default 3).}
#'   }
#' @param max.r Numeric value limiting the ratio of residual variances between
#'   trial and external control groups. Default is `Inf` (no restriction).
#' @param sig.level Numeric significance level for hypothesis tests. Default is
#'   0.05.
#' @param small.n.adj Logical value indicating whether to adjust variance
#'   estimation for small sample sizes in asymptotic normality inference. If
#'   `TRUE`, the sandwich variance estimation will multiply by `n / (n - d)`,
#'   where `d` is the number of estimated parameters and `n` is the number of
#'   units used to compute the sandwich variance estimator. Default is `TRUE`.
#' @param n.cores Integer specifying the number of cores to use for parallel
#'   computing. Default is 1 indicating no parallelization.
#' @param seed Optional integer. With `adaptive = TRUE`, each assignment
#'   uses the same scoring seed. A seed is drawn if omitted.
#' @param adaptive Logical. Controls how CSB obtains its selection threshold.
#'   With `FALSE` (default), use the prespecified `gamma.select`. With `TRUE`,
#'   select the threshold from `gamma.grid` for each assignment using
#'   `"CfAIPW"` (default for this option) or `"CfACW"`. Use one core and
#'   `n.boot = 0` for threshold selection. In both cases the conformal
#'   scores determine which external controls qualify.
#' @param gamma.grid Candidate selection thresholds from 0 to 1. Include both
#'   endpoints. The grid is sorted and duplicates removed. Omit `gamma.select`.
#' @param fisher.seed Optional nonnegative treatment randomization seed
#'   when `adaptive = TRUE`. When omitted, it is derived from `seed`.
#'
#' @details
#' For CSB, create both groups together with [dataInput()]. Specify
#' outcome, ps, ss and cf models. Both threshold options default to
#' ten-fold CV+. With `adaptive = TRUE`, continuous outcomes allow
#' CQR, AR or localAR. Binary outcomes require label-conditional NN.
#'
#' For each EC, count calibration scores at least as large as its score.
#' Add one to the count and to the number of eligible calibration controls
#' after pooling folds. With label-conditional NNR, training uses both
#' outcome labels to compute distances and calibration uses only the EC's
#' label. The selected ECs have p-values strictly above the threshold.
#'
#' With `adaptive = TRUE`, the criterion adds the squared standard error to
#' the positive part of the squared difference from adjusted no borrowing
#' (NB) minus the variance of that difference. Paired contributions use
#' shared trial rows and zero NB contributions on external rows. The
#' smallest minimizer wins. Wald intervals treat the selected set and
#' threshold as fixed.
#'
#' When either binary label has fewer than `n.min` trial controls, CSB
#' skips calibration and uses NB. Threshold tuning reports 1 and records
#' the skip in `fallback`. A prespecified threshold retains its supplied
#' value and has no binary skip counters. A continuous candidate with no
#' external residual degrees of freedom in an lm or glm also uses NB.
#' The independent full borrowing (FB) comparison uses all ECs and stops
#' if the variance ratio cannot be estimated.
#'
#' With `adaptive = TRUE`, the FRT permutes trial labels under complete randomization
#' with fixed arm sizes. Each assignment repeats calibration, selection, model
#' fitting and tuning. Tests compare absolute mean differences or risk
#' differences for NB, FB (AIPW or ACW, respectively) and CSB.
#' Numerical ties count toward the tail probability. Screening always uses
#' the strict comparison of the conformal p-value to the threshold.
#'
#' @return A list containing the following elements:
#'    * `data.info`: Named vector of sample sizes.
#'      - `n.rct.a1`: The number of units under randomized treatment.
#'      - `n.rct.a0`: The number of units under randomized control.
#'      - `n.rct`: The total number of units in the randomized controlled trial.
#'      - `n.ec`: The number of all external controls.
#'    * `<method>`: A list containing estimation and inference results:
#'      - `tau.hat`: ATE estimate.
#'      - `sd.hat`: Standard error.
#'      - `ci`: Wald confidence limits displayed as `ci.lower` and `ci.upper`.
#'      - `p.value`: Wald p-values. For the randomization test, see `frt`
#'        or `<method>+FRT` below.
#'      - `n.sel`: The number of borrowed external controls.
#'      - `ess.sel`: The effective sample size of borrowed external controls.
#'    * `<method>+FRT`: FRT results when `adaptive = FALSE`:
#'      - `est`: ATE estimates.
#'      - `p.value`: P-value based on FRT.
#'    * `gamma.select`: Conformal selection threshold.
#'    * `id.sel`: External row indices in the processed `data.ec` object.
#'    * `grid` (`adaptive = TRUE`): Thresholds, mean or risk differences (`ate` or
#'      `rd`), standard errors, intervals, counts, paired variances (`vdiff`),
#'      squared differences (`gap2`) and criteria with (`corrected`) and
#'      without (`raw`) truncation.
#'    * `id.grid`, `p.ec` (`adaptive = TRUE`): External indices by threshold and
#'      conformal p-values (NA if calibration was skipped).
#'    * `frt`, `permutations` (`adaptive = TRUE`): NB, FB and CSB estimates, exceedance
#'      counts, plus-one p-values and Monte Carlo standard errors, and the
#'      corresponding draws with the one-based grid index. Both are NULL if
#'      testing was skipped. `fisher.seed` records the randomization seed.
#'    * `fallback`: With `adaptive = TRUE`, `observed`, `permutations` and
#'      `count` record sparse-label skips for the observed assignment and
#'      reassignments, and the number of affected reassignments.
#'      For continuous CSB with either threshold option, `fallback$ec.residual.df`
#'      records insufficient EC residual degrees of freedom, by threshold
#'      when tuning. A reassignment with multiple affected candidates
#'      counts once.
#'    * `times`: Computation times for estimation, bootstrap and FRT.
#'    * `seed`: Random seed for the analysis.
#'
#' Here `<method>` is the requested estimator. For binary outcomes the
#' estimates include the risk difference (RD), risk ratio (RR) and odds
#' ratio (OR). With `adaptive = TRUE`, threshold selection and the FRT use the RD.
#'
#' @examples
#' data(intFRTToy)
#' 
#' data_obj <- dataInput(intFRTToy.rct, intFRTToy.ec,
#'                       models = list(outcome = Y ~ A*X1,
#'                                     ps = A ~ 1, 
#'                                     ss = ~ X1, 
#'                                     cf = ~ X1))
#'
#' # Perform Fisher Randomization Test with No Borrowing
#' # Use 10 randomizations for illustration.
#' result_nb <- ec_borrow(data.rct = data_obj[[1L]], data.ec = data_obj[[2L]], 
#'                        outcome.type = "cont",
#'                        method = "NbCovAdj",
#'                        n.fisher = 10L)
#'
#' # View results
#' print(result_nb)
#'
#' # Select the CSB threshold again in every randomization.
#' result_csb <- ec_borrow(data_obj[[1L]], data_obj[[2L]],
#'   method = "CfAIPW", adaptive = TRUE,
#'   outcome.type = "cont", n.fisher = 10L, seed = 1234, fisher.seed = 2026)
#' result_csb$frt
#'
#' @importFrom stats reformulate
#' @include boot_S3.R dataInput.R estFun_S3.R fisher_S3.R processDataInput.R stopTests.R
#' @export
ec_borrow <- function(data.rct, data.ec, 
                      outcome.type = c("cont", "bin"),
                      method = c("NbUnadj", "NbCovAdj",
                                 "Naive", "OM",
                                 "IPW", "sIPW", 
                                 "CW", "AIPW", "ACW",
                                 "CfAIPW", "CfACW"),
                      outcome.regressor = Regressor("glm", list(family = ifelse(outcome.type == "cont", "gaussian", "binomial"))),
                      ps.regressor = Regressor("glm", args = list("family" = "binomial")),
                      cf.regressor = NULL,
                      ss.regressor = ps.regressor,
                      n.fisher = 0L,
                      n.boot = 0L,
                      gamma.select = 0.6,
                      cf.control = list(),
                      max.r = Inf,
                      sig.level = 0.05,
                      small.n.adj = TRUE,
                      n.cores = 1L, 
                      seed = NULL, ...,
                      adaptive = FALSE, gamma.grid = (0:10) / 10,
                      fisher.seed = NULL) {
  
  if (!isTRUE(adaptive) && !isFALSE(adaptive))
    stop("adaptive must be TRUE or FALSE.")
  if (adaptive && missing(method)) method <- "CfAIPW"
  if (adaptive && !missing(gamma.select))
    stop("Use gamma.grid instead of gamma.select when adaptive = TRUE.")
  if (!adaptive && (!missing(gamma.grid) || !is.null(fisher.seed)))
    stop("gamma.grid and fisher.seed require adaptive = TRUE.")
  outcome.type <- match.arg(outcome.type)
  data.rct$outcome.type <- outcome.type
  data.ec$outcome.type <- outcome.type
  
  method <- match.arg(method)

  stopifnot(
    "`data.rct` must be provided" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && is.dataInput(data.ec),
    "`outcome.regressor` must be a Regressor obj" = is.Regressor(outcome.regressor),
    "`ps.regressor` must be a Regressor obj" = is.Regressor(ps.regressor),
    "`ss.regressor` must be a Regressor obj" = is.Regressor(ss.regressor),
    "`n.fisher` must be an integer" = .isIntegerLikeVector(n.fisher, 1L),
    "`n.boot` must be an integer" = .isIntegerLikeVector(n.boot, 1L),
    "`gamma.select` must be a non-negative scalar numeric" = .isNumericVector(gamma.select, 1L) &&
      gamma.select >= 0.0,
    "`max.r` must be a positive scalar numeric" = .isNumericVector(max.r, 1L) &&
      max.r > 0.0,
    "`cf.control` must be a list" = is.vector(cf.control, "list")
  )

  if (adaptive) {
    if (!method %in% c("CfAIPW", "CfACW"))
      stop("Threshold selection requires CfAIPW or CfACW.")
    if (!is.null(seed) && !.adaptive_integer(seed))
      stop("seed must be a nonnegative integer or NULL.")
    if (!.adaptive_integer(n.fisher)) stop("n.fisher must be a nonnegative integer.")
    if (n.boot != 0L) stop("Threshold selection uses analytic variance. Set n.boot = 0.")
    if (!isTRUE(n.cores == 1L)) stop("Threshold selection currently requires n.cores = 1.")
    if (length(list(...))) stop("Unused arguments with adaptive = TRUE.")
    missing.vars <- setdiff(all.vars(data.rct$mega.model), names(data.ec$data))
    if (length(missing.vars))
      stop("External data are missing required columns: ", paste(missing.vars, collapse = ", "),
           ". Use dataInput() for both groups together.")
  }

  if (missing(seed) || is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, size = 1L)
  }
  seeds <- withr::with_seed(seed,
                            sample.int(.Machine$integer.max, size = 3L))

  n.fisher <- as.integer(n.fisher)
  n.boot <- as.integer(n.boot)

  if (attr(data.rct$Y, "name") != attr(data.ec$Y, "name")) {
    # identify a unique response variable name
    response_name <- .newVariableName(c(colnames(data.rct$data), colnames(data.ec$data)), "Y")
    attr(data.rct$Y, "name") <- response_name
    attr(data.ec$Y, "name") <- response_name
    
    # update outcome models to use new common response name
    data.rct$models$outcome <- stats::reformulate(termlabels = deparse(data.rct$models$outcome[[3L]]), 
                                                  response = response_name)
    data.ec$models$outcome <- stats::reformulate(termlabels = deparse(data.ec$models$outcome[[3L]]), 
                                                 response = response_name)
  } else {
    response_name <- attr(data.rct$Y, "name")
  }

  if (attr(data.rct$A, "name") != attr(data.ec$A, "name")) {
    # identify a unique treatment variable name
    tx_name <- .newVariableName(c(colnames(data.rct$data), colnames(data.ec$data), response_name), "A")
    
    # update ps models to use new common tx name
    data.rct$models$ps <- stats::reformulate(termlabels = deparse(data.rct$models$ps[[3L]]), 
                                             response = tx_name)
    data.ec$models$ps <- stats::reformulate(termlabels = deparse(data.ec$models$ps[[3L]]), 
                                            response = tx_name)
    
    # update outcome models to use new common tx name
    form_as_character <- as.character(data.rct$models$outcome)
    form_as_character[3L] <- gsub(paste0("\\b", attr(data.rct$A, "name"), "\\b"), tx_name, form_as_character[3L])
    data.rct$model$outcome <- stats::reformulate(form_as_character, response = form_as_character[2L])
    
    form_as_character <- as.character(data.ec$models$outcome)
    form_as_character[3L] <- gsub(paste0("\\b", attr(data.ec$A, "name"), "\\b"), tx_name, form_as_character[3L])
    data.ec$model$outcome <- stats::reformulate(form_as_character, response = form_as_character[2L])
    
    attr(data.rct$A, "name") <- tx_name
    attr(data.ec$A, "name") <- tx_name
  }

  # convert input method string to internal coding
  estFun_class <- switch(method,
                         "NbUnadj" = "NoBorrowDiM", 
                         "NbCovAdj" = "NoBorrowAIPW",
                         "Naive" = "BorrowNaive", 
                         "OM" = "BorrowOM",
                         "IPW" = "BorrowIPW", 
                         "sIPW" = "BorrowStableIPW", 
                         "CW" = "BorrowCW", 
                         "AIPW" = "BorrowAIPW", 
                         "ACW" = "BorrowACW",
                         "CfAIPW" = "ConformalBorrowAIPW", 
                         "CfACW" = "ConformalBorrowACW")
  
  if (method %in% c("IPW", "sIPW", "CW", "AIPW", "ACW", "CfAIPW", "CfACW")) {
    if (!"ss" %in% names(data.rct$models)) stop("an ss model must be specified in the dataInput() objects")
  }
  
  if (method %in% c("CfAIPW", "CfACW")) {
    if (!"cf" %in% names(data.rct$models)) stop("a cf model must be specified in the dataInput() objects")
  }
  
  class(data.rct) <- c(estFun_class, class(data.rct))

  data_counts <- c("n.rct.a1" = sum(data.rct$A),
                   "n.rct.a0" = sum(data.rct$A == 0L),
                   "n.rct" = nrow(data.rct$data),
                   "n.ec" = nrow(data.ec$data))
  if (adaptive) {
    res <- .adaptive_csb(data.rct, data.ec, method, gamma.grid, cf.regressor,
                         cf.control, n.fisher, seed, seeds, fisher.seed,
                         small.n.adj, sig.level, max.r, outcome.regressor,
                         ps.regressor, ss.regressor)
    res$data.info <- data_counts
    return(res)
  }

  # Estimators without screening do not require a compatible scoring model.
  if (method %in% c("CfAIPW", "CfACW")) {
    res <- .conformalControls(cf.control, outcome.type, cf.regressor)
    cf.control <- res$cf.control
    cf.regressor <- res$cf.regressor
  }

  # all non-data inputs required for estimating function methods
  est_args <- list("cf.control" = cf.control,
                   "outcome.regressor" = outcome.regressor,
                   "ps.regressor" = ps.regressor,
                   "cf.regressor" = cf.regressor,
                   "ss.regressor" = ss.regressor,
                   "max.r" = max.r,
                   "small.n.adj" = small.n.adj,
                   "gamma.sel" = gamma.select)

  runtime_est <- system.time(
    result_est <- withr::with_seed(
      seeds[1L],
      do.call(what = "estFun", 
              append(est_args,
                     list("data.rct" = data.rct,
                          "data.ec" = data.ec))))
    )[3] |> unname()

  runtime_boot <- system.time(
    result_boot <- withr::with_seed(
      seeds[2L],
      do.call(".boot",
              append(est_args,
                     list("data.rct" = data.rct,
                          "data.ec" = data.ec,
                          "est.result" = result_est,
                          "n.boot" = n.boot,
                          "n.core" = n.cores,
                          "sig.level" = sig.level))))
  )[3] |> unname()

  args <- list(...)
  runtime_fisher <- system.time(
    result_fisher <- withr::with_seed(
      seeds[3L],
      do.call(".fisher",
              append(est_args,
                     list("data.rct" = data.rct,
                          "data.ec" = data.ec,
                          "est.result" = result_est,
                          "n.fisher" = n.fisher,
                          "n.core" = n.cores))))
  )[3] |> unname()

  res <- list("data.info" = data_counts)
  res[[method]] <- result_boot
  res[[paste0(method, "+FRT")]] <- result_fisher[c("est", "p.value")]
  res$gamma.select <- gamma.select
  res$id.sel <- if(is.list(result_est$id.sel) && length(result_est$id.sel) > 0L) {
    result_est$id.sel[[1L]]
    } else { result_est$id.sel }
  if (outcome.type == "cont" && method %in% c("CfAIPW", "CfACW")) {
    flags <- result_fisher$fallback$ec.residual.df
    if (is.null(flags)) flags <- list(permutations = logical(), count = 0L)
    observed <- identical(result_est$fallback.reason, "no_ec_residual_df")
    res$fallback <- list(ec.residual.df = c(list(observed = observed), flags))
  }
  res$times <- c("est" = runtime_est, "boot" = runtime_boot, "fisher" = runtime_fisher)
  res$seed <- seed
  res$outcome.type <- outcome.type

  class(res) <- c("ecBorrow", class(res))
  attr(res, "method") <- method
  attr(res, "regressors") <- list("outcome" = outcome.regressor, 
                                  "ps" = ps.regressor, 
                                  "ss" = ss.regressor, 
                                  "cf" = cf.regressor)
  
  res
}
