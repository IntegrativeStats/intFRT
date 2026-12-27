#' Fisher Randomization Test and Conformal Selective Borrowing
#'
#' This function implements Fisher randomization tests (FRT) and Conformal
#' Selective Borrowing (CSB) in hybrid controlled trials. This function also
#' includes a series of external control borrowing estimators and their
#' inference results based on asymptotic normality for comparison (see the
#' `method` argument). For adaptive CfAIPW with threshold selection
#' repeated within each randomization, use [ec_borrow_adaptive()].
#'
#' @param data.rct The value object returned by \code{dataInput()} for the
#'   data from a randomized clinical trial (RCT). See \link{dataInput} for
#'   further details.
#' @param data.ec NULL or the value object returned by \code{dataInput()} for the
#'   data from an external control. See \link{dataInput} for
#'   further details.
#' @param method A character object. The method for estimation. Must be one of:
#'   "NbUnadj", "NbCovAdj", "Naive", OM", "IPW", "sIPW",
#'   "CW", "AIPW", "ACW", "CfAIPW", or "CfACW". See Details.
#' @param outcome.type A character object. The type of outcome. Must be one of
#'   "cont", "bin" indicating continuous or binary, respectively.
#' @param outcome.regressor A Regressor object. Defines the regression method
#'   for main effects regression steps.
#' @param ps.regressor A Regressor object. Defines the regression method
#'   for propensity score regression steps.
#' @param ss.regressor A Regressor object. Defines the regression method
#'   for sample score regression steps. Defaults to value of ps.regressor.
#' @param cf.regressor A Regressor object. Defines the regression method
#'   for conformal procedure. Defaults to value of outcome.regressor.
#' @param n.fisher Integer specifying the number of randomizations for the
#'   Fisher randomization test (FRT). Default is 0, meaning FRT is skipped
#'   to avoid long computation times without the user's permission. For reliable
#'   FRT, set `n.fisher > 5000`.
#' @param n.boot Integer specifying the number of bootstrap samples for
#'   computing standard errors (SE), only applicable for method = 'NbUnadj',
#'   'BorrowOM', 'BorrowIPW', 'BorrowStableIPW', and 'BorrowCW'
#'   Default is 0, meaning no bootstrap sampling is performed. To obtain
#'   reliable SE, set `n.boot > 5000`.
#' @param gamma.select Numeric value controlling the conformal selective borrowing
#'   threshold (default 0.6). Both CfAIPW and CfACW retain only external
#'   controls with conformal p-values strictly greater than the threshold.
#'   Ties are excluded. The method uses no borrowing if fewer than five
#'   controls qualify, as always occurs at threshold 1. See [compute_ada_gamma()].
#' @param cf.control A named list of control settings for the conformal 
#'   inference procedure. The following elements are supported:
#'   \describe{
#'     \item{type}{Character string indicating the conformal inference strategy. Options:
#'       \describe{
#'         \item{`"cv+"`}{Default. Performs V-fold cross-validation on the 
#'         RCT dataset. Each fold is used for training, while prediction is 
#'         performed on the EC set and non-training RCT data. Controlled by `cv.folds`.}
#'         \item{`"split"`}{Splits the RCT into a training and held-out set. 
#'         Prediction is done on held-out RCT and EC. Controlled by `split.train`.}
#'         \item{`"full"`}{Fits a separate model for each EC participant using 
#'         the full RCT as training data. The final score is the average across 
#'         all EC predictions.}
#'         \item{`"jackknife+"`}{Leave-one-out version of `cv+`, where each 
#'         RCT participant defines a fold.}
#'       }
#'     }
#'     \item{label.conditional}{A logical. If TRUE, use label-conditional
#'     nearest neighbor (only for score="NN" or score = "NNR"). This option
#'     is currently limited to type="cv+" and type="split". Default is FALSE.}
#'     \item{cv.folds}{Integer. Number of folds to use when `type = "cv+"`. Default is 10.}
#'     \item{split.train}{Numeric. Proportion of RCT data to use for training 
#'     when `type = "split"`. Default is 0.75.}
#'     \item{n.min}{Integer. Minimum number of control participants (`A = 0`) 
#'     in each outcome category (`Y = 0` and `Y = 1`). Used for binary outcomes. Default is 3.}
#'     \item{score}{Character string specifying the score function. Options:
#'       \describe{
#'         \item{`"AR"`, `"localAR"`, `"stdAR"`}{Residual-based scores. 
#'         Require a regression `cf.Regressor`.}
#'         \item{`"CQR"`}{Conformal quantile regression. Requires `cf.Regressor` 
#'         of type `"rq"` (with `tau`) or `"grf"` (with `quantiles`).}
#'         \item{`"NN"`, `"NNR"`}{Nearest-neighbor scores. Require 
#'             `cf.Regressor(type = "NN")` with argument `k`. Binary outcomes only.}
#'         \item{`"HPS"`, `"APS"`, `"RANK"`, `"BCE"`, `"HL"`, 
#'             `"SHL"`, `"MSE"`, `"EL"`}{Regression-based scores. 
#'             Require an appropriate `cf.Regressor`. Binary outcomes only.}
#'       }
#'     }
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
#' @param seed Optional integer.
#'
#' @return A list containing the following elements:
#'    * `data.info`: A tibble containing main information about the original data:
#'      - `n.rct.A1`: The number of units under randomized treatment.
#'      - `n.rct.A0`: The number of units under randomized control.
#'      - `n.rct`: The total number of units in the randomized controlled trial.
#'      - `n.ec`: The number of all external controls.
#'    * `<method>`: A list containing estimation and inference results:
#'      - `tau.hat`: ATE estimate.
#'      - `sd.hat`: Standard error.
#'      - `ci`: Confidence interval.
#'      - `p.value`: P-value based on asymptotic normality.
#'      - `n.sel`: The number of borrowed external controls.
#'      - `ess.sel`: The effective sample size of borrowed external controls.
#'    * `<method>+FRT`: A list containing the results of the FRT:
#'      - `est`: ATE estimates.
#'      - `p.value`: P-value based on FRT.
#'    * `gamma.select`: Conformal selection threshold.
#'    * `id.sel`: The row numbers of selected external controls.
#'    * `times`: A vector of computation times for each step (estimator; bootstrap; FRT).
#'    * `seed`: Random seed for the analysis.
#' where <method> is the name of the estimator requested through input `method`.
#' If outcome.type = "bin", results for 3 estimators are returned 
#' ("RD" = risk difference; "RR" = relative risk; and "OR" = odds ratio)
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
#' # For adaptive CSB, repeat threshold selection in every randomization.
#' result_csb <- ec_borrow_adaptive(data_obj[[1L]], data_obj[[2L]],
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
                      seed = NULL, ...) {
  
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

  # verify conformal procedure controls
  res <- .conformalControls(cf.control, outcome.type = outcome.type, cf.regressor = cf.regressor)
  cf.control <- res$cf.control
  cf.regressor <- res$cf.regressor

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

  data_counts <- c("n.rct.a1" = sum(data.rct$A),
                   "n.rct.a0" = sum(data.rct$A == 0L),
                   "n.rct" = nrow(data.rct$data),
                   "n.ec" = nrow(data.ec$data))
  res <- list("data.info" = data_counts)
  res[[method]] <- result_boot
  res[[paste0(method, "+FRT")]] <- result_fisher[c("est", "p.value")]
  res$gamma.select <- gamma.select
  res$id.sel <- if(is.list(result_est$id.sel) && length(result_est$id.sel) > 0L) {
    result_est$id.sel[[1L]]
    } else { result_est$id.sel }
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