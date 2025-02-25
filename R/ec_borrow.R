#' Fisher Randomization Test and Conformal Selective Borrowing
#'
#' This function implements Fisher randomization tests (FRT) and Conformal
#' Selective Borrowing (CSB) in hybrid controlled trials. This function also
#' includes a series of external control borrowing estimators and their
#' inference results based on asymptotic normality for comparison (see the
#' `method` argument).
#'
#' @param data.rct The value object returned by \code{dataInput()} for the
#'   data from a randomized clinical trial (RCT). See \link{dataInput} for
#'   further details.
#' @param data.ec NULL or the value object returned by \code{dataInput()} for the
#'   data from an external control. See \link{dataInput} for
#'   further details.
#' @param method A character object. The method for estimation. Must be one of:
#'   "NoDiM", "NoAIPW", "Naive", OM", "IPW", "sIPW",
#'   "CW", "AIPW", "ACW", "CfAIPW", or "CfACW". See Details.
#' @param outcome.type A character object. The type of outcome. Must be one of
#'   "cont", "bin" indicating continuous or binary, respectively.
#' @param me.method A character object. The classification or regression model 
#'   [caret::train()] will use to estimate the main effects model. Note that 
#'   though caret::train is used to allow for generality
#'   of methods, the controls are set internally as caret::train(method = 'none')
#'   and cannot be changed.
#' @param ps.method A character object. The classification or regression model 
#'   [caret::train()] will use to estimate the propensity score model. Note that 
#'   though caret::train is used to allow for generality
#'   of methods, the controls are set internally as caret::train(method = 'none')
#'   and cannot be changed.
#' @param n.fisher Integer specifying the number of randomizations for the
#'   Fisher randomization test (FRT). Default is 0, meaning FRT is skipped
#'   to avoid long computation times without the user's permission. For reliable
#'   FRT, set `n.fisher > 5000`.
#' @param n.boot Integer specifying the number of bootstrap samples for
#'   computing standard errors (SE), only applicable for method = 'BorrowOM', 
#'   'BorrowIPW', 'BorrowStableIPW', and 'BorrowCW'
#'   Default is 0, meaning no bootstrap sampling is performed. To obtain
#'   reliable SE, set `n.boot > 5000`.
#' @param gamma.select Numeric value controlling the conformal selective borrowing
#'   threshold. Default is `0.6`. It can also be adaptively determined using
#'   [compute_ada_gamma()].
#' @param cf.control A named list object. The conformal procedure control 
#'   variables. This input can be used to adjust the following controls:
#'   \describe{
#'   \item{type:}{A character string specifying the type of conformal inference.
#'   \describe{
#'     \item{'cv+'}{Default. Splits the RCT dataset into multiple folds (as specified by 
#'       the list element 'cv.folds'). Each fold is used individually as training 
#'       data, while the prediction data includes the EC dataset and all 
#'       non-training data from the RCT. The estimated score is calculated as 
#'       the average prediction across folds.}
#'     \item{'split'}{Divides the RCT dataset into two subsets: one for 
#'       training and the other, combined with the EC dataset, for prediction. 
#'       The proportion of the full RCT data used for training is specified by 
#'       the list element 'split.train'.}
#'     \item{'full'}{Each participant in the EC dataset is iteratively combined 
#'       with the entire RCT dataset to train the model and predict the score. 
#'       The final score is taken as the average prediction across all EC
#'       participants.}
#'     \item{'jackknife+'}{Operates similarly to cv+ but uses the maximum 
#'       number of folds, i.e., the number of RCT participants.}
#'     }}
#'   \item{cv.folds}{The number of cross-validation folds if type = 'cv+'.
#'     Default is 10}
#'   \item{split.train}{The proportion of the RCT data used for training if
#'     type = 'split'. Default is 0.75.}
#'   \item{score}{The Score function. Must be one of 
#'   \describe{
#'     \item{'AR'}{Absolute residuals. Default. Adjust regression method w/ 'method'}
#'     \item{'localAR'}{Local absolute residuals. Adjust regression method w/ 'method'.}
#'     \item{'CQR'}{Conformal quantile regression. Adjust quantile w/ 'tau'.}
#'     \item{'NN'}{Nearest Neighbor. Adjust # of nearest neighbors w/ 'k'}
#'     }}
#'   \item{method}{The regression method used for training. For score = 'AR'
#'     or 'localAR', caret::train is used to perform regression and this input
#'     is equivalent to formal argument 'method' of caret::train(). The default 
#'     is 'glm'; see ?caret::train for available options.
#'     For 'CQR', must be one of 'rf' (uses grf::quantile_forest) or 
#'     'rq' (uses quantreg::rq). Ignored if score = 'NN'.}
#'   \item{k}{The maximum number of nearest neighbors if score = 'NN'.
#'     Default is 2.}
#'   \item{tau}{The quantile to be estimated if score = 'CQR'.
#'     Default is 0.05.}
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
#'
#' @return A list containing the following elements:
#'    * `res`: A tibble containing estimation and inference results:
#'      - `tau.hat`: ATE estimate.
#'      - `sd.hat`: Standard error.
#'      - `ci`: Confidence interval.
#'      - `p.value` (first row): P-value based on asymptotic normality.
#'      - `p.value` (second row): P-value based on FRT (If `n_fisher != NULL`).
#'      - `n.sel`: The number of borrowed external controls.
#'      - `ess.sel`: The effective sample size of borrowed external controls.
#'      - `runtime`: The computation time.
#'    * `id.sel`: The row numbers of selected external controls.
#'    * `data.info`: A tibble containing main information about the original data:
#'      - `n.rct.A1`: The number of units under randomized treatment.
#'      - `n.rct.A0`: The number of units under randomized control.
#'      - `n.rct`: The total number of units in the randomized controlled trial.
#'      - `n.ec`: The number of all external controls.
#'    * `gamma.select`: Conformal selection threshold.
#'    * `out`: A tibble containing raw output.
#'    * `out.frt`: A tibble containing output of FRT.
#'
#' @examples
#' # This example illustrates the use of the Fisher Randomization Test (FRT)
#' # and different borrowing methods for hybrid controlled trials.
#'
#' data(intFRTToy)
#' 
#' data_rct <- dataInput(intFRTToy.rct, outcome.model = Y ~ A*X1,
#'                       ps.model = A ~ 1, q.model = ~ X1, cf.model = ~ X1)
#' data_ec <- dataInput(intFRTToy.ec, outcome.model = Y ~ A*X1,
#'                      ps.model = A ~ 1, q.model = ~ X1, cf.model = ~ X1)
#'
#' # Perform Fisher Randomization Test with No Borrowing
#' # FRT with 10 randomizations for illustration;
#' # recommend n_fisher = 5000 for more powerful results
#' result_nb <- ec_borrow(data.rct = data_rct, data.ec = data_ec, 
#'                        outcome.type = "cont",
#'                        method = "NoAIPW",
#'                        n.fisher = 10L)
#'
#' # View results
#' print(result_nb)
#'
#' # Perform Fisher Randomization Test with Conformal Selective Borrowing
#' result_csb <- ec_borrow(data.rct = data_rct, data.ec = data_ec, 
#'                         outcome.type = "cont",
#'                         method = "CfAIPW",
#'                         gamma.sel = 0.6,
#'                         n.fisher = 10L)
#' # View results
#' print(result_csb)
#'
#' @include boot_S3.R dataInput.R estFun_S3.R fisher_S3.R stopTests.R
#' @importFrom caret trainControl
#' @export
ec_borrow <- function(data.rct, data.ec, 
                      outcome.type = c("cont", "bin"),
                      method = c("NoDiM", "NoAIPW",
                                 "Naive", "OM",
                                 "IPW", "sIPW", 
                                 "CW", "AIPW", "ACW",
                                 "CfAIPW", "CfACW"),
                      me.method = "glm",
                      ps.method = "glm",
                      n.fisher = 0L,
                      n.boot = 0L,
                      gamma.select = 0.6,
                      cf.control = list(),
                      max.r = Inf,
                      sig.level = 0.05,
                      small.n.adj = TRUE,
                      n.cores = 1L) {
  
  outcome.type <- match.arg(outcome.type)
  method <- match.arg(method)

  stopifnot(
    "`data.rct` must be provided" = !missing(data.rct) && .isDI(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && .isDI(data.ec),
    "`me.method` must be a character" = .isCharacterVector(me.method, 1L),
    "`ps.method` must be a character" = .isCharacterVector(ps.method, 1L),
    "`n.fisher` must be an integer" = .isIntegerLikeVector(n.fisher, 1L),
    "`n.boot` must be an integer" = .isIntegerLikeVector(n.boot, 1L),
    "`gamma.select` must be a positive scalar numeric" = .isNumericVector(gamma.select, 1L) &&
      gamma.select > 0.0,
    "`max.r` must be a positive scalar numeric" = .isNumericVector(max.r, 1L) &&
      max.r > 0.0,
    "`cf.control` must be a list" = is.vector(cf.control, "list")
  )
  
  n.fisher <- as.integer(n.fisher)
  n.boot <- as.integer(n.boot)
  
  # Shift from default coding of intercept only models as 1 => NULL and
  # NULL => all covariates
  data.rct$mainName <- .adjustModelCoding(data.rct$mainName, colnames(data.rct$X))
  data.rct$contName <- .adjustModelCoding(data.rct$contName, colnames(data.rct$X))
  data.rct$psName <- .adjustModelCoding(data.rct$psName, colnames(data.rct$X))
  data.rct$qName <- .adjustModelCoding(data.rct$qName, colnames(data.rct$X))
  data.rct$cfName <- .adjustModelCoding(data.rct$cfName, colnames(data.rct$X))
  
  data.ec$mainName <- .adjustModelCoding(data.ec$mainName, colnames(data.ec$X))
  data.ec$contName <- .adjustModelCoding(data.ec$contName, colnames(data.ec$X))
  data.ec$psName <- .adjustModelCoding(data.ec$psName, colnames(data.ec$X))
  data.ec$qName <- NULL
  data.ec$cfName <- NULL
  
  # identify a unique response variable name
  response_name <- .newVariableName(colnames(data.rct$X), "Y")
  # identify a unique treatment variable name
  tx_name <- .newVariableName(c(colnames(data.rct$X), response_name), "A")
  
  data.rct$response.name <- response_name
  data.rct$tx.name <- tx_name
  data.ec$response.name <- response_name
  data.ec$tx.name <- tx_name
  
  # verify conformal procedure controls
  cf.control <- .conformalControls(cf.control)
  
  # convert input method string to internal coding
  estFun_class <- switch(method,
                         "NoDiM" = "NoBorrowDiM", 
                         "NoAIPW" = "NoBorrowAIPW",
                         "Naive" = "BorrowNaive", 
                         "OM" = "BorrowOM",
                         "IPW" = "BorrowIPW", 
                         "sIPW" = "BorrowStableIPW", 
                         "CW" = "BorrowCW", 
                         "AIPW" = "BorrowAIPW", 
                         "ACW" = "BorrowACW",
                         "CfAIPW" = "ConformalBorrowAIPW", 
                         "CfACW" = "ConformalBorrowACW")
  
  class(data.rct) <- c(estFun_class, class(data.rct))

  # all non-data inputs required for estimating function methods
  est_args <- list("cf.control" = cf.control,
                   "outcome.type" = outcome.type,
                   "rct.trControl" = append(caret::trainControl(method = "none"), 
                                            list("MoreArgs" = list("method" = me.method))),
                   "ec.trControl" = append(caret::trainControl(method = "none"), 
                                           list("MoreArgs" = list("method" = me.method))),
                   "max.r" = max.r,
                   "small.n.adj" = small.n.adj,
                   "gamma.sel" = gamma.select,
                   "ps.method" = ps.method)

  runtime_est <- system.time(
    result_est <- do.call(what = "estFun", 
                          append(est_args,
                                 list("data.rct" = data.rct,
                                      "data.ec" = data.ec)))
    )[3] |> unname()
  
  runtime_boot <- system.time(
    result_boot <- do.call(".boot",
                           append(est_args,
                                  list("data.rct" = data.rct,
                                       "data.ec" = data.ec,
                                       "est.result" = result_est,
                                       "n.boot" = n.boot,
                                       "n.core" = n.cores,
                                       "sig.level" = sig.level)))
  )[3] |> unname()

  runtime_fisher <- system.time(
    result_fisher <- do.call(".fisher",
                             append(est_args,
                                    list("data.rct" = data.rct,
                                         "data.ec" = data.ec,
                                         "est.result" = result_est,
                                         "n.fisher" = n.fisher,
                                         "n.core" = n.cores)))
  )[3] |> unname()

  data_counts <- c("rct.a1" = sum(data.rct$A),
                   "rct.a0" = sum(data.rct$A == 0L),
                   "rct" = nrow(data.rct$X),
                   "ec" = nrow(data.ec$X))
  res <- list("n" = data_counts)
  res[[method]] <- result_boot
  res[[paste0(method, "+FRT")]] <- result_fisher[c("est", "p.value")]
  res$gamma.select <- gamma.select
  res$id.sel <- result_est$id.sel[[1L]]
  res$times <- c("est" = runtime_est, "boot" = runtime_boot, "fisher" = runtime_fisher)

  class(res) <- c("ecBorrow", class(res))
  attr(res, "method") <- method
  
  res
}