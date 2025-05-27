#' Fit the outcome using the provided model
#' 
#' @noRd
#' @param data.train A dataInput object. The training data.
#' @param data.test A dataInput object. The prediction data.
#' @param outcome.type A character indicating if outcome is continuous (cont)
#'   or binary (bin)
#' @param trControl A list object. The control list for caret. Expected to
#'   have additional element "MoreArgs" specifying at a minimum the method
#'   for regression or classification. Typically will include "family".
#' @param outcome.name A character object. The element of data.train/data.test
#'   containing the response variable.
#' @param model.name A character object. The element of data.train/data.test
#'   containing the model specification.
#' @param comp A logical object. If TRUE, complement I(1-A) models are allowed.
#' @param ... Ignored.
#' 
#' @returns A list with elements outcome.hat: the predicted outcome using the
#'   provided test data; df: the degrees of freedom; fit: the fit value object
#' 
#' @importFrom caret predict.train train
#' @import stats
#' @keywords internal
.fitWithCaret_1model <- function(data.train, 
                                 data.test, 
                                 outcome.type, 
                                 trControl, 
                                 outcome.name,
                                 model.name, 
                                 comp = FALSE, ...) {

  stopifnot(
    "`data.train` must be a dataInput object" = !missing(data.train) && 
      .isDIProcessed(data.train),
    "`data.test` must be a dataInput object" = !missing(data.test) && 
      .isDIProcessed(data.test),
    "`outcome.type` must be one of cont/bin" = !missing(outcome.type) &&
      .isCharacterVector(outcome.type, 1L) && outcome.type %in% c("cont", "bin"),
    "`trControl` must be a list" = !missing(trControl) && 
      is.vector(trControl, mode = "list"),
    "`outcome.name` must be a character vector" = !missing(outcome.name) && 
      .isCharacterVector(outcome.name, 1L),
    "`model.name` must be a character vector" = !missing(model.name) && 
      .isCharacterVector(model.name, 1L),
    "`comp` must be a logical object" = .isLogicalVector(comp, 1L)
  )

  # creating a data.frame object from the training data
  df <- as.data.frame(data.train$X)
  df[[data.train$response.name]] <- data.train$Y
  df[[data.train$tx.name]] <- factor(data.train$A)

  # ensure that caret can handle intercept only models. The NA
  # values of the coefficients do not cause issue
  form <- paste(data.train[[outcome.name]], "~", 
                ifelse(is.null(data.train[[model.name]]), "-1 + XXXX1111",
                       paste(data.train[[model.name]], collapse = " + "))) |> 
    stats::as.formula()
  
  # allowing for more complicated models in the A=0 subset
  if (comp) {
    # when this is allowed (comp == TRUE) check if a complement
    # model was specified in the dataInput step (element complement == TRUE)
    if (!is.null(data.train$complement) & data.train$complement) {
      # define the complement treatment variable [I(1-A)]
      txName <- paste("I(1-(unclass(", data.train$txName,")-1)")
      # Concatenate with contrast component to define A=0 model
      added_componet <-  paste(paste(txName, data.train$contName, sep = ":"),
                               collapse = "+")
      # update formula with new terms
      form <- stats::update.formula(form, paste(".~. + ", added_componet))
    }
  }

  if (is.null(data.train[[model.name]])) {
    # Have to fool caret sometimes for the intercept only models
    df$XXXX1111 <- 1.0
  }

  args <- list("form" = form,
               "data" = df)
  args <- c(args, trControl$MoreArgs)

  trControl$MoreArgs <- NULL
  if (args$method %in% c("lm", "glm")) {
    # Caret is significantly slower than just calling lm/glm straight
    # It is hard coded that only method = "none" is allowed in the
    # trControl object, so this will yield equivalent results
    func <- args$method
    args$method <- NULL
    names(args)[1L] <- "formula"
    
    args <- args[names(args) %in% names(formals(func))]

    fit_outcome <- tryCatch(
      withCallingHandlers(
        do.call(func, args),
        warning = function(w) {
          warning("warnings generated during ", func, " training\n\t", 
                  conditionMessage(w), call. = FALSE)
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        stop("error encountered in ", func, " training\n\t", 
             e$message, call. = FALSE)
      })

    dof <- sum(!is.na(stats::coef(fit_outcome)))
  } else {
    if (outcome.type == "bin") 
      args$data[[data.train$response.name]] <- factor(args$data[[data.train$response.name]])
    
    args$trControl = trControl

    fit_outcome <- tryCatch(
      withCallingHandlers(
        do.call(caret::train, args),
        warning = function(w) {
          warning("warnings generated during caret training\n\t", 
                  conditionMessage(w), call. = FALSE)
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        stop("error encountered in caret::train()\n\t", 
             e$message, call. = FALSE)
      })
    dof <- sum(!is.na(stats::coef(fit_outcome$finalModel)))
  }
  
  # create data.frame object for testing set
  df_test <- as.data.frame(data.test$X)
  df_test[[data.train$response.name]] <- data.test$Y
  df_test[[data.train$tx.name]] <- data.test$A
  
  if (is.null(data.train[[model.name]])) {
    # Have to fool caret sometimes for the intercept only models
    df_test$XXXX1111 <- 1.0
  }
  if (inherits(fit_outcome, "glm") || inherits(fit_outcome, "lm")) {
    outcome_hat <- stats::predict(fit_outcome, newdata = df_test, type = "response")
  } else {
    outcome_hat <- caret::predict.train(fit_outcome, newdata = df_test, 
                                        type = ifelse(outcome.type == "cont", "raw", "prob"))
  }
  if (!is.null(ncol(outcome_hat))) outcome_hat <- outcome_hat[, ncol(outcome_hat)]
  names(outcome_hat) <- NULL

  list("outcome.hat" = outcome_hat, "df" = dof, "fitted.values" = unname(stats::fitted.values(fit_outcome)))

}