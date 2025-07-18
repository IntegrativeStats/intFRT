#' @describeIn ec_borrow Selected vs. Not-Selected External Controls
#' @param x An object of class ecBorrow as returned by 'ec_borrow()'.
#' @param y Ignored.
#' @param cf.regressor The conformal score Regressor object. 
#'   Must be one of type = 'grf' (uses grf::quantile_forest) or 
#'     type = 'rq' (uses quantreg::rq).
#' @param ... Ignored.
#' @import quantreg
#' @import ggplot2
#' @importFrom stats reformulate
#' @export
plot.ecBorrow <- function(x, y, data.rct, data.ec, 
                          cf.regressor = Regressor("grf", list("quantiles" = 0.05)), ...) {
  
  stopifnot(
    "`data.rct` must be provided" = !missing(data.rct) && .isDI(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && .isDI(data.ec))

  if (!any({c("CfAIPW", "CfACW", "CfAIPIW+FRT", "CfACW+FRT") %in% names(x)})) {
    stop("plot method intended only for Conformal Borrowing.")
  }
  
  if (attr(data.rct$Y, "name") != attr(data.ec$Y, "name")) {
    # identify a unique response variable name
    response_name <- .newVariableName(c(colnames(data.rct$X), colnames(data.ec$X)), "Y")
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
    tx_name <- .newVariableName(c(colnames(data.rct$X), colnames(data.ec$X), response_name), "A")
    
    # update ps models to use new common tx name
    data.rct$models$ps <- stats::reformulate(termlabels = deparse(data.rct$models$ps[[3L]]), 
                                             response = tx_name)
    data.ec$models$ps <- stats::reformulate(termlabels = deparse(data.ec$models$ps[[3L]]), 
                                            response = tx_name)
    
    # update outcome models to use new common tx name
    form_as_character <- as.character(data.rct$models$outcome)
    form_as_character[3L] <- gsub(paste0("\\b", attr(data.rct$A, "name"), "\\b"), tx_name, form_as_character[3L])
    data.rct$model$outcome <- reformulate(form_as_character, response = form_as_character[2L])
    
    form_as_character <- as.character(data.ec$models$outcome)
    form_as_character[3L] <- gsub(paste0("\\b", attr(data.ec$A, "name"), "\\b"), tx_name, form_as_character[3L])
    data.ec$model$outcome <- reformulate(form_as_character, response = form_as_character[2L])
    
    attr(data.rct$A, "name") <- tx_name
    attr(data.ec$A, "name") <- tx_name
  }
  
  sample_score <- .qhat.BorrowIPW(data.rct, data.ec = data.ec,
                                  ss.regressor = attr(x, "regressors")[["ss"]])

  data.rct$X <- cbind(data.rct$X, score = sample_score[1L:nrow(data.rct$X)])
  data.ec$X <- cbind(data.ec$X, score = sample_score[-c(1L:nrow(data.rct$X))])
  
  data.rct$cfName <- "score"
  preds <- .cfQuantile(train = .subset(data.rct, data.rct$A == 0L), 
                       test = .combine(data.rct, data.ec), 
                       cf.regressor = cf.regressor)

  n_ec <- nrow(data.ec$X)
  selected_ec <- integer(n_ec)
  if (length(x$id.sel) > 0L) selected_ec[x$id.sel] <- 1L
  
  data_plot <- data.frame("Type" = factor(c(data.rct$A + 2L, selected_ec)),
                          "Y" = c(data.rct$Y, data.ec$Y),
                          "score" = sample_score,
                          "pred025" = preds[, 1L],
                          "pred975" = preds[, 2L])
  
  # Plot results
  gg <- ggplot(subset(data_plot, data_plot$Type != "3")) +
    geom_ribbon(aes(.data[["score"]], ymin = .data[["pred025"]], ymax = .data[["pred975"]]),
                fill = "grey80", alpha = 0.5) +
    geom_point(aes(.data[["score"]], .data[["Y"]], color = .data[["Type"]])) +
    scale_color_manual(values = c("2" = "#5A5A5A", "1" = "#00ADFA", "0" = "#F8766D"),
                       labels = c("2" = "RCT control", "0" = "EC (unselected)", "1" = "EC (selected)")) +
    xlab("Sampling Score") + ylab("Y") +
    theme_minimal()
  gg
}


#' @describeIn ec_borrow Print results
#' @param x An object of class ecBorrow as returned by 'ec_borrow()'.
#' @importFrom tibble tibble
#' @export
print.ecBorrow <- function(x, ...) {
  method <- attr(x, "method")
  if (is.vector(x[[method]]$p.value)) x[[method]]$p.value <- matrix(x[[method]]$p.value, nrow = 1L)

  res_tibble <- tibble(
    tau = names(x[[method]]$tau.hat),
    tau.hat = x[[method]]$tau.hat,
    sd.hat = x[[method]]$sd.hat,
    ci.lower = if(is.vector(x[[method]]$ci)) { x[[method]]$ci[1L] } else { x[[method]]$ci[, 1L] },
    ci.upper = if(is.vector(x[[method]]$ci)) { x[[method]]$ci[2L] } else { x[[method]]$ci[, 2L] },
#    p.value.lower = x[[method]]$p.value[, 1L],
    p.value = x[[method]]$p.value[, 2L],
#    p.value.upper = x[[method]]$p.value[, 3L],
    n.sel = x[[method]]$n.sel,
    ess.sel = x[[method]]$ess.sel,
#    FRT_p.value.lower = x[[paste0(method, "+FRT")]]$p.value[, "lower"],
    FRT_p.value = x[[paste0(method, "+FRT")]]$p.value[, "est"],
#    FRT_p.value.upper = x[[paste0(method, "+FRT")]]$p.value[, "upper"]
  )
  print(res_tibble)
}