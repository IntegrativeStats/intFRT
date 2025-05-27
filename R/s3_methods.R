#' @describeIn ec_borrow Selected vs. Not-Selected External Controls
#' @param x An object of class ecBorrow as returned by 'ec_borrow()'.
#' @param y Ignored.
#' @param cf.method The regression tools. Must be one of 'rf' (uses grf::quantile_forest) or 
#'     'rq' (uses quantreg::rq).
#' @param ... Ignored.
#' @import quantreg
#' @import ggplot2
#' @export
plot.ecBorrow <- function(x, y, data.rct, data.ec, cf.method = "rq", ...) {
  
  stopifnot(
    "`data.rct` must be provided" = !missing(data.rct) && .isDI(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && .isDI(data.ec))

  if (!any({c("CfAIPW", "CfACW", "CfAIPIW+FRT", "CfACW+FRT") %in% names(x)})) {
    stop("plot method intended only for Conformal Borrowing.")
  }
  
  data.rct <- .processDataInput(data.rct, response.name = "Y", treatment.name = "A")
  data.ec <- .processDataInput(data.ec, response.name = data.rct$response.name, 
                               treatment.name = data.rct$tx.name)
  
  if (data.rct$response.name != data.ec$response.name) {
    # identify a unique response variable name
    response_name <- .newVariableName(c(colnames(data.rct$X), colnames(data.ec$X)), "Y")
    data.rct$response.name <- response_name
    data.ec$response.name <- response_name
  }
  
  if (data.rct$tx.name != data.ec$tx.name) {
    # identify a unique treatment variable name
    tx_name <- .newVariableName(c(colnames(data.rct$X), colnames(data.ec$X), response_name), "A")
    data.rct$tx.name <- tx_name
    data.ec$tx.name <- tx_name
  }

  sample_score <- .qhat.BorrowIPW(data.rct, data.ec = data.ec)
  print(length(sample_score))
  
  data.rct$X <- cbind(data.rct$X, score = sample_score[1L:nrow(data.rct$X)])
  data.ec$X <- cbind(data.ec$X, score = sample_score[-c(1L:nrow(data.rct$X))])
  
  data.rct$cfName <- "score"
  preds <- .cfQuantile(train = .subset(data.rct, data.rct$A == 0L), 
                       test = .combine(data.rct, data.ec), 
                       method = cf.method, tau = 0.05)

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
    scale_color_manual(values = c("2" = "#5A5A5A", "0" = "#00ADFA", "1" = "#F8766D"),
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