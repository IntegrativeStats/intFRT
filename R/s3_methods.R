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
    "`data.rct` must be provided" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && is.dataInput(data.ec))

  if (!any({c("CfAIPW", "CfACW", "CfAIPIW+FRT", "CfACW+FRT") %in% names(x)})) {
    stop("plot method intended only for Conformal Borrowing.")
  }
  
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
    data.rct$model$outcome <- reformulate(form_as_character, response = form_as_character[2L])
    
    form_as_character <- as.character(data.ec$models$outcome)
    form_as_character[3L] <- gsub(paste0("\\b", attr(data.ec$A, "name"), "\\b"), tx_name, form_as_character[3L])
    data.ec$model$outcome <- reformulate(form_as_character, response = form_as_character[2L])
    
    attr(data.rct$A, "name") <- tx_name
    attr(data.ec$A, "name") <- tx_name
  }
  
  if (x$outcome.type == "bin") return(.plot.bin(x = x, data.rct = data.rct, data.ec = data.ec, ...))
  
  sample_score <- .qhat.BorrowIPW(data.rct, data.ec = data.ec,
                                  ss.regressor = attr(x, "regressors")[["ss"]])

  data.rct$data <- cbind(data.rct$data, score = sample_score[1L:nrow(data.rct$data)])
  data.ec$data <- cbind(data.ec$data, score = sample_score[-c(1L:nrow(data.rct$data))])
  
  data.rct$cfName <- "score"
  preds <- .cfQuantile(train = .subset(data.rct, data.rct$A == 0L), 
                       test = .combine(data.rct, data.ec), 
                       cf.regressor = cf.regressor)

  n_ec <- nrow(data.ec$data)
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

.plot.bin <- function(x, data.rct, data.ec, ...) {
  
  id_sel <- x$id.sel
  
  data_combined <- .combine(data.rct, data.ec)
  data_combined$Y <- c(rep(1L, nrow(data.rct$data)), rep(0L, nrow(data.ec$data)))
  attr(data_combined$Y, "name") <-  attr(data.rct$Y, "name")
  
  fit <- .fitHelper(data.train = data_combined, 
                    regressor = attr(x, "regressors")[["ss"]], 
                    RHS = "ss", 
                    LHS = attr(data.rct$Y, "name"), 
                    comp = FALSE, type = "response")
  sampling_score <- fit$predict(newdata = data_combined, type = "response")
  
  category_rct <- ifelse(data.rct$A == 1L, "RCT Treatment", "RCT control")
  category_ec <- rep("EC (unselected)", nrow(data.ec$data))
  category_ec[id_sel] <- "EC (selected)"
  
  df <- data.frame("Y" = c(data.rct$Y, data.ec$Y),
                   "sampling_score" = sampling_score,
                   "selected" = c(category_rct, category_ec) == "EC (selected)",
                   "category" = factor(c(category_rct, category_ec),
                                       levels = c("EC (selected)", "EC (unselected)", "RCT control", "RCT Treatment")))
  
  df <- df[df$category != "RCT Treatment", ]
  df$Y_shifted <- df$Y  + c(0.00, -0.08, 0.08, 0.0)[unclass(df$category)]

  quantile_df0 <- by(data = df$sampling_score[df$Y == 0L], 
                     INDICES = df$category[df$Y == 0L],
                     FUN = quantile, probs = c(0.025, 0.975), na.rm = TRUE) |> 
    do.call(what = rbind) |> as.data.frame()
  quantile_df0$Y <- 0L
  quantile_df0$category <- rownames(quantile_df0)
  
  quantile_df1 <- by(data = df$sampling_score[df$Y == 1L], 
                     INDICES = df$category[df$Y == 1L],
                     FUN = quantile, probs = c(0.025, 0.975), na.rm = TRUE) |> 
    do.call(what = rbind) |> as.data.frame()
  quantile_df1$Y <- 1L
  quantile_df1$category <- rownames(quantile_df1)
  
  quant <- rbind(quantile_df0, quantile_df1)
  rownames(quant) <- NULL
  quant$category <- factor(quant$category,
                           levels = c("EC (selected)", "EC (unselected)", "RCT control"))
  quant$Y_shifted <- quant$Y + c(0.0, -0.08, 0.08)[unclass(quant$category)]
  
  gg <- ggplot(data = df) +
    geom_rect(
      data = quant, aes(xmin = .data[["2.5%"]], xmax = .data[["97.5%"]],
                        ymin = .data[["Y_shifted"]] -0.03, ymax = .data[["Y_shifted"]] + 0.03, 
                        fill = .data[["category"]]),
      color = NA,
      alpha = 0.2, show.legend = FALSE) +
    geom_point(
      aes(sampling_score, .data[["Y_shifted"]], color = .data[["category"]]), 
      alpha = 0.6, size = 2, 
      position = position_jitter(height = 0.015, width = 0)) +
    geom_smooth(
      data = subset(df, df$category == "RCT control"),
      aes(sampling_score, .data[["Y"]], color = "RCT control"),
      linewidth = 0.6,
      method = "glm",
      method.args = list(family = "binomial"),
      formula = y ~ splines::ns(x, 4),
      se = FALSE) +
    geom_smooth(
      data = subset(df, df$category == "EC (selected)" | df$category == "RCT control"),
      aes(sampling_score, .data[["Y"]], color = "RCT control + EC (selected)"),
      linewidth = 0.6,
      method = "glm",
      method.args = list(family = "binomial"),
      formula = y ~ splines::ns(x, 4),
      se = FALSE) +
    scale_color_manual(
      name = "Group",
      values = c(
        "RCT control" = "#5A5A5A",
        "EC (selected)" = "#00ADFA",
        "EC (unselected)" = "#F8766D",
        "RCT control + EC (selected)" = "#4A5DAB")) +
    scale_fill_manual(
      name = "Group",
      values = c(
        "RCT control" = "#5A5A5A",
        "EC (selected)" = "#00ADFA",
        "EC (unselected)" = "#F8766D",
        "RCT control + EC (selected)" = "#4A5DAB"))  +
    theme_minimal() +
    theme(legend.position = "bottom", legend.direction = "vertical") +
    labs(x = "Sampling Score", 
         y = "Outcome",
         title = "Conformal Selective Borrow")+
    scale_y_continuous(breaks = c(0.0, 1.0))+
    guides(color = guide_legend(nrow = 1),
           shape = guide_legend(nrow = 1))
  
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