#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param prob.a1 A scalar numeric.
#' @param Y.hat A numeric vector.
#'
#' @returns A numeric vector of length n.rct + n.ec
#' 
#' @include dataInput.R stopTests.R
#' @keywords internal
.d1 <- function(data.rct, data.ec, prob.a1, Y.hat) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) & is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) & is.dataInput(data.ec),
    "`prob.a1` must be a numeric vector" = !missing(prob.a1) && 
      .isNumericVector(prob.a1, nrow(data.rct$data) + nrow(data.ec$data)),
    "`Y.hat` must be a numeric vector" = !missing(Y.hat) && 
      .isNumericVector(Y.hat, nrow(data.rct$data))
  )
  
  n_rct <- nrow(data.rct$data)
  n_ec <- nrow(data.ec$data)
  n_all <- n_rct + n_ec
  
  c(n_all / n_rct * {Y.hat + data.rct$A / prob.a1[seq_len(n_rct)] * {data.rct$Y - Y.hat}}, 
    rep(0.0, n_ec))
}

.ess <- function (w) {
  sum(w, na.rm = TRUE)^2 / sum(w^2, na.rm = TRUE)
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param prob.a1 A scalar numeric.
#' @param stable A logical.
#' @param Y.hat A numeric vector.
#'
#' @returns A numeric vector of length n.rct + n.ec
#' 
#' @include calculateR.R dataInput.R qhat.R stopTests.R
#' @keywords internal
.d0 <- function(data.rct, data.ec, prob.a1, stable, Y.hat, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) & is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) & is.dataInput(data.ec),
    "`prob.a1` must be a scalar numeric" = !missing(prob.a1) && 
      .isNumericVector(prob.a1, nrow(data.rct$data) + nrow(data.ec$data)),
    "`stable` must be a logical" = !missing(stable) && .isLogicalVector(stable, 1L),
    "`Y.hat` must be a numeric vector" = !missing(Y.hat) && 
      .isNumericVector(Y.hat, nrow(data.rct$data) + nrow(data.ec$data))
  )
  n_rct <- nrow(data.rct$data)
  n_ec <- nrow(data.ec$data)
  n_all <- n_rct + n_ec
  
  if (n_ec > 0L) {
    r <- .calculateR(data.rct = data.rct, data.ec = data.ec, ...)
    
    qhat <- .qhat(data.rct = data.rct, data.ec = data.ec, ...)  
  } else {
    r <- 0.0
    qhat <- rep(1.0, n_rct)
  }

  w0 <- qhat * c({1.0 - data.rct$A}, rep(r, n_ec)) / {qhat * {1.0 - prob.a1[seq_len(n_all)]} + r}
  if (stable) w0 <- w0 / sum(w0) * n_rct

  d0 <- n_all / n_rct * w0 * {c(data.rct$Y, data.ec$Y) - Y.hat}
  d0[seq_len(n_rct)] <- d0[seq_len(n_rct)] + n_all / n_rct * Y.hat[seq_len(n_rct)]
  attr(d0, "ESS") <- .ess(w0)
  d0
}

.estOfInterest <- function(d1, d0, outcome.type) {

  d1_hat <- mean(d1)
  d0_hat <- mean(d0)
  
  if (outcome.type == "cont") {
    tau_hat <- d1_hat - d0_hat
  } else {
    tau_hat <- c("RD" = d1_hat - d0_hat,
                 "RR" = d1_hat / {d0_hat + 1e-12},
                 "OR" = {d1_hat / {(1.0 - d1_hat) + 1e-12}} / {d0_hat / {(1.0 - d0_hat) + 1e-12}})
  }
  tau_hat
}

.seOfInterest <- function(d1, d0, tau.hat, n.rct, n.ec) {

  S <- c(rep(1.0, n.rct), rep(0.0, n.ec)) * (n.rct + n.ec) / n.rct
  if (length(tau.hat) == 1L) {
    se <- sum({d1 - d0 - S * tau.hat}^2) |> sqrt()
  } else {
    d1_hat <- mean(d1)
    d0_hat <- mean(d0)

    se_i <- cbind("RD" = d1 - d0 - S * tau.hat[1L],
                  "RR" = {d1 - d0 * tau.hat[2L]} / {d0_hat + 1e-12},
                  "OR" = (1.0 - d0_hat) / {d0_hat + 1e-12} * {
                    {d1 - S * d1_hat} / {{1.0 - d1_hat}^2 + 1e-12} - 
                      {d0 - S * d0_hat} / {{1.0 - d0_hat}^2 + 1e-12} * tau.hat[3L]})
    se <- apply(se_i, 2L, function(x) sum({x - mean(x)}^2)) |> sqrt()
    
  }
  se
}