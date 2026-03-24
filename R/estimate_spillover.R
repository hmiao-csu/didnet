#' Estimate Spillover Function from Control-Unit First Differences
#'
#' Estimates the spillover function \eqn{f(g)} from first-differenced outcomes
#' of control units using a B-spline sieve with BIC-based knot selection.
#' This is Step 1 of the PTN estimator.
#'
#' @param DY_ctrl Numeric vector of first differences for control units.
#' @param G_ctrl Numeric vector of network exposure for control units.
#' @param f_spec Character: \code{"linear"} for \eqn{f(g) = \gamma g},
#'   or \code{"semiparametric"} for B-spline sieve (default).
#' @param K_max Integer, maximum number of interior knots to consider
#'   in BIC selection (default 8).
#'
#' @return A list with components:
#' \describe{
#'   \item{f_hat}{Function: estimated spillover function, normalized so that
#'     \eqn{\hat{f}(0) = 0}.}
#'   \item{gamma_hat}{Estimated linear spillover coefficient (NA if
#'     semiparametric BIC-selects K > 0).}
#'   \item{K_star}{Selected number of interior knots (0 = linear).}
#'   \item{bic}{BIC of the selected model.}
#'   \item{alpha_hat}{Estimated intercept.}
#'   \item{residuals}{Residuals from the selected model.}
#' }
#'
#' @details
#' The sieve estimator fits
#' \deqn{\Delta Y_i = \alpha + f(G_i) + \varepsilon_i}
#' among control units (\eqn{D_i = 0}) using B-splines of degree 3 with
#' \eqn{K} interior knots placed at quantiles of \eqn{G_i}. The number of
#' knots is selected by BIC over \eqn{K \in \{0, 1, \ldots, K_{\max}\}},
#' where \eqn{K = 0} corresponds to the linear model.
#'
#' @export
estimate_spillover <- function(DY_ctrl, G_ctrl,
                               f_spec = c("semiparametric", "linear"),
                               K_max = 8L) {

  f_spec <- match.arg(f_spec)
  N0 <- length(DY_ctrl)
  stopifnot(length(G_ctrl) == N0, N0 >= 10)

  if (f_spec == "linear") K_max <- 0L
  K_max <- min(K_max, max(1L, floor(sqrt(N0)) - 4L))

  G_range <- range(G_ctrl)
  B_knots <- c(max(0, G_range[1] - 0.01), G_range[2] + 0.01)

  best_bic <- Inf
  best_K   <- 0L
  best_fit <- NULL

  for (K in 0:K_max) {
    if (K == 0) {
      X <- cbind(1, G_ctrl)
    } else {
      knots <- stats::quantile(
        G_ctrl, probs = seq(0, 1, length.out = K + 2)[-c(1, K + 2)]
      )
      B <- splines::bs(G_ctrl, knots = knots, degree = 3,
                        Boundary.knots = B_knots, intercept = FALSE)
      X <- cbind(1, B)
    }

    p_k <- ncol(X)
    if (p_k >= N0 - 2) next

    fit <- tryCatch({
      beta <- solve(crossprod(X), crossprod(X, DY_ctrl))
      fitted_vals <- as.numeric(X %*% beta)
      rss <- sum((DY_ctrl - fitted_vals)^2)
      bic <- N0 * log(rss / N0) + p_k * log(N0)
      list(beta = beta, bic = bic, K = K, fitted = fitted_vals,
           knots = if (K > 0) knots else NULL,
           B_knots = B_knots)
    }, error = function(e) NULL)

    if (!is.null(fit) && fit$bic < best_bic) {
      best_bic <- fit$bic
      best_K   <- K
      best_fit <- fit
    }
  }

  if (is.null(best_fit)) {
    stop("All sieve models failed. Check data.")
  }

  # Build f_hat function
  alpha_hat <- best_fit$beta[1]
  residuals <- DY_ctrl - best_fit$fitted

  if (best_K == 0) {
    gamma_hat <- best_fit$beta[2]
    f_hat <- function(g) gamma_hat * g
  } else {
    beta_sieve <- best_fit$beta
    knots_sel  <- best_fit$knots
    bk         <- best_fit$B_knots
    gamma_hat  <- NA_real_

    f_hat_raw <- function(g) {
      g_clamped <- pmin(pmax(g, bk[1]), bk[2])
      B_new <- splines::bs(g_clamped, knots = knots_sel, degree = 3,
                            Boundary.knots = bk, intercept = FALSE)
      X_new <- cbind(1, B_new)
      as.numeric(X_new %*% beta_sieve)
    }
    f0 <- f_hat_raw(0)
    f_hat <- function(g) f_hat_raw(g) - f0
  }

  list(
    f_hat     = f_hat,
    gamma_hat = gamma_hat,
    K_star    = best_K,
    bic       = best_bic,
    alpha_hat = alpha_hat,
    residuals = residuals,
    knots     = best_fit$knots,
    B_knots   = best_fit$B_knots,
    beta      = best_fit$beta
  )
}
