#' Sensitivity Analysis for PTN Estimator
#'
#' Computes identified sets for the total ATT under network evolution
#' uncertainty (\eqn{\delta}) and spillover instability (\eqn{\eta}),
#' following Propositions 4--5 of Miao, Wang, and Kokoszka (2026).
#'
#' @param object A fitted \code{"ptn"} object from \code{\link{ptn_estimate}}.
#' @param delta_hat Calibrated exposure-shift tolerance (scalar). Typically
#'   the mean quarterly change in \eqn{G_i} from pre-treatment data.
#' @param eta_hat Calibrated spillover instability (scalar, optional).
#'   Typically the out-of-sample prediction error of \eqn{\gamma} from
#'   a placebo exercise.
#' @param delta_multiples Numeric vector of multiples of \code{delta_hat}
#'   at which to evaluate bounds (default \code{c(1, 2, 3, 5)}).
#' @param delta_grid_n Integer: number of grid points for fine delta grid
#'   (default 500).
#'
#' @return A list of class \code{"ptn_sensitivity"} with components:
#' \describe{
#'   \item{bounds}{Data frame with columns: \code{delta}, \code{tau_L},
#'     \code{tau_U}, \code{width}, \code{excludes_zero}.}
#'   \item{breakdown_delta}{Breakdown value: smallest \eqn{\delta} at which
#'     the identified set includes zero.}
#'   \item{breakdown_ratio}{Ratio \eqn{\bar{\delta} / \hat{\delta}}.}
#'   \item{calibrated}{Data frame of bounds at \code{delta_multiples}.}
#'   \item{delta_hat}{The calibrated value.}
#'   \item{eta_hat}{The calibrated eta value (if provided).}
#'   \item{tau_hat}{Point estimate from the original fit.}
#' }
#'
#' @details
#' Under Assumption 4, the total ATT satisfies
#' \deqn{\tau_{\mathrm{total}} \in [\tau_L(\delta), \tau_U(\delta)]}
#' where the bounds are computed by evaluating the worst-case exposure
#' shift of magnitude \eqn{\delta} applied to each treated unit's network
#' position.
#'
#' The breakdown value \eqn{\bar{\delta}} is the smallest \eqn{\delta}
#' at which the identified set first includes zero. This is analogous
#' to the Rambachan and Roth (2023) sensitivity parameter.
#'
#' @seealso \code{\link{ptn_estimate}}, \code{\link{ptn_bootstrap}}
#'
#' @export
ptn_sensitivity <- function(object,
                            delta_hat,
                            eta_hat = NULL,
                            delta_multiples = c(1, 2, 3, 5),
                            delta_grid_n = 500L) {

  stopifnot(inherits(object, "ptn"))
  stopifnot(delta_hat > 0)

  tau_hat   <- object$tau_hat
  gamma_hat <- object$gamma_hat
  f_hat     <- object$spillover$f_hat
  D         <- object$D
  G         <- object$G

  treat <- which(D == 1)
  N1 <- length(treat)
  G_treat <- G[treat]

  # ── Build delta grid ──────────────────────────────────────────────────
  delta_max <- min(1, max(10 * delta_hat, 0.5))
  delta_grid <- sort(unique(c(
    seq(0, delta_max, length.out = delta_grid_n),
    delta_hat * delta_multiples
  )))

  # ── Compute bounds at each delta ──────────────────────────────────────
  compute_bounds_at_delta <- function(delta) {
    # For each treated unit, f(G_i + delta) - f(G_i) and f(G_i - delta) - f(G_i)
    G_hi <- pmin(G_treat + delta, 1)
    G_lo <- pmax(G_treat - delta, 0)

    shift_hi <- f_hat(G_hi) - f_hat(G_treat)
    shift_lo <- f_hat(G_lo) - f_hat(G_treat)

    # Worst case: each unit's shift contributes to widening the bounds
    max_shift <- pmax(shift_hi, shift_lo)
    min_shift <- pmin(shift_hi, shift_lo)

    tau_U <- tau_hat + mean(max_shift)
    tau_L <- tau_hat + mean(min_shift)

    # Ensure tau_L <= tau_U
    if (tau_L > tau_U) {
      tmp <- tau_L; tau_L <- tau_U; tau_U <- tmp
    }

    c(tau_L = tau_L, tau_U = tau_U)
  }

  bounds_mat <- t(sapply(delta_grid, compute_bounds_at_delta))
  bounds <- data.frame(
    delta = delta_grid,
    tau_L = bounds_mat[, "tau_L"],
    tau_U = bounds_mat[, "tau_U"],
    width = bounds_mat[, "tau_U"] - bounds_mat[, "tau_L"],
    excludes_zero = !(bounds_mat[, "tau_L"] <= 0 & bounds_mat[, "tau_U"] >= 0)
  )

  # ── Breakdown delta ───────────────────────────────────────────────────
  includes_zero <- which(!bounds$excludes_zero)
  breakdown_delta <- if (length(includes_zero) > 0) {
    bounds$delta[includes_zero[1]]
  } else {
    Inf
  }
  breakdown_ratio <- breakdown_delta / delta_hat

  # ── Calibrated bounds at requested multiples ──────────────────────────
  calib_rows <- lapply(delta_multiples, function(k) {
    d <- k * delta_hat
    idx <- which.min(abs(delta_grid - d))
    data.frame(
      multiple = k,
      delta = bounds$delta[idx],
      tau_L = bounds$tau_L[idx],
      tau_U = bounds$tau_U[idx],
      width = bounds$width[idx],
      excludes_zero = bounds$excludes_zero[idx]
    )
  })
  calibrated <- do.call(rbind, calib_rows)

  # ── Output ────────────────────────────────────────────────────────────
  out <- list(
    bounds          = bounds,
    breakdown_delta = breakdown_delta,
    breakdown_ratio = breakdown_ratio,
    calibrated      = calibrated,
    delta_hat       = delta_hat,
    eta_hat         = eta_hat,
    tau_hat         = tau_hat,
    gamma_hat       = gamma_hat,
    f_hat           = f_hat
  )

  class(out) <- "ptn_sensitivity"
  out
}


#' @export
print.ptn_sensitivity <- function(x, digits = 4, ...) {
  cat("PTN Sensitivity Analysis (delta-bounds)\n")
  cat("========================================\n\n")
  cat(sprintf("  tau_PTN (point estimate): %.*f\n", digits, x$tau_hat))
  cat(sprintf("  delta_hat (calibrated):   %.*f\n", digits, x$delta_hat))
  cat(sprintf("  Breakdown delta:          %.*f  (%.1fx delta_hat)\n\n",
              digits, x$breakdown_delta, x$breakdown_ratio))

  cat("  Identified sets at calibrated multiples:\n")
  cat(sprintf("  %8s  %24s  %8s  %s\n",
              "k*d_hat", "Identified set", "Width", "Excl. 0?"))
  cat(sprintf("  %s\n", strrep("-", 55)))
  for (i in seq_len(nrow(x$calibrated))) {
    r <- x$calibrated[i, ]
    cat(sprintf("  %4dx      [%8.*f, %8.*f]  %8.*f  %s\n",
                r$multiple,
                digits, r$tau_L, digits, r$tau_U,
                digits, r$width,
                ifelse(r$excludes_zero, "Yes", "No")))
  }
  invisible(x)
}
