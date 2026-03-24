#' didnet: Difference-in-Differences with Network Spillovers
#'
#' Implements the pre-treatment network (PTN) estimator for
#' difference-in-differences designs with endogenous network spillovers.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{ptn_estimate}}}{Estimate the direct ATT corrected for
#'     network spillovers (Steps 1--4 of the PTN estimator).}
#'   \item{\code{\link{ptn_bootstrap}}}{Pairs cluster bootstrap for inference
#'     (Proposition 8).}
#'   \item{\code{\link{ptn_sensitivity}}}{Sensitivity analysis with
#'     breakdown frontier (Propositions 4--5).}
#'   \item{\code{\link{estimate_spillover}}}{Estimate the spillover function
#'     \eqn{f(g)} via B-spline sieve (Step 1).}
#'   \item{\code{\link{network_hac_variance}}}{Network HAC variance estimator
#'     (Proposition 6).}
#' }
#'
#' @section References:
#' Miao, H., Wang, H., and Kokoszka, P. (2026). "Difference-in-Differences
#' with Endogenous Network Spillovers: Identification and Estimation in
#' Financial Networks." Working paper, Colorado State University.
#'
#' @docType package
#' @name didnet-package
NULL
