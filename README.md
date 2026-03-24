# didnet: Difference-in-Differences with Network Spillovers

<!-- badges: start -->
[![R-CMD-check](https://github.com/hmiao-csu/didnet/workflows/R-CMD-check/badge.svg)](https://github.com/hmiao-csu/didnet/actions)
<!-- badges: end -->

**didnet** implements the pre-treatment network (PTN) estimator for
difference-in-differences designs where treated and control units are
connected through a network. The standard DiD estimator is biased in
these settings because control outcomes are contaminated by spillover
effects. The PTN estimator corrects for this bias.

## Installation

```r
# Install from GitHub
devtools::install_github("hmiao-csu/didnet")
```

## Quick Start

```r
library(didnet)

# Inputs:
#   DY  = first-differenced outcome (Y_post - Y_pre), length N
#   D   = treatment indicator (0/1), length N
#   W   = N x N row-normalized pre-treatment network

# Step 1: Estimate
fit <- ptn_estimate(DY, D, W, f_spec = "semiparametric", ipw = TRUE)
print(fit)

# Step 2: Bootstrap inference
boot <- ptn_bootstrap(fit, cluster = community, B = 999)
print(boot)

# Step 3: Sensitivity analysis
sens <- ptn_sensitivity(fit, delta_hat = 0.063)
print(sens)
```

## What it does

The PTN estimator proceeds in four steps:

1. **Estimate spillovers**: Fit a semiparametric spillover function
   *f(g)* from control-unit first differences using B-spline sieve
   regression with BIC-based knot selection.

2. **De-spillover controls**: Subtract estimated spillover effects from
   control outcomes: *Ỹ_i = Y_i − f̂(G_i)* for *D_i = 0*.

3. **IPW reweighting**: Estimate propensity scores on network position
   and apply inverse-probability weights to address trend divergence
   bias.

4. **Network-adjusted DiD**: Compute the weighted DiD on de-spillovered
   outcomes to recover the direct ATT.

## Key functions

| Function | Description |
|---|---|
| `ptn_estimate()` | Main estimator (Steps 1–4) |
| `ptn_bootstrap()` | Pairs cluster bootstrap (Proposition 8) |
| `ptn_sensitivity()` | δ-sensitivity analysis with breakdown frontier |
| `estimate_spillover()` | Step 1: B-spline sieve for *f(g)* |
| `network_hac_variance()` | Network HAC variance estimator |

## Methodology

See: Miao, H., Wang, H., and Kokoszka, P. (2026). "Difference-in-Differences
with Endogenous Network Spillovers: Identification and Estimation in Financial
Networks." Working paper, Colorado State University.

## License

MIT
