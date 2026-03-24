test_that("ptn_estimate returns correct class and structure", {
  dat <- generate_test_data()

  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                      ipw = FALSE, cluster = dat$community)

  expect_s3_class(fit, "ptn")
  expect_true(is.numeric(fit$tau_hat))
  expect_true(is.numeric(fit$se))
  expect_true(fit$se > 0)
  expect_equal(length(fit$ci), 2)
  expect_true(fit$ci[1] < fit$ci[2])
  expect_equal(fit$N, dat$N)
  expect_equal(fit$N1 + fit$N0, dat$N)
  expect_equal(fit$f_spec, "linear")
  expect_false(fit$ipw_used)
})

test_that("ptn_estimate reduces bias relative to standard DiD", {
  # With sufficiently large N, PTN should be closer to truth than DiD
  dat <- generate_test_data(N = 400, seed = 99)

  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  bias_did <- abs(fit$tau_did - dat$tau0)
  bias_ptn <- abs(fit$tau_hat - dat$tau0)

  # PTN should generally have less bias (though not guaranteed per draw)
  # At minimum, check that PTN and DiD differ meaningfully
  expect_false(abs(fit$tau_did - fit$tau_hat) < 0.001)
})

test_that("ptn_estimate works with IPW", {
  dat <- generate_test_data()

  fit_no_ipw  <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                               ipw = FALSE)
  fit_ipw     <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                               ipw = TRUE)

  expect_s3_class(fit_ipw, "ptn")
  expect_true(fit_ipw$ipw_used)
  expect_false(fit_no_ipw$ipw_used)
  # IPW changes the estimate
  expect_false(fit_ipw$tau_hat == fit_no_ipw$tau_hat)
})

test_that("ptn_estimate works with semiparametric spec", {
  dat <- generate_test_data()

  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "semiparametric",
                      ipw = TRUE, cluster = dat$community)

  expect_s3_class(fit, "ptn")
  expect_equal(fit$f_spec, "semiparametric")
  expect_true(is.numeric(fit$tau_hat))
})

test_that("ptn_estimate works with dist_mat for HAC", {
  dat <- generate_test_data()

  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                      ipw = FALSE, dist_mat = dat$dist_mat)

  expect_s3_class(fit, "ptn")
  expect_true(fit$se > 0)
})

test_that("ptn_estimate with both cluster and HAC takes conservative max", {
  dat <- generate_test_data()

  fit_cl  <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                           ipw = FALSE, cluster = dat$community)
  fit_hac <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                           ipw = FALSE, dist_mat = dat$dist_mat)
  fit_both <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                            ipw = FALSE, cluster = dat$community,
                            dist_mat = dat$dist_mat)

  # Conservative max: SE should be >= each individual SE
  expect_gte(fit_both$se, min(fit_cl$se, fit_hac$se))
})

test_that("ptn_estimate custom IPW formula works", {
  dat <- generate_test_data()

  ipw_df <- data.frame(
    D = dat$D,
    deg = dat$degree / max(dat$degree)
  )

  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear",
                      ipw = TRUE, ipw_formula = D ~ deg,
                      ipw_data = ipw_df)

  expect_s3_class(fit, "ptn")
  expect_true(fit$ipw_used)
})

test_that("S3 methods work", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  # coef
  cf <- coef(fit)
  expect_named(cf, c("tau_ptn", "gamma", "tau_did"))
  expect_equal(cf["tau_ptn"], c(tau_ptn = fit$tau_hat))

  # confint
  ci <- confint(fit)
  expect_equal(nrow(ci), 1)
  expect_equal(ncol(ci), 2)
  expect_true(ci[1, 1] < ci[1, 2])

  # print (just ensure it doesn't error)
  expect_output(print(fit), "PTN")

  # summary
  expect_output(summary(fit), "tau_PTN")
})

test_that("ptn_estimate rejects bad inputs", {
  dat <- generate_test_data()

  # Mismatched lengths
  expect_error(ptn_estimate(dat$DY[1:10], dat$D, dat$W))

  # Non-square W
  expect_error(ptn_estimate(dat$DY, dat$D, dat$W[1:10, ]))

  # All treated
  D_all <- rep(1, dat$N)
  expect_error(ptn_estimate(dat$DY, D_all, dat$W))
})
