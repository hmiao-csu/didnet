test_that("ptn_bootstrap returns correct structure", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  boot <- ptn_bootstrap(fit, cluster = dat$community, B = 49,
                        verbose = FALSE)

  expect_s3_class(boot, "ptn_boot")
  expect_true(boot$se_boot > 0)
  expect_equal(length(boot$ci_boot), 2)
  expect_true(boot$ci_boot[1] < boot$ci_boot[2])
  expect_equal(boot$B, 49)
  expect_true(boot$n_valid > 0)
  expect_true(boot$elapsed > 0)
  expect_equal(boot$tau_hat, fit$tau_hat)
})

test_that("ptn_bootstrap SE is positive and reasonable", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = TRUE)

  boot <- ptn_bootstrap(fit, cluster = dat$community, B = 99,
                        verbose = FALSE)

  # Bootstrap SE should be in same ballpark as analytical
  ratio <- boot$se_boot / boot$se_analytical
  expect_gt(ratio, 0.2)   # not unreasonably small
  expect_lt(ratio, 5.0)   # not unreasonably large
})

test_that("ptn_bootstrap works with semiparametric", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "semiparametric",
                      ipw = TRUE)

  boot <- ptn_bootstrap(fit, cluster = dat$community, B = 29,
                        verbose = FALSE)

  expect_s3_class(boot, "ptn_boot")
  expect_true(boot$se_boot > 0)
  expect_true(boot$n_valid >= 20)
})

test_that("ptn_bootstrap print works", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)
  boot <- ptn_bootstrap(fit, cluster = dat$community, B = 29,
                        verbose = FALSE)

  expect_output(print(boot), "Bootstrap")
})
