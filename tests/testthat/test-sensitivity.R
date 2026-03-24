test_that("ptn_sensitivity returns correct structure", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  expect_s3_class(sens, "ptn_sensitivity")
  expect_true(is.data.frame(sens$bounds))
  expect_true(nrow(sens$bounds) > 100)
  expect_named(sens$bounds,
               c("delta", "tau_L", "tau_U", "width", "excludes_zero"))
  expect_true(is.data.frame(sens$calibrated))
  expect_equal(nrow(sens$calibrated), 4)  # default 4 multiples
  expect_true(is.numeric(sens$breakdown_delta))
  expect_true(sens$breakdown_delta > 0)
  expect_equal(sens$delta_hat, 0.05)
  expect_equal(sens$tau_hat, fit$tau_hat)
})

test_that("ptn_sensitivity bounds widen with delta", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  widths <- sens$bounds$width
  # Width should generally increase with delta (monotonic or near-monotonic)
  # Check at multiples
  w1 <- sens$calibrated$width[sens$calibrated$multiple == 1]
  w3 <- sens$calibrated$width[sens$calibrated$multiple == 3]
  expect_gt(w3, w1)
})

test_that("ptn_sensitivity at delta=0 gives point estimate", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  # At delta = 0, bounds should collapse to tau_hat
  b0 <- sens$bounds[sens$bounds$delta == 0, ]
  if (nrow(b0) > 0) {
    expect_equal(b0$width[1], 0, tolerance = 1e-8)
  }
})

test_that("ptn_sensitivity breakdown ratio is positive", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)

  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  expect_true(sens$breakdown_ratio > 0)
})

test_that("ptn_sensitivity works with semiparametric", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "semiparametric",
                      ipw = FALSE)

  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  expect_s3_class(sens, "ptn_sensitivity")
  expect_true(nrow(sens$bounds) > 0)
})

test_that("ptn_sensitivity print works", {
  dat <- generate_test_data()
  fit <- ptn_estimate(dat$DY, dat$D, dat$W, f_spec = "linear", ipw = FALSE)
  sens <- ptn_sensitivity(fit, delta_hat = 0.05)

  expect_output(print(sens), "Sensitivity")
})
