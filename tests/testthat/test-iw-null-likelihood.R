# For even J, the Gamma ratio is a finite product. Combining its powers of
# eta0 analytically gives an independent reference with no special functions
# or subtraction of large log-Gamma values.
iw_null_even_reference <- function(J, N, eta0, reference) {
  sum(log1p((2 + 2 * (seq_len(J / 2) - 1)) / eta0)) +
    J / 2 * log(N / (2 * pi)) - reference$log_determinant / 2 -
    (eta0 + J + 2) / 2 * log1p(N * reference$quadratic_form / eta0)
}

test_that("IW null likelihood is accurate across the full concentration range", {
  for (J in c(2, 14, 500)) {
    reference <- list(quadratic_form = .05, log_determinant = -.3 * J)
    for (eta0 in c(1, 100, 1e4, 1e6, 1e8, 1e10)) {
      actual <- iw_log_null_t(numeric(J), 2000, eta0, reference)
      expected <- iw_null_even_reference(J, 2000, eta0, reference)
      expect_true(abs(actual - expected) < 1e-10,
                info = paste("J", J, "eta0", eta0))
    }
  }
})

test_that("IW null likelihood preserves finite-difference gradients near 1e8", {
  h <- 1e-4 # Same log-parameter step as the optimizer and stationarity check.
  for (J in c(2, 14, 500)) {
    reference <- list(quadratic_form = .05, log_determinant = -.3 * J)
    for (eta0 in c(1e4, 1e6, 1e8)) {
      upper <- eta0 * exp(h)
      lower <- eta0 * exp(-h)
      actual <- (iw_log_null_t(numeric(J), 2000, upper, reference) -
        iw_log_null_t(numeric(J), 2000, lower, reference)) / (2 * h)
      expected <- (iw_null_even_reference(J, 2000, upper, reference) -
        iw_null_even_reference(J, 2000, lower, reference)) / (2 * h)
      expect_true(abs(actual - expected) < 1e-7,
                info = paste("J", J, "eta0", eta0))
    }
  }
})
