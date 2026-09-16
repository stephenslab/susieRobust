test_that("GIG quantities agree with independent quadrature on the log-omega scale", {
  for (shape in c(2, 5, 25, 100)) {
    for (chi in c(.01, 1, 100)) {
      # Integrate the normalized Gamma(shape, scale=2) density multiplied by
      # exp(-chi/(2*omega)). Scaling at the mode avoids underflow.
      log_kernel <- function(t, inverse = FALSE) {
        stats::dgamma(exp(t), shape = shape, scale = 2, log = TRUE) +
          t - chi / (2 * exp(t)) - if (inverse) t else 0
      }
      peak <- stats::optimize(function(t) -log_kernel(t), c(-20, 20))$minimum
      offset <- log_kernel(peak)
      integrate_kernel <- function(inverse = FALSE) {
        stats::integrate(function(t) exp(log_kernel(t, inverse) - offset),
                         peak - 30, peak + 20, rel.tol = 1e-10)$value
      }
      denominator <- integrate_kernel()
      expect_equal(iw_gig_log_integral(shape, chi), log(denominator) + offset,
                   tolerance = 1e-7)
      # The small-chi branch deliberately uses the prior inverse moment.
      # Its first-order relative correction is chi/[4*(shape-1)*(shape-2)].
      # Bound that approximation error separately from Bessel/quadrature error.
      expected_inverse <- integrate_kernel(TRUE) / denominator
      relative_error <- abs(iw_gig_inverse_omega_mean(shape, chi) /
                              expected_inverse - 1)
      allowed_error <- if (iw_small_chi(shape, chi)) {
        1.01 * chi / (4 * (shape - 1) * (shape - 2)) + 1e-7
      } else 1e-7
      expect_lte(relative_error, allowed_error)
    }
    expect_identical(iw_gig_log_integral(shape, 0), 0)
    expect_equal(iw_gig_inverse_omega_mean(shape, 0), 1 / (2 * (shape - 1)))
  }
})
