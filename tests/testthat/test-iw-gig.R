test_that("GIG quantities agree with independent quadrature on the log-omega scale", {
  for (shape in c(2, 2 + 1e-8, 5, 25, 100)) {
    for (chi in c(4e-4, .01, 1, 100)) {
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
      expected_inverse <- integrate_kernel(TRUE) / denominator
      relative_error <- abs(iw_gig_inverse_omega_mean(shape, chi) /
                              expected_inverse - 1)
      expect_lte(relative_error, 1e-9)
    }
    expect_identical(iw_gig_log_integral(shape, 0), 0)
    expect_equal(iw_gig_inverse_omega_mean(shape, 0), 1 / (2 * (shape - 1)))
  }
})

test_that("large orders and narrow GIG peaks preserve both moments and log Z", {
  # Directly integrate the original log-gamma kernel relative to chi = 0
  # with 60-digit decimal arithmetic. Halving the spacing from 1/8 to
  # 1/16 of a peak width agreed to over 40 places before rounding below.
  # First case: exp(100) K_1000(100) overflows. Second: unscaled adaptive
  # quadrature gave -2526.606455, below the Jensen lower bound -2500.00005.
  reference <- rbind(
    c(1e3, 1e4, -2.499375419283247, 4.992517476790003e-4, 2.495634579564466e-3),
    c(5e7, 5e11, -2499.937554161278, 9.999500249953763e-9, 4.999625241621213e-5))
  for (i in seq_len(nrow(reference))) {
    a <- reference[i, 1]
    chi <- reference[i, 2]
    z <- iw_gig_centered(a, chi)
    expect_true(all(is.finite(z)))
    expect_lt(max(abs(z / reference[i, 3:5] - 1)), 1e-11)
    expect_identical(iw_gig_log_integral(a, chi), z[1L])
    expect_identical(iw_gig_inverse_omega_mean(a, chi), z[2L])
    expect_gte(z[1L], -chi / (4 * (a - 1)))
    expect_lte(z[1L], 0)
  }
})

test_that("log Z varies smoothly across the former small-chi cutoff", {
  a <- 5e7
  chi <- 1e-4 * a^2 * c(1 - 1e-8, 1, 1 + 1e-8)
  log_z <- vapply(chi, function(x) iw_gig_log_integral(a, x), numeric(1))
  # The tilt reduces E[1/omega], so -d log Z / d chi is at most 1/(4(a-1)).
  drop <- -diff(log_z)
  expect_true(all(drop > 0))
  expect_true(all(drop <= diff(chi) / (4 * (a - 1))))
})

test_that("the limiting IW shape agrees with the exact half-integer formula", {
  # K_(3/2)(x) = K_(1/2)(x) (1 + 1/x).
  for (x in c(0, 1e-7, 0.001, 0.5, 7, 10, 80, 1e5)) {
    z <- iw_gig_centered(1.5, x^2)
    expect_lt(abs(z[1] - (log1p(x) - x)), 1e-12 * max(1, x))
    expect_lt(abs(z[2] * (1 + x) - 1), 1e-11)
  }
})

test_that("the GIG moments give derivatives of the profiled log integral", {
  for (a in c(2, 8, 32, 64, 1e3, 1e4, 5e7)) {
    chi <- a
    h <- 1e-4
    z <- iw_gig_centered(a, chi)
    d_shape <- (iw_gig_log_integral(a * exp(h), chi) -
                  iw_gig_log_integral(a * exp(-h), chi)) / (2 * h)
    d_chi <- (iw_gig_log_integral(a, chi * exp(h)) -
                iw_gig_log_integral(a, chi * exp(-h))) / (2 * h)
    expect_equal(a * z[3L], d_shape, tolerance = 1e-7)
    expect_equal(-chi * z[2L] / 2, d_chi, tolerance = 1e-7)
  }
})
