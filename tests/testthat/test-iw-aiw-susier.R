test_that("RSS adapters preserve posteriors without preliminary purity sampling", {
  J <- 200L
  N <- 2000
  R <- matrix(.8, J, J)
  diag(R) <- 1
  # A diffuse, non-null posterior makes the upstream purity sampling visible.
  v <- rep(.08, J)
  withr::local_seed(721)
  for (estimate_variance in c(FALSE, TRUE)) {
    before <- .Random.seed
    fit <- if (estimate_variance) {
      iw_fit_rss(v, R, N, L = 1, max_iter = 500, tol = 1e-3)
    } else {
      aiw_fit_rss(v, R, N, L = 1, prior_weights = rep(1 / J, J),
        scaled_prior_variance = .2, estimate_prior_variance = FALSE,
        max_iter = 500, tol = 1e-3)
    }
    expect_identical(.Random.seed, before)
    expect_true(fit$converged)
    expect_true(all(fit$V > 0))
    expect_null(fit$sets)
    expect_length(fit$pip, J)

    # An ordinary upstream fit with exact purity provides an independent
    # reference for every posterior field used by our scoring and reporting.
    reference <- iw_aiw_susie_ss_function()(
      XtX = N * R, Xty = N * v, yty = N, n = N, L = 1,
      residual_variance = 1, estimate_residual_variance = FALSE,
      scaled_prior_variance = .2, estimate_prior_variance = estimate_variance,
      prior_weights = if (estimate_variance) NULL else rep(1 / J, J),
      standardize = FALSE, check_prior = FALSE,
      n_purity = J, max_iter = 500, tol = 1e-3)
    expect_gt(length(reference$sets$cs[[1]]), 100L)
    for (field in c("alpha", "mu", "mu2", "V", "KL", "elbo", "pip")) {
      expect_equal(fit[[field]], reference[[field]], tolerance = 0,
                   info = paste("Unchanged upstream", field))
    }
  }
})
