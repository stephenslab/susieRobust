test_that("Both public methods reject invalid data and preserve fixed endpoints", {
  R0 <- toeplitz(.7^(0:7))
  v <- .15 * R0[, 2] - .1 * R0[, 7]
  common <- list(v = v, R0 = R0, N = 2000, L = 1,
                 lambda_fixed = .001, eta0_fixed = 200)
  for (fitter in list(susie_iw, susie_piw)) {
    call <- function(...) do.call(fitter, utils::modifyList(common, list(...)))
    for (bad in list(as.character(v), as.list(v), as.complex(v), c(NA, v[-1]))) {
      expect_error(call(v = bad), "finite numeric vector")
    }
    nonsymmetric <- R0; nonsymmetric[1, 2] <- .1
    expect_error(call(R0 = nonsymmetric), "symmetric")
    expect_error(call(R0 = 2 * R0), "unit diagonal")
    expect_error(call(R0 = R0[-1, -1]), "matching")
    invalid_psd <- diag(8); invalid_psd[1, 2] <- invalid_psd[2, 1] <- 2
    expect_error(call(R0 = invalid_psd), "positive semidefinite")
    for (bad in list(0, 1.5, Inf, NA_real_, "10")) {
      expect_error(call(max_iter = bad), "max_iter")
    }
    expect_error(call(N = "2000"), "N")
    expect_error(call(coverage = 1), "coverage")
    expect_error(call(min_abs_corr = -.1), "min_abs_corr")
    expect_error(call(estimate_prior_variance = NA), "estimate_prior_variance")
    for (lambda in c(0, 1)) {
      fit <- call(lambda_fixed = lambda, max_iter = 500)
      expect_identical(fit$selected_lambda, lambda)
      expect_identical(fit$eta0, 200)
      expect_false(fit$lambda_estimated)
      expect_false(fit$eta0_estimated)
    }
  }
  expect_error(susie_iw(v, R0, 2000, ser_fallback = NA), "ser_fallback")
  expect_error(susie_iw(v, R0, 2000, partition_ser = TRUE, max_partition_sets = 1),
               "max_partition_sets")
})

test_that("IW z-score conversion remains finite at extreme finite inputs", {
  converted <- iw_piw_prepare_summary_inputs(z = c(1e200, -1e200), R0 = diag(2), N = 1000)
  expect_equal(converted$v, c(1, -1))
  expect_equal(converted$effective_N, 999)
  expect_true(all(is.finite(converted$adjusted_z)))
  z <- c(1, -4, 12)
  ordinary <- iw_piw_prepare_summary_inputs(z = z, R0 = diag(3), N = 1000)
  expect_equal(ordinary$v, z / sqrt(z^2 + 998))
})

test_that("IW requires finite concentrations at public and core fitting boundaries", {
  R0 <- toeplitz(.7^(0:7))
  v <- .15 * R0[, 2] - .1 * R0[, 7]
  for (fitter in list(susie_iw, iw_fit)) {
    for (lambda in list(NULL, .001)) {
      for (eta in c(Inf, -Inf)) {
        expect_error(fitter(v, R0, 2000, L = 2,
                            lambda_fixed = lambda, eta0_fixed = eta),
                     "eta0_fixed must be NULL or one positive finite number")
      }
    }
    expect_error(fitter(v, R0, 2000, L = 2, eta0_init = Inf), "eta0_init")
    expect_error(fitter(v, R0, 2000, L = 2, eta0_bounds = c(1, Inf)), "eta0_bounds")
  }
})

test_that("Registered S3 methods use the stored posterior and reported sets", {
  R0 <- toeplitz(.7^(0:11))
  v <- .15 * R0[, 3] - .1 * R0[, 10]
  for (fitter in list(susie_iw, susie_piw)) {
    fit <- fitter(v, R0, 2000, L = 2, lambda_fixed = .001, eta0_fixed = 200)
    expect_equal(summary(fit), summarize_fit(fit))
    expect_equal(summary(fit)$eta0, 200)
    expect_equal(summary(fit)$lambda, .001)
    expect_equal(summary(fit)$reported_L, length(credible_sets(fit)))
    expect_match(paste(capture.output(print(fit)), collapse = " "), "converged")
    file <- tempfile(fileext = ".pdf")
    grDevices::pdf(file)
    plotted <- tryCatch(plot(fit), finally = grDevices::dev.off())
    expect_equal(plotted$pip, as.numeric(fit$pip))
    expect_equal(plotted$sets, credible_sets(fit))
    expect_gt(file.info(file)$size, 0)
    unlink(file)
    expect_error(plot(fit, y = 1), "y is not used")
  }
})
