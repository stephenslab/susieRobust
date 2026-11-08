# Independent calculations and regression assertions; no external source files.
test_that("Fixed parameters, purity references, normal limits, and diagnostics", {
  check <- function(ok, message) testthat::expect_true(ok, info = message)
  close <- function(x, y, tol = 1e-7) {
    isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE))
  }
  expect_error <- function(expr, pattern) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    check(inherits(error, "error") && grepl(pattern, conditionMessage(error), fixed = TRUE),
          paste("Expected error:", pattern))
  }

  # Independent dense conditional covariance and Gaussian density, with eta0
  # held fixed throughout. This detects accidental reuse of a profiled score.
  normal_conditional <- function(v, R0, N, gamma, lambda, eta0) {
    R <- (1 - lambda) * R0 + lambda * diag(length(v))
    active <- R[gamma, gamma, drop = FALSE]
    cross <- R[-gamma, gamma, drop = FALSE]
    S <- R[-gamma, -gamma, drop = FALSE] - cross %*% solve(active, t(cross))
    residual <- v[-gamma] - drop(cross %*% solve(active, v[gamma]))
    covariance <- (1 / N + drop(crossprod(v[gamma], solve(active, v[gamma]))) / eta0) * S
    -length(residual) / 2 * log(2 * pi) -
      as.numeric(determinant(covariance, logarithm = TRUE)$modulus) / 2 -
      drop(crossprod(residual, solve(covariance, residual))) / 2
  }
  set.seed(612)
  J <- 12L; N <- 2000
  R0 <- toeplitz(.8^(0:(J - 1L)))
  v <- .15 * R0[, 3L] - .11 * R0[, 10L] + rnorm(J, sd = .025)
  gamma <- c(3L, 10L)
  cache <- piw_prepare_configuration(v, R0, N, gamma, piw_spectrum(R0, v))
  for (eta in c(.2, 20, 2000, Inf)) {
    for (lambda in c(.005, .12, .8)) {
      profile <- piw_normal_profile(lambda, cache, eta0_fixed = eta)
      direct <- normal_conditional(v, R0, N, gamma, lambda, eta)
      derivative <- (normal_conditional(v, R0, N, gamma, lambda + 1e-6, eta) -
                     normal_conditional(v, R0, N, gamma, lambda - 1e-6, eta)) / 2e-6
      check(close(profile$normal_loglik, direct), "Fixed-eta Gaussian likelihood")
      check(abs(profile$derivative - derivative) / (1 + abs(derivative)) < 2e-6,
            "Fixed-eta derivative includes the changing variance scale")
      check(identical(profile$eta0, eta), "Fixed eta0 must be retained exactly")
    }
    optimized <- piw_optimize_normal(cache, .001, .9, eta0_fixed = eta)
    benchmark <- vapply(seq(.001, .9, length.out = 501L), function(lambda) {
      normal_conditional(v, R0, N, gamma, lambda, eta)
    }, numeric(1))
    check(optimized$normal_loglik >= max(benchmark) - 1e-7,
          "Fixed-eta bounded optimization matches a dense independent benchmark")
    check(optimized$converged, "Fixed-eta lambda stationarity")
  }

  # A direct IW objective uses matrix solves and moments, independently of the
  # spectral optimizer and its free-coordinate selection. The GIG primitive is
  # separately checked by quadrature and saved reference values in test-iw.R.
  initial <- iw_fit(v, R0, N, L = 2, max_iter = 1,
                               lambda_fixed = .03, eta0_fixed = 100)
  effects <- initial$fit$effects
  direct_iw <- function(lambda, eta) {
    R <- (1 - lambda) * R0 + lambda * diag(J)
    mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
    second <- tcrossprod(mean)
    for (effect in effects) {
      second <- second + diag(effect$alpha * effect$second_moment) - tcrossprod(effect$mean)
    }
    quadratic <- drop(crossprod(v, solve(R, v)))
    logdet <- as.numeric(determinant(R, logarithm = TRUE)$modulus)
    null <- lgamma((eta + J + 2) / 2) - lgamma((eta + 2) / 2) -
      J / 2 * log(pi * eta / N) - logdet / 2 -
      (eta + J + 2) / 2 * log1p(N * quadratic / eta)
    chi <- N * sum((eta * R + N * tcrossprod(v)) * second)
    null + iw_gig_log_integral((eta + 3) / 2, chi)
  }
  spectrum <- iw_prepare_reference_spectrum(v, R0)
  for (eta in c(20, 200)) {
    optimized <- iw_optimize_parameters(100, .03, v, R0, spectrum, N,
      effects, c(1, 1e5), .001, .9, eta0_fixed = eta)
    benchmark <- vapply(seq(.001, .9, length.out = 501), direct_iw, numeric(1), eta = eta)
    check(optimized$objective >= max(benchmark) - 1e-4, "IW lambda-only optimization")
    check(identical(optimized$eta0, eta) && optimized$eta0_boundary == "fixed",
          "IW fixed-eta status and exact value")
  }
  optimized <- iw_optimize_parameters(100, .03, v, R0, spectrum, N,
    effects, c(1, 1e5), 1e-5, .2, lambda_fixed = .6)
  benchmark <- vapply(exp(seq(0, log(1e5), length.out = 501)), function(eta) {
    direct_iw(.6, eta)
  }, numeric(1))
  check(optimized$objective >= max(benchmark) - 1e-4, "IW eta-only optimization")
  check(identical(optimized$lambda, .6), "Fixed lambda may lie outside estimation bounds")

  # Every free/fixed combination with finite concentrations is shared.
  modes <- list(list(), list(lambda_fixed = .6), list(eta0_fixed = .5),
                list(lambda_fixed = .03, eta0_fixed = 200))
  for (settings in modes) {
    iw <- do.call(susie_iw, c(list(v = v, R0 = R0, N = N, L = 2,
                                    ser_fallback = FALSE, max_iter = 500, track_fit = TRUE, return_R = TRUE), settings))
    piw <- do.call(susie_piw, c(list(v = v, R0 = R0, N = N, L = 1:2,
                                      max_iter = 500), settings))
    for (fit in list(iw, piw)) {
      check(all(is.finite(fit$alpha)) && all(is.finite(fit$pip)), "Finite posterior in each mode")
      check(identical(fit$converged, fit$diagnostics$converged), "Overall diagnostic agrees")
      check(fit$purity_matrix == "R0" && close(fit$purity_R, R0), "Default R0 purity")
      check(fit$reported_L == length(fit$sets$cs), "Reported L counts final filtered sets")
      if (!is.null(settings$lambda_fixed)) {
        check(identical(fit$selected_lambda, settings$lambda_fixed) && !fit$lambda_estimated,
              "Fixed lambda is exact in public fits")
      }
      if (!is.null(settings$eta0_fixed)) {
        check(identical(fit$eta0, settings$eta0_fixed) && !fit$eta0_estimated,
              "Fixed eta0 is exact in public fits")
      }
    }
    if (length(settings) == 2L) {
      check(all(iw$raw_fit$optimization_trace$objective_evaluations == 1L),
            "Both fixed skips numerical optimization")
      check(iw$diagnostics$optimizer$status == "fixed" && piw$diagnostics$optimizer$status == "fixed",
            "Both fixed has an explicit status")
    }
  }

  # PIW retains infinite concentration, with free or fixed lambda.
  for (settings in list(list(eta0_fixed = Inf),
                       list(lambda_fixed = .03, eta0_fixed = Inf))) {
    fit <- do.call(susie_piw, c(list(v = v, R0 = R0, N = N, L = 1:2,
                                    max_iter = 500), settings))
    check(identical(fit$eta0, Inf) && !fit$eta0_estimated,
          "PIW retains fixed infinite eta0")
    check(all(is.finite(fit$alpha)) && all(is.finite(fit$scores$objective)),
          "PIW has finite posterior and scores at infinite eta0")
    check(identical(fit$converged, fit$diagnostics$converged), "PIW aggregate diagnostic agrees")
    if (!is.null(settings$lambda_fixed)) {
      check(identical(fit$selected_lambda, settings$lambda_fixed) && !fit$lambda_estimated,
            "PIW preserves fixed lambda with infinite eta0")
      check(fit$diagnostics$optimizer$status == "fixed", "PIW records both fixed")
    }
  }

  # Large finite IW concentrations still have a stable null likelihood.
  # Compare to an independent Gaussian density, without an IW infinity branch.
  lambda <- .03
  Rbar <- (1 - lambda) * R0 + lambda * diag(J)
  reference <- iw_reference_summary(spectrum, lambda)
  normal_loglik <- -J / 2 * log(2 * pi / N) -
    as.numeric(determinant(Rbar, logarithm = TRUE)$modulus) / 2 -
    N * drop(crossprod(v, solve(Rbar, v))) / 2
  check(abs(iw_log_null_t(v, N, 1e12, reference) - normal_loglik) < 1e-6,
        "Large fixed eta0 has a stable null likelihood approaching the normal limit")

  # Changing purity preserves the core posterior. Every final set is checked
  # against the requested matrix, and Rhat is explicitly correlation-normalized.
  fits <- lapply(c("R0", "Rbar", "Rhat"), function(choice) {
    susie_iw(v = v, R0 = R0, N = N, L = 2, lambda_fixed = .2, eta0_fixed = 100,
                purity_matrix = choice, ser_fallback = FALSE, max_iter = 500, return_R = TRUE)
  })
  for (fit in fits) {
    check(identical(fit$alpha, fits[[1L]]$alpha), "Purity choice preserves core posterior")
    direct <- susieR::susie_get_cs(fit, Xcorr = fit$purity_R, n_purity = J)
    check(identical(fit$sets$cs, direct$cs), "Final credible sets use the chosen matrix")
    check(close(diag(fit$purity_R), rep(1, J)), "Purity matrix has unit diagonal")
  }
  check(close(fits[[2L]]$purity_R, .8 * R0 + .2 * diag(J)), "Rbar purity")
  check(close(fits[[3L]]$purity_R, cov2cor(100 * (.8 * R0 + .2 * diag(J)) + N * tcrossprod(v))),
        "Rhat purity uses the fitted surrogate")
  for (choice in c("R0", "Rbar", "Rrss")) {
    piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:2,
      lambda_fixed = .2, eta0_fixed = 100, purity_matrix = choice, max_iter = 500)
    expected <- switch(choice, R0 = R0, Rbar = .8 * R0 + .2 * diag(J),
                       Rrss = (1 - 1e-4) * R0 + 1e-4 * diag(J))
    check(close(piw$purity_R, expected), "PIW purity option")
    check(identical(piw$alpha, piw$piw$selected_fit$alpha), "PIW reporting preserves RSS posterior")
  }

  # With a large, diffuse set, exact purity must detect an isolated variant and
  # leave the random-number state unchanged (no susieR purity subsampling).
  large_R <- matrix(.8, 200, 200); diag(large_R) <- 1
  large_R[1, -1] <- large_R[-1, 1] <- 0
  set.seed(721)
  before <- .Random.seed
  diffuse <- susie_piw(v = rep(0, 200), R0 = large_R, N = N, L = 1,
    estimate_prior_variance = FALSE, lambda_fixed = .01, eta0_fixed = Inf)
  check(identical(before, .Random.seed), "Purity filtering is deterministic without sampling")
  check(diffuse$reported_L == 0L, "Exact purity removes a large set containing an isolated variant")

  # A successful fallback cannot turn a failed core fit into a successful fit.
  weak <- iw_fit(rep(.005, J), diag(J), N, L = 1, max_iter = 1,
                            lambda_fixed = .01, eta0_fixed = 100)
  fallback <- iw_finalize_public_fit(weak, rep(.005, J), N, diag(J),
    method = "test", subclass = "susie_iw", max_iter = 500)
  check(!fallback$converged && !fallback$diagnostics$posterior$converged &&
          fallback$diagnostics$fallback$converged, "Core failure survives successful SER fallback")
  incomplete_piw <- suppressWarnings(susie_piw(v = v, R0 = R0, N = N,
    L = 1:2, max_iter = 1, selection = "all"))
  check(inherits(incomplete_piw, "susie_piw") &&
          nrow(incomplete_piw$scores) == 2L &&
          !incomplete_piw$diagnostics$all_candidates_converged,
        "All candidates are scored and incomplete competitors remain visible")
  check(identical(incomplete_piw$diagnostics$selection$rss_nonconverged_L, 2L),
        "Only the unfinished multi-effect candidate is listed")
  incomplete_piw <- suppressWarnings(susie_piw(v = v, R0 = R0, N = N,
    L = 1:2, max_iter = 2))
  check(nrow(incomplete_piw$scores) == 2L &&
          identical(incomplete_piw$scores$rss_converged, c(TRUE, FALSE)),
        "A later incomplete fit retains earlier and later candidate scores")
  # Keep this deliberate optimizer-failure fixture independent of fit defaults.
  incomplete <- iw_fit(v, R0, N, L = 2, max_iter = 50,
                       eta0_init = 1000, tol = 1e-4,
                       optimizer_control = list(maxit = 0))
  check(incomplete$diagnostics$posterior$converged &&
          !incomplete$diagnostics$optimizer$converged && !incomplete$converged,
        "Stable posterior ELBO cannot hide a failed parameter search")
  for (fixed in c(FALSE, TRUE)) {
    boundary <- iw_stationarity(0, function(x) -x, 0, 1, !fixed)
    check(boundary$error == 0, "Fixed coordinates and constrained boundary optima pass stationarity")
  }

  # Fixed values take precedence over starts and search bounds; invalid model
  # values and singular unregularized references are rejected before inference.
  for (fitter in list(susie_iw, susie_piw)) {
    for (lambda in list(-.1, 1.1, Inf, NA_real_, "0.1")) {
      expect_error(fitter(v = v, R0 = R0, N = N, L = 1, lambda_fixed = lambda), "lambda_fixed")
    }
    for (eta in list(0, -1, NA_real_, "100")) {
      expect_error(fitter(v = v, R0 = R0, N = N, L = 1, eta0_fixed = eta), "eta0_fixed")
    }
    fixed <- fitter(v = v, R0 = R0, N = N, L = 1, lambda_fixed = .6,
      eta0_fixed = 100, lambda_init = -.1, lambda_min = -.2, lambda_max = -.1,
      max_iter = 500)
    check(fixed$selected_lambda == .6, "Fixed lambda overrides unused bounds and initialization")
    expect_error(fitter(v = rep(.01, J), R0 = matrix(1, J, J), N = N, L = 1,
                       lambda_fixed = 0, eta0_fixed = 100), "positive")
  }
})
