test_that("all IW starts run independently and selection requires both convergence checks", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = c(50, 1000, 5000, 10000), eta0_bounds = c(1, 1e8),
    lambda_init = .01, prior_variance = c(.2, .1), max_iter = 2L,
    tol = 1e-4, track_fit = TRUE)
  single <- args; single$eta0_init <- 50
  template <- do.call(iw_fit, single)
  calls <- list()
  local_mocked_bindings(iw_fit = function(...) {
    calls[[length(calls) + 1L]] <<- list(...)
    i <- length(calls); fit <- template
    fit$converged <- TRUE
    fit$diagnostics$posterior$converged <- TRUE
    fit$diagnostics$optimizer$converged <- i != 2L
    fit$lower_bound <- c(10, 100, 30, 30)[i]
    fit$eta0 <- i
    fit
  })
  fit <- iw_fit_multistart(args)
  d <- fit$diagnostics$multistart; h <- d$history
  expect_length(calls, 4L)
  for (i in 1:4) {
    expected <- args; expected$eta0_init <- args$eta0_init[i]
    prepared <- do.call(iw_prepare_inputs, expected)
    expected$reference_spectrum <- iw_prepare_reference_spectrum(args$v, args$R0)
    expected$return_R <- FALSE
    expected$prepared_inputs <- prepared
    expect_identical(calls[[i]], expected)
  }
  expect_equal(h$initial_eta0, args$eta0_init)
  expect_equal(h$eligible, c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(which(h$selected), 3L)
  expect_equal(fit$lower_bound, 30)
  expect_equal(fit$eta0, 3)
  expect_true(fit$converged)
  expect_equal(d$selection_pool, "converged")
  expect_equal(d$selected_initial_eta0, 5000)
  expect_equal(d$total_iterations, sum(h$iterations))
  expect_true(all(h$elapsed_seconds >= 0))
  expect_gte(d$spectrum_elapsed_seconds, 0)
  expect_equal(d$elapsed_seconds, d$spectrum_elapsed_seconds + sum(h$elapsed_seconds))
  expect_length(d$traces, 4L)
  expect_identical(fit$fit$diagnostics$multistart, d)
})

test_that("no converged IW start returns the best ELBO, not the last fit", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = c(50, 1000, 5000), max_iter = 1L)
  single <- args; single$eta0_init <- 50
  template <- do.call(iw_fit, single); i <- 0L
  local_mocked_bindings(iw_fit = function(...) {
    i <<- i + 1L; fit <- template
    fit$converged <- FALSE
    fit$diagnostics$posterior$converged <- i == 2L
    fit$diagnostics$optimizer$converged <- i != 2L
    fit$lower_bound <- c(10, 30, 20)[i]
    fit$eta0 <- i
    fit
  })
  expect_warning(fit <- iw_fit_multistart(args), "No IW initialization converged")
  expect_equal(fit$lower_bound, 30)
  expect_equal(fit$eta0, 2)
  expect_false(fit$converged)
  expect_false(fit$fit$converged)
  expect_false(fit$diagnostics$converged)
  d <- fit$diagnostics$multistart
  expect_equal(d$status, "selected_nonconverged")
  expect_equal(d$selection_pool, "all_finite")
  expect_equal(d$n_converged, 0L)
  expect_equal(which(d$history$selected), 2L)
  expect_null(d$traces)
})

test_that("scalar IW and fixed eta0 preserve a single core fit", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = 1000, max_iter = 1L)
  core <- do.call(iw_fit, args)
  expect_no_warning(fit <- iw_fit_multistart(args))
  expect_identical(fit$alpha, core$alpha)
  expect_identical(fit$fit$elbo, core$fit$elbo)
  expect_identical(fit$converged, core$converged)
  expect_equal(fit$diagnostics$multistart$mode, "single")
  expect_equal(nrow(fit$diagnostics$multistart$history), 1L)
  args$eta0_init <- c(50, 1000, 5000)
  args$eta0_fixed <- 200
  core <- do.call(iw_fit, args)
  fit <- iw_fit_multistart(args)
  expect_identical(fit$alpha, core$alpha)
  expect_identical(fit$fit$elbo, core$fit$elbo)
  expect_equal(fit$eta0, 200)
  expect_equal(fit$diagnostics$multistart$mode, "eta0_fixed")
  expect_equal(fit$diagnostics$multistart$history$initial_eta0, 200)
  args$eta0_fixed <- NULL; args$eta0_init <- .5; args$eta0_bounds <- c(1, 2)
  fit <- iw_fit_multistart(args)
  expect_equal(fit$diagnostics$multistart$history$requested_eta0, .5)
  expect_equal(fit$diagnostics$multistart$history$initial_eta0, 1)
})

test_that("multi-start IW matches an explicit loop of numerical core fits", {
  R0 <- toeplitz(.6^(0:7)); v <- .15 * R0[, 2] - .1 * R0[, 7]
  starts <- c(50, 1000, 5000)
  args <- list(v = v, R0 = R0, N = 2000, L = 3, max_iter = 60L,
    tol = 1e-4, lambda_fixed = .01)
  fits <- lapply(starts, function(s) do.call(iw_fit, c(args, list(eta0_init = s))))
  elbo <- vapply(fits, `[[`, numeric(1), "lower_bound")
  ok <- vapply(fits, `[[`, logical(1), "converged")
  pool <- if (any(ok)) which(ok) else seq_along(starts)
  chosen <- pool[which.max(elbo[pool])]
  fit <- suppressWarnings(iw_fit_multistart(c(args, list(eta0_init = starts))))
  expect_equal(fit$diagnostics$multistart$history$elbo, elbo, tolerance = 0)
  expect_equal(fit$diagnostics$multistart$selected_initialization, chosen)
  expect_identical(fit$alpha, fits[[chosen]]$alpha)
  expect_identical(fit$fit$elbo, fits[[chosen]]$fit$elbo)
})

test_that("candidate failures are isolated but invalid inputs and empty finite pools error", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = c(50, 1000, 5000), max_iter = 1L, track_fit = TRUE)
  single <- args; single$eta0_init <- 50
  template <- do.call(iw_fit, single)
  local_mocked_bindings(iw_fit = function(...) {
    start <- list(...)$eta0_init
    if (start == 1000) stop("candidate numerical failure")
    fit <- template
    if (start == 5000) fit$lower_bound <- NaN
    fit
  })
  expect_warning(fit <- iw_fit_multistart(args), "No IW initialization converged")
  expect_equal(fit$diagnostics$multistart$selected_initialization, 1L)
  expect_match(fit$diagnostics$multistart$history$error[2], "candidate numerical failure")
  expect_match(fit$diagnostics$multistart$history$error[3], "Non-finite final ELBO")
  expect_length(fit$diagnostics$multistart$traces, 3L)
  expect_null(fit$diagnostics$multistart$traces[[2]])
  args$eta0_init <- c(1000, 5000)
  expect_error(iw_fit_multistart(args), "No IW initialization produced a finite ELBO")
  args$eta0_init <- 1000
  expect_error(iw_fit_multistart(args), "candidate numerical failure")
  args$eta0_init <- c(50, 1000); args$max_iter <- 0
  expect_error(iw_fit_multistart(args), "max_iter")
})

test_that("public defaults, validation, and post-selection fallback follow the contract", {
  defaults <- formals(susie_iw)
  expect_equal(eval(defaults$eta0_init), c(100, 1000, 5000, 10000))
  expect_equal(defaults$tol, 1e-4)
  expect_equal(defaults$max_iter, 200L)
  expect_equal(formals(iw_fit)$max_iter, 200L)
  expect_equal(formals(iw_prepare_inputs)$max_iter, 200L)
  expect_false(any(c("restart_on_nonconvergence", "max_restarts") %in% names(defaults)))
  args <- list(v = c(.1, .01, .01), R0 = diag(3), N = 2000, L = 1)
  for (x in list(numeric(), NULL, NA_real_, Inf, NaN, c(50, -1), 0,
                 "100", TRUE, 1+0i, list(50), matrix(c(50, 1000), 1))) {
    expect_error(do.call(susie_iw, c(args, list(eta0_init = x))), "eta0_init")
  }
  template <- do.call(iw_fit, c(args, list(max_iter = 1L)))
  core_calls <- numeric(); core_limits <- integer(); finalized <- 0L; winner <- NULL
  finalize <- iw_finalize_public_fit
  local_mocked_bindings(
    iw_fit = function(...) {
      a <- list(...); core_calls <<- c(core_calls, a$eta0_init)
      core_limits <<- c(core_limits, a$max_iter)
      fit <- template
      fit$lower_bound <- c(10, 30, 20, 15)[length(core_calls)]
      fit
    },
    iw_finalize_public_fit = function(method_fit, ...) {
      finalized <<- finalized + 1L
      winner <<- method_fit$diagnostics$multistart$selected_initialization
      finalize(method_fit, ...)
    })
  expect_warning(fit <- do.call(susie_iw, args), "No IW initialization converged")
  expect_equal(core_calls, c(100, 1000, 5000, 10000))
  expect_equal(core_limits, rep(200L, 4))
  expect_equal(finalized, 1L)
  expect_equal(winner, 2L)
  expect_true(fit$postprocess$fallback_used)
  expect_true(fit$diagnostics$fallback$converged)
  expect_false(fit$converged)
  expect_false(fit$raw_fit$converged)
  expect_equal(fit$diagnostics$multistart$selected_initial_eta0, 1000)
  expect_equal(length(fit$pip), 3L)
})
