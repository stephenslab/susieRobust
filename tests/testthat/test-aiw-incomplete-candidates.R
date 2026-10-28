# Selection must use all scores, independently of candidate convergence flags.
test_that("AIW distinguishes selected from all-candidate RSS convergence", {
  R0 <- toeplitz(.5^(0:11))
  v <- .15 * R0[, 3] - .10 * R0[, 10]
  args <- list(v = v, R0 = R0, N = 2000, L = 1:3,
    lambda_fixed = .01, eta0_fixed = 200, max_iter = 500, selection = "all")
  baseline <- do.call(susie_piw, args)
  expect_true(baseline$diagnostics$all_candidates_converged)
  winner <- baseline$selected_L
  loser <- setdiff(args$L[args$L > 1], winner)[1L]
  upstream <- iw_aiw_susie_ss_function()
  # Hold the numerical posterior fixed while varying only upstream status.
  # This tests that incomplete competitors are neither skipped nor penalized.
  failed_L <- loser
  local_mocked_bindings(iw_aiw_susie_ss_function = function() {
    function(...) {
      a <- list(...)
      fit <- upstream(...)
      if (a$L %in% failed_L) fit$converged <- FALSE
      fit
    }
  }, .package = "susieRobust")
  expect_warning(result <- do.call(susie_piw, args), "PIW will score and retain")
  expect_identical(result$selected_L, winner)
  expect_equal(result$scores$objective, baseline$scores$objective)
  expect_true(result$converged)
  expect_true(result$diagnostics$converged)
  expect_true(result$diagnostics$posterior$converged)
  expect_false(result$diagnostics$all_candidates_converged)
  expect_false(result$diagnostics$posterior$all_candidates_converged)
  expect_identical(result$diagnostics$selection$rss_nonconverged_L, loser)
  expect_false(result$aiw$fits[[as.character(loser)]]$converged)
  expect_equal(result$aiw$fits[[as.character(loser)]]$alpha,
               baseline$aiw$fits[[as.character(loser)]]$alpha)
  expect_equal(result$scores$rss_last_elbo_change,
    vapply(result$aiw$fits, function(f) tail(diff(f$elbo), 1), numeric(1)),
    ignore_attr = TRUE)

  # An unconverged winner is still selected by its score, not replaced.
  failed_L <- winner
  warnings <- character()
  result <- withCallingHandlers(do.call(susie_piw, args), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("Selected PIW candidate", warnings)))
  expect_identical(result$selected_L, winner)
  expect_equal(result$scores$objective, baseline$scores$objective)
  expect_false(result$converged)
  expect_false(result$diagnostics$posterior$converged)
  expect_false(result$aiw$selected_fit$converged)
  expect_equal(result$alpha, baseline$alpha)
  expect_equal(result$sets, baseline$sets)

  # Even without full posterior storage, candidate statuses remain available.
  args$keep_fits <- FALSE
  result <- suppressWarnings(do.call(susie_piw, args))
  expect_null(result$aiw$fits)
  expect_identical(result$diagnostics$selection$rss_nonconverged_L, winner)
  expect_equal(nrow(result$scores), 3L)
})

test_that("AIW selected convergence includes its parameter optimizer", {
  args <- list(v = c(.15, -.10, .01, 0, .02), R0 = diag(5), N = 2000,
    L = 1:2, max_iter = 500)
  baseline <- do.call(susie_piw, args)
  selected_index <- which(baseline$scores$selected)
  original <- aiw_optimize_parameters
  calls <- 0L
  failed_index <- setdiff(1:2, selected_index)
  local_mocked_bindings(aiw_optimize_parameters = function(...) {
    calls <<- calls + 1L
    result <- original(...)
    if (calls == failed_index) result$converged <- FALSE
    result
  }, .package = "susieRobust")
  expect_warning(result <- do.call(susie_piw, args), "parameter search")
  expect_true(result$converged)
  expect_true(result$diagnostics$optimizer$converged)
  expect_false(result$diagnostics$optimizer$all_candidates_converged)
  expect_identical(result$diagnostics$selection$parameter_nonconverged_L,
                   baseline$scores$L[failed_index])
  calls <- 0L
  failed_index <- selected_index
  result <- suppressWarnings(do.call(susie_piw, args))
  expect_false(result$converged)
  expect_true(result$diagnostics$posterior$converged)
  expect_false(result$diagnostics$optimizer$converged)
  expect_identical(result$diagnostics$optimizer$status, "not_converged")
})

test_that("AIW still stops on invalid scores and fitting errors", {
  args <- list(v = c(.15, -.10, .01, 0, .02), R0 = diag(5), N = 2000, L = 1:2)
  original <- fit_rss
  local_mocked_bindings(fit_rss = function(...) {
    fit <- original(...)
    fit$KL[] <- NA_real_
    fit
  }, .package = "susieRobust")
  expect_error(do.call(susie_piw, args), "KL")
  local_mocked_bindings(fit_rss = function(...) stop("upstream fitting error"),
                        .package = "susieRobust")
  expect_error(do.call(susie_piw, args), "upstream fitting error")
})
