test_that("PIW defaults to RSS-converged fits and retains all diagnostics", {
  args <- list(v = c(.15, -.1, .01, 0, .02), R0 = diag(5), N = 2000,
               L = 1:3, max_iter = 500, lambda_fixed = .01, eta0_fixed = 200)
  baseline <- do.call(susie_piw, args)
  expect_true(all(baseline$scores$rss_converged))
  winner <- baseline$selected_L
  upstream <- iw_piw_susie_ss_function()
  local_mocked_bindings(iw_piw_susie_ss_function = function() {
    function(...) {
      fit <- upstream(...)
      if (list(...)$L == winner) fit$converged <- FALSE
      fit
    }
  }, .package = "susieRobust")
  restricted <- suppressWarnings(do.call(susie_piw, args))
  all_fits <- suppressWarnings(do.call(susie_piw, c(args, list(selection = "all"))))
  pool <- which(baseline$scores$L != winner)
  best <- max(baseline$scores$objective[pool])
  expected <- min(baseline$scores$L[pool][
    baseline$scores$objective[pool] >= best - baseline$piw$selection_tolerance])
  expect_identical(restricted$selection, "converged")
  expect_identical(restricted$selected_L, expected)
  expect_identical(all_fits$selected_L, winner)
  expect_true(restricted$converged)
  expect_false(all_fits$converged)
  expect_equal(restricted$scores$objective, baseline$scores$objective)
  expect_equal(all_fits$scores$objective, baseline$scores$objective)
  expect_identical(restricted$scores$eligible, restricted$scores$L != winner)
  expect_true(all(all_fits$scores$eligible))
  expect_identical(restricted$diagnostics$selection$rule, "converged")
  expect_identical(restricted$diagnostics$selection$excluded_L, winner)
  expect_identical(restricted$diagnostics$selection$eligible_L, baseline$scores$L[pool])
  expect_s3_class(restricted$piw, "piw_fit")
  expect_length(restricted$piw$fits, 3L)
  expect_false(restricted$piw$fits[[as.character(winner)]]$converged)
  expect_equal(restricted$alpha, baseline$piw$fits[[as.character(expected)]]$alpha)
  compact <- suppressWarnings(do.call(susie_piw, c(args, list(keep_fits = FALSE))))
  expect_null(compact$piw$fits)
  expect_equal(compact$scores, restricted$scores)
})

test_that("PIW applies score tolerance within the eligible pool only", {
  counter <- 0L
  original <- piw_candidate_diagnostics
  local_mocked_bindings(piw_candidate_diagnostics = function(...) {
    result <- original(...)
    counter <<- counter + 1L
    result$objective <- c(100, 10, 10.0005)[counter]
    result$rss_converged <- counter != 1L
    result
  }, .package = "susieRobust")
  args <- list(v = c(.15, -.1, .01, 0, .02), R0 = diag(5), N = 2000,
               L = c(3, 1, 2), lambda_fixed = .01, eta0_fixed = 200)
  fit <- do.call(susie_piw, args)
  expect_identical(fit$selected_L, 2L)
  counter <- 0L
  fit <- do.call(susie_piw, c(args, list(selection_tolerance = 0)))
  expect_identical(fit$selected_L, 3L)
  counter <- 0L
  fit <- suppressWarnings(do.call(susie_piw, c(args, list(selection = "all"))))
  expect_identical(fit$selected_L, 1L)
})

test_that("PIW has explicit handling of an empty eligible pool", {
  args <- list(v = c(.15, -.1, .01, 0, .02), R0 = diag(5), N = 2000,
               L = 2:3, max_iter = 1, lambda_fixed = .01, eta0_fixed = 200)
  expect_error(suppressWarnings(do.call(susie_piw, args)), "No RSS-converged candidate")
  fit <- suppressWarnings(do.call(susie_piw, c(args, list(selection = "all"))))
  expect_false(fit$converged)
  expect_false(any(fit$scores$rss_converged))
  expect_true(all(fit$scores$eligible))
  expect_error(do.call(susie_piw, c(args, list(selection = "invalid"))), "arg")
  args$max_iter <- 2
  args$L <- 1
  fit <- do.call(susie_piw, args)
  expect_true(fit$scores$rss_converged)
  expect_true(fit$scores$eligible)
})

test_that("PIW eligibility does not depend on parameter convergence", {
  original <- piw_optimize_parameters
  local_mocked_bindings(piw_optimize_parameters = function(...) {
    result <- original(...)
    result$converged <- FALSE
    result
  }, .package = "susieRobust")
  fit <- suppressWarnings(susie_piw(v = c(.15, -.1, .01, 0, .02),
    R0 = diag(5), N = 2000, L = 1:2))
  expect_true(all(fit$scores$eligible))
  expect_true(all(fit$scores$rss_converged))
  expect_false(fit$converged)
  expect_false(fit$diagnostics$optimizer$converged)
})

test_that("PIW public API has canonical classes and supports all S3 methods", {
  args <- list(v = c(.15, -.1, .01, 0, .02), R0 = diag(5), N = 2000,
               L = 1:2, lambda_fixed = .01, eta0_fixed = 200)
  fit <- do.call(susie_piw, args)
  expect_identical(class(fit), c("susie_piw", "susie"))
  expect_identical(class(fit$piw), "piw_fit")
  exports <- getNamespaceExports("susieRobust")
  expect_setequal(grep("^susie_", exports, value = TRUE), c("susie_iw", "susie_piw"))
  candidate_fields <- names(fit)[vapply(fit, inherits, logical(1), "piw_fit")]
  expect_identical(candidate_fields, "piw")
  expect_identical(fit$method, "SuSiE-PIW")
  expect_identical(fit$selection, "converged")
  expect_output(print(fit), "SuSiE-PIW")
  expect_equal(summary(fit), summarize_fit(fit))
  expect_output(print(fit$piw), "SuSiE-PIW")
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  tryCatch({
    expect_invisible(plot(fit))
  }, finally = grDevices::dev.off())
  expect_gt(file.info(path)$size, 0)
  unlink(path)
})
