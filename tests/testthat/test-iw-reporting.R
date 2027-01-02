test_that("Public reporting preserves posteriors, filters sets, and supports plots", {
  check <- function(ok, message) testthat::expect_true(ok, info = message)
  close <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10))
  set.seed(718)
  J <- 14L
  R0 <- toeplitz(.8^(0:(J - 1)))
  N <- 2000
  v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(J, sd = .012)

  iw <- susie_iw(v = v, R0 = R0, N = N, L = 3,
                 ser_fallback = FALSE, max_iter = 500, return_R = TRUE)
  check(inherits(iw, "susie") && iw$converged, "Standalone Collapsed-R wrapper")
  check(any(grepl("reported CS:", capture.output(print.susie_iw(iw)), fixed = TRUE)),
        "Collapsed-R printing uses only reporting")
  check(identical(iw$alpha, iw$raw_alpha), "No-fallback posterior is preserved")

  direct <- iw_get_cs(iw, Xcorr = iw_selected_ld(iw),
                      coverage = .95, min_abs_corr = .5)
  check(identical(credible_sets(iw), iw_cs_list(direct)),
        "Reported sets agree with direct purity filtering")
  summary <- summarize_fit(iw, causal = c(3, 11))
  check(summary$reported_L == length(iw$sets$cs), "Summary counts reported sets")
  check(summary$model_L == nrow(iw$alpha), "Summary retains internal component count")
  check(close(summary$causal_coverage, mean(c(3, 11) %in% unlist(iw$sets$cs))),
        "Summary causal coverage matches the reported union")
  check(!summary$fallback, "SER fallback is disabled")

  # Reject invalid component counts before any integer coercion, in both
  # the public wrapper and the core fitter. Integer-valued doubles are valid.
  for (invalid_L in list(1.5, 0, J, NA_real_, NaN, Inf, -Inf,
                         "2", TRUE, 1 + 0i, c(1, 2), NULL, 1e20)) {
    for (fitter in list(iw_fit, susie_iw)) {
      error <- tryCatch({
        fitter(v = v, R0 = R0, N = N, L = invalid_L)
        NULL
      }, error = identity)
      check(inherits(error, "error") && grepl(
        "L must be one integer", conditionMessage(error), fixed = TRUE),
        "Invalid L must produce a clear error without truncation or coercion")
    }
  }
  integer_L <- iw_fit(v, R0, N, L = 3L, max_iter = 1)
  double_L <- iw_fit(v, R0, N, L = 3, max_iter = 1)
  check(identical(integer_L$alpha, double_L$alpha),
        "Integer-valued numeric L preserves the posterior")

  # Small loci and the default cap must work without an explicit L. One
  # sweep is enough to exercise the interface; no convergence claim is made.
  for (small_J in c(2L, 3L, 10L, 11L, 12L)) {
    small_R0 <- toeplitz(.7^(0:(small_J - 1L)))
    small_v <- .04 * small_R0[, 1L]
    default_fit <- susie_iw(v = small_v, R0 = small_R0, N = N,
                               eta0_init = 10000,
                               ser_fallback = FALSE, max_iter = 1)
    explicit_fit <- susie_iw(v = small_v, R0 = small_R0, N = N,
                                L = min(10L, small_J - 1L),
                                eta0_init = 10000,
                                ser_fallback = FALSE, max_iter = 1)
    check(nrow(default_fit$alpha) == min(10L, small_J - 1L) &&
            identical(default_fit$alpha, explicit_fit$alpha),
          "Default L respects the number of variants and the ten-component cap")
  }

  # Weak, independent signals produce an impure SER set. The existing
  # Collapsed-R fallback retains the SER posterior but filters its impure set.
  weak_v <- rep(.005, J)
  fallback <- susie_iw(v = weak_v, R0 = diag(J), N = N, L = 1,
                          ser_fallback = TRUE, max_iter = 500)
  # Equal weak signals and uniform weights give a uniform SER posterior.
  check(isTRUE(fallback$postprocess$fallback_used), "SER fallback is used")
  check(close(fallback$alpha, matrix(1 / J, 1, J)), "Fallback posterior is uniform for equal associations")
  expect_equal(fallback$V, 0)
  expect_equal(fallback$pip, numeric(J))
  check(length(fallback$sets$cs) == 0L,
        "An impure sole fallback set is removed, allowing reported L = 0")
  check(length(fallback$postprocess$unfiltered_reported_sets) == 1L,
        "The unfiltered fallback set is retained for diagnostics")
  # For stronger equal signals the fitted SER variance is positive.
  # Check that purity alone removes the set while retaining its PIPs.
  active <- susie_iw(v = rep(.05, J), R0 = diag(J), N = N, L = 1,
                     lambda_fixed = .01, eta0_fixed = 200)
  expect_true(active$postprocess$fallback_used)
  expect_gt(active$V, 0)
  expect_equal(active$pip, rep(1 / J, J))
  expect_length(credible_sets(active), 0)
  expect_length(iw_get_cs(active, diag(J), min_abs_corr = 0)$cs, 1)
  check(summarize_fit(fallback)$fallback, "Summary identifies fallback")
  check(identical(fallback$raw_alpha, fallback$raw_fit$alpha),
        "Fallback retains the original posterior for inspection")

  # Preserve the optional partition rule on a known two-block example.
  block_ld <- diag(4)
  block_ld[1:2, 1:2] <- block_ld[3:4, 3:4] <- matrix(c(1, .9, .9, 1), 2)
  partition <- iw_partition_ser_set(
    list(alpha = matrix(c(.3, .3, .2, .2), nrow = 1)), 1:4, block_ld)
  check(partition$partition_used && partition$number_of_sets == 2L,
        "Separated pure blocks pass the optional SER partition rule")
  check(setequal(unlist(partition$sets), 1:4), "Partition preserves the reported union")

  # Summary input conversion keeps the same finite-sample convention.
  z <- v * sqrt((N - 2) / (1 - v^2))
  prepared <- iw_prepare_summary_inputs(z = z, R0 = R0, N = N)
  check(close(prepared$v, v) && prepared$effective_N == N - 1,
        "Reporting input conversion preserves the z/v convention")
  check(length(credible_sets(list(sets = NULL))) == 0L,
        "An empty reported set is represented as an empty list")

  # Exercise both plotting entry points and verify their returned data.
  plot_file <- tempfile(fileext = ".png")
  withr::defer(unlink(plot_file))
  grDevices::png(plot_file, width = 1000, height = 500)
  plot_device <- grDevices::dev.cur()
  withr::defer(if (plot_device %in% grDevices::dev.list()) grDevices::dev.off(plot_device))
  plotted <- plot_pip(iw, causal = c(3, 11))
  check(identical(plotted$pip, as.numeric(iw$pip)), "Plot uses reported PIPs")
  check(identical(plotted$sets, credible_sets(iw)), "Plot uses reported sets")
  old_layout <- graphics::par("mfrow")
  fits <- list(IW = iw, Fallback = fallback)
  compared <- plot_comparison(fits, ncol = 2, legend_position = "topleft")
  check(identical(compared, fits), "Comparison returns its fits")
  check(identical(graphics::par("mfrow"), old_layout), "Comparison restores graphics layout")
  grDevices::dev.off()
  check(file.info(plot_file)$size > 0, "Reporting plot is written")
})
