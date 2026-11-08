test_that("Public reporting preserves posteriors, filters sets, and supports plots", {
  check <- function(ok, message) testthat::expect_true(ok, info = message)
  close <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10))
  set.seed(718)
  J <- 14L
  R0 <- toeplitz(.8^(0:(J - 1)))
  N <- 2000
  v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(J, sd = .012)

  # Both public methods run through the package namespace.
  iw <- susie_iw(v = v, R0 = R0, N = N, L = 3,
                    ser_fallback = FALSE, max_iter = 500, return_R = TRUE)
  piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:3, max_iter = 500)
  check(inherits(iw, "susie") && iw$converged, "Standalone Collapsed-R wrapper")
  check(inherits(piw, "susie") && piw$converged, "Standalone PIW wrapper")
  check(any(grepl("reported CS:", capture.output(print.susie_iw(iw)), fixed = TRUE)),
        "Collapsed-R printing uses only reporting")
  check(length(capture.output(print.susie_piw(piw))) > 0L,
        "PIW printing works standalone")
  check(identical(iw$alpha, iw$raw_alpha), "No-fallback posterior is preserved")
  check(identical(piw$alpha, piw$piw$selected_fit$alpha), "PIW keeps its RSS posterior")

  for (fit in list(iw, piw)) {
    direct <- iw_piw_get_cs(fit, Xcorr = iw_piw_selected_ld(fit),
                                 coverage = .95, min_abs_corr = .5)
    check(identical(credible_sets(fit), iw_piw_cs_list(direct)),
          "Reported sets agree with direct purity filtering")
    summary <- summarize_fit(fit, causal = c(3, 11))
    check(summary$reported_L == length(fit$sets$cs), "Summary counts reported sets")
    check(summary$model_L == nrow(fit$alpha), "Summary retains internal component count")
    check(close(summary$causal_coverage, mean(c(3, 11) %in% unlist(fit$sets$cs))),
          "Summary causal coverage matches the reported union")
    check(!summary$fallback, "Neither of these fits uses SER fallback")
  }
  check(identical(iw_piw_unwrap_fit(piw$piw), piw$piw$selected_fit),
        "Internal PIW fits unwrap to the selected RSS posterior")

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
  ser <- fit_rss(weak_v, diag(J), N, L = 1, max_iter = 500)
  check(isTRUE(fallback$postprocess$fallback_used), "SER fallback is used")
  check(close(fallback$alpha, ser$alpha), "Fallback posterior equals independent SER fit")
  check(close(fallback$pip, iw_piw_get_pip(ser)), "Fallback preserves SER PIPs")
  check(length(fallback$sets$cs) == 0L,
        "An impure sole fallback set is removed, allowing reported L = 0")
  check(length(fallback$postprocess$unfiltered_reported_sets) == 1L,
        "The unfiltered fallback set is retained for diagnostics")
  check(length(iw_piw_get_cs(ser, Xcorr = diag(J))$cs) == 0L,
        "The same SER set would be removed by ordinary purity filtering")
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
  prepared <- iw_piw_prepare_summary_inputs(z = z, R0 = R0, N = N)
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
  plotted <- plot_pip(piw, causal = c(3, 11))
  check(identical(plotted$pip, as.numeric(piw$pip)), "Plot uses reported PIPs")
  check(identical(plotted$sets, credible_sets(piw)), "Plot uses reported sets")
  old_layout <- graphics::par("mfrow")
  compared <- plot_comparison(list(Collapsed = iw, PIW = piw), ncol = 2,
                              legend_position = "topleft")
  check(identical(compared, list(Collapsed = iw, PIW = piw)), "Comparison returns its fits")
  check(identical(graphics::par("mfrow"), old_layout), "Comparison restores graphics layout")
  grDevices::dev.off()
  check(file.info(plot_file)$size > 0, "Reporting plot is written")
})
