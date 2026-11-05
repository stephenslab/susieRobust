test_that("IW matrix retention preserves reporting and removes nested aliases", {
  has_no_ld <- function(x) {
    if (!is.list(x)) return(TRUE)
    !any(names(x) %in% c("R0", "Rbar", "Rhat", "selected_Rbar", "purity_R")) &&
      all(vapply(x, has_no_ld, logical(1)))
  }
  for (fallback in c(FALSE, TRUE)) {
    for (purity in c("R0", "Rbar", "Rhat")) {
      args <- list(v = rep(.01, 5), R0 = diag(5), N = 2000, L = 1,
                   eta0_fixed = 100, lambda_fixed = .01,
                   ser_fallback = fallback, purity_matrix = purity)
      lean <- do.call(susie_iw, args)
      full <- do.call(susie_iw, c(args, list(return_R = TRUE)))
      expect_true(has_no_ld(lean))
      expect_identical(lean$pip, full$pip)
      expect_identical(lean$sets, full$sets)
      expect_identical(lean$postprocess$fallback_used, fallback)
      core <- full$raw_fit
      expect_equal(core$Rhat, core$inverse_omega_mean *
        (core$eta0 * core$Rbar + core$N * tcrossprod(core$v)))
      path <- tempfile(fileext = ".pdf")
      grDevices::pdf(path)
      tryCatch(expect_equal(plot_pip(lean), plot_pip(full)),
               finally = { grDevices::dev.off(); unlink(path) })
    }
  }
  expect_error(susie_iw(v = rep(.01, 5), R0 = diag(5), N = 2000,
                       return_R = NA), "return_R")
})
