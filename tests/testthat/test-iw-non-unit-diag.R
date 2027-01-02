test_that("IW requires explicit opt-in for a non-unit reference diagonal", {
  R0 <- toeplitz(.6^(0:4))
  v <- .1 * R0[, 2]
  fit <- function(R, ...) {
    susie_iw(v = v, R0 = R, N = 1000, L = 1, lambda_fixed = .1,
             eta0_fixed = 200, ...)
  }
  expect_error(fit(2 * R0), "unit diagonal")
  expect_error(fit(2 * R0, non_unit_diag_R = FALSE), "unit diagonal")
  for (flag in list(NA, 1, "TRUE", c(TRUE, FALSE))) {
    expect_error(fit(R0, non_unit_diag_R = flag), "non_unit_diag_R")
  }
  for (d in c(0, -1)) {
    expect_error(fit(diag(c(d, rep(1, 4))), non_unit_diag_R = TRUE),
                 "positive diagonal")
  }
  bad <- 2 * R0
  bad[1, 2] <- 3
  expect_error(fit(bad, non_unit_diag_R = TRUE), "symmetric")
  bad[2, 1] <- 3
  expect_error(fit(bad, non_unit_diag_R = TRUE), "positive semidefinite")

  default <- fit(R0)
  allowed <- fit(R0, non_unit_diag_R = TRUE)
  expect_identical(allowed$pip, default$pip)
  expect_identical(allowed$sets, default$sets)
})

test_that("IW preserves the supplied scale for fitting and uses correlations for purity", {
  R <- toeplitz(.6^(0:4))
  s <- c(.8, 1.1, 1, .9, 1.2)
  R0 <- R * tcrossprod(s)
  z <- c(2, 4, 2, 1, 0)
  v <- z / sqrt(z^2 + 999)
  fit <- function(...) {
    susie_iw(R0 = R0, non_unit_diag_R = TRUE, L = 1, eta0_fixed = 200,
             return_R = TRUE, ser_fallback = FALSE, ...)
  }
  pure <- fit(v = v, N = 1000, lambda_fixed = 0)
  expect_equal(pure$raw_fit$R0, R0)
  expect_equal(pure$selected_Rbar, R0)
  expect_equal(pure$purity_R, R)

  shrunk <- fit(v = v, N = 1000, lambda_fixed = .1, purity_matrix = "Rbar")
  Rbar <- .9 * R0 + .1 * diag(5)
  expect_equal(shrunk$selected_Rbar, Rbar)
  expect_equal(shrunk$purity_R, cov2cor(Rbar))
  from_z <- fit(z = z, N = 1001, lambda_fixed = .1,
                R0_eigen = eigen(R0, symmetric = TRUE), check_R0_eigen = TRUE)
  expect_equal(from_z$raw_fit$v, v)
  expect_equal(from_z$pip, shrunk$pip)
  expect_equal(from_z$purity_R, R)
})
