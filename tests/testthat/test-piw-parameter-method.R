test_that("the default uses the normal profile without running a joint search", {
  local_mocked_bindings(
    piw_optimize_joint_t = function(...) stop("Unexpected joint t search"),
    .package = "susieRobust")
  set.seed(93)
  R0 <- toeplitz(.7^(0:29))
  v <- .18 * R0[, 7] - .15 * R0[, 22] + rnorm(30, sd = .055)
  inputs <- list(v = v, R0 = R0, N = 2000, L = 1:3, max_iter = 1000)
  fit <- do.call(susie_piw, inputs)
  explicit <- do.call(susie_piw, c(inputs, list(parameter_method = "normal")))
  expect_identical(fit$scores, explicit$scores)
  expect_identical(fit$parameter_method, "normal")
  expect_identical(fit$diagnostics$optimizer$criterion, "normal_profile")
  expect_true(all(fit$scores$parameter_method == "normal"))
  expect_true(all(fit$scores$lambda >= 1e-5 & fit$scores$lambda <= .2))
  expect_true(is.na(fit$eta0_min))
  expect_true(any(abs(fit$scores$inactive_loglik - fit$scores$normal_loglik) > 1e-3))
  expect_equal(fit$scores$objective,
    fit$scores$active_loglik + fit$scores$inactive_loglik - fit$scores$KL)

  # Independent profiling equation at each selected lambda. This ensures the
  # default parameters are normal estimates even though selection uses t scores.
  for (i in seq_len(nrow(fit$scores))) {
    row <- fit$scores[i, ]
    gamma <- fit$piw$configurations[[i]]$gamma
    R <- (1 - row$lambda) * R0 + row$lambda * diag(ncol(R0))
    active <- drop(crossprod(v[gamma], solve(R[gamma, gamma, drop = FALSE], v[gamma])))
    residual <- drop(crossprod(v, solve(R, v))) - active
    eta0 <- if (residual / (length(v) - length(gamma)) <= 1 / 2000) Inf else
      active / (residual / (length(v) - length(gamma)) - 1 / 2000)
    expect_equal(row$eta0, eta0, tolerance = 1e-10)
  }
})

test_that("both parameter methods preserve fixed choices and record their criterion", {
  R0 <- toeplitz(.7^(0:11))
  v <- .15 * R0[, 3] - .1 * R0[, 10]
  for (method in c("normal", "joint_t")) {
    for (fixed in list(list(), list(lambda_fixed = .02), list(eta0_fixed = 200),
                      list(lambda_fixed = .02, eta0_fixed = 200),
                      list(eta0_fixed = Inf))) {
      fit <- do.call(susie_piw, c(list(v = v, R0 = R0, N = 2000, L = 1:2,
        parameter_method = method, max_iter = 500), fixed))
      expect_identical(fit$parameter_method, method)
      expect_identical(fit$diagnostics$optimizer$criterion,
        if (method == "normal") "normal_profile" else "joint_inactive_student_t")
      if (!is.null(fixed$lambda_fixed)) {
        expect_true(all(fit$scores$lambda == fixed$lambda_fixed))
        expect_true(all(fit$scores$lambda_boundary == "fixed"))
      }
      if (!is.null(fixed$eta0_fixed)) {
        expect_true(all(fit$scores$eta0 == fixed$eta0_fixed))
        expect_true(all(fit$scores$eta0_status == "fixed"))
      }
      expect_true(all(fit$scores$parameter_method == method))
      expect_true(all(is.finite(fit$scores$inactive_loglik)))
    }
  }
  expect_error(susie_piw(v = v, R0 = R0, N = 2000,
    parameter_method = "invalid"), "arg.*should be")
})

test_that("normal profiling records unidentified concentration for empty active support", {
  fit <- susie_piw(v = rep(0, 10), R0 = diag(10), N = 2000, L = 1:3)
  expect_true(all(fit$scores$active_L == 0))
  expect_true(all(fit$scores$eta0 == Inf))
  expect_true(all(!fit$scores$eta0_identifiable))
  expect_true(all(fit$scores$eta0_status == "unidentifiable"))
  expect_true(fit$converged)
  expect_equal(fit$reported_L, 0)
  # eta0_min constrains only joint estimation; it cannot change a normal fit.
  other <- susie_piw(v = rep(0, 10), R0 = diag(10), N = 2000, L = 1:3,
                     eta0_min = 1e6)
  expect_identical(other$scores, fit$scores)
})

test_that("normal-profile stationarity failure remains visible in the public fit", {
  optimize_normal <- piw_optimize_normal
  local_mocked_bindings(piw_optimize_normal = function(...) {
    result <- optimize_normal(...)
    result$converged <- FALSE
    result$scaled_stationarity_error <- Inf
    result
  }, .package = "susieRobust")
  R0 <- toeplitz(.7^(0:11))
  expect_warning(expect_warning(
    fit <- susie_piw(v = .15 * R0[, 3], R0 = R0, N = 2000, L = 1),
    "normal parameter search"), "Selected PIW candidate")
  expect_true(fit$diagnostics$posterior$converged)
  expect_false(fit$diagnostics$optimizer$converged)
  expect_false(fit$converged)
  expect_true(all(!fit$scores$lambda_converged))
})
