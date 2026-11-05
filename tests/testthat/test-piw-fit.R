# Independent calculations and regression assertions; no external source files.
test_that("PIW assignment, spectral likelihoods, derivatives, and candidate selection", {
  fit_piw_details <- function(v, R0, N, ...) susie_piw(v = v, R0 = R0, N = N, ...)$piw
  set.seed(912)
  check <- function(ok, message) testthat::expect_true(ok, info = message)
  close <- function(actual, expected, tolerance = 1e-8) {
    isTRUE(all.equal(actual, expected, tolerance = tolerance, check.attributes = FALSE))
  }
  expect_error <- function(expression, pattern) {
    error <- tryCatch({ force(expression); NULL }, error = identity)
    check(inherits(error, "error") && grepl(pattern, conditionMessage(error)), pattern)
  }

  # Independent conditional-block calculation, with explicit Schur complements.
  conditional <- function(v, R0, N, gamma, lambda) {
    R <- (1 - lambda) * R0 + lambda * diag(length(v))
    if (!length(gamma)) return(list(S = R, residual_vector = v,
      residual = drop(crossprod(v, solve(R, v))), active_quadratic = 0))
    active <- R[gamma, gamma, drop = FALSE]
    cross <- R[-gamma, gamma, drop = FALSE]
    S <- R[-gamma, -gamma, drop = FALSE] - cross %*% solve(active, t(cross))
    e <- v[-gamma] - drop(cross %*% solve(active, v[gamma]))
    list(S = S, residual_vector = e,
         residual = drop(crossprod(e, solve(S, e))),
         active_quadratic = drop(crossprod(v[gamma], solve(active, v[gamma]))))
  }
  normal_density <- function(e, covariance) {
    -0.5 * (length(e) * log(2 * pi) +
      as.numeric(determinant(covariance, logarithm = TRUE)$modulus) +
      drop(crossprod(e, solve(covariance, e))))
  }
  t_density <- function(e, scale, df) {
    m <- length(e)
    lgamma((df + m) / 2) - lgamma(df / 2) - m / 2 * log(df * pi) -
      as.numeric(determinant(scale, logarithm = TRUE)$modulus) / 2 -
      (df + m) / 2 * log1p(drop(crossprod(e, solve(scale, e))) / df)
  }

  # Verify the unrestricted mode against exhaustive ordered configurations.
  for (i in seq_len(30)) {
    alpha <- matrix(runif(15), 3, 5)
    alpha[sample.int(15, 3)] <- 0
    alpha <- alpha / rowSums(alpha)
    configurations <- as.matrix(expand.grid(rep(list(seq_len(5)), 3)))
    objectives <- apply(configurations, 1, function(gamma) {
      sum(log(alpha[cbind(seq_len(3), gamma)]))
    })
    assigned <- piw_dominant_configuration(alpha)
    check(identical(assigned$component_gamma, max.col(alpha, ties.method = "first")),
          "The ordered mode is componentwise")
    check(close(assigned$log_probability, max(objectives)), "Assignment is not optimal")
  }
  alpha <- matrix(1 / 500, 20, 500)
  tied <- piw_dominant_configuration(alpha)
  check(identical(tied$gamma, 1L) && all(tied$component_gamma == 1L), "Tied modes aggregate")
  check(identical(piw_dominant_configuration(
    matrix(c(1, 0, 1, 0), 2, byrow = TRUE))$gamma, 1L), "Shared prior support is allowed")

  branches <- c(finite = 0L, infinite = 0L)
  boundaries <- c(lower = 0L, interior = 0L, upper = 0L)
  for (i in seq_len(30)) {
    J <- 12L; L <- 3L; N <- 1000
    X <- matrix(rnorm((if (i %% 2) 30 else 8) * J), ncol = J)
    R0 <- cov2cor(crossprod(X))
    v <- rnorm(J) * c(.001, .02, .2)[i %% 3 + 1L]
    gamma <- sort(sample.int(J, L))
    cache <- piw_prepare_configuration(v, R0, N, gamma, piw_spectrum(R0, v))
    for (lambda in c(.01, .12, .43, .93)) {
      fitted <- piw_normal_profile(lambda, cache)
      direct <- conditional(v, R0, N, gamma, lambda)
      check(close(fitted$residual, direct$residual), "Spectral residual")
      check(close(fitted$logdet_conditional,
                  as.numeric(determinant(direct$S, logarithm = TRUE)$modulus)),
            "Conditional determinant")
      normal_at_eta <- function(eta) normal_density(direct$residual_vector,
        (1 / N + direct$active_quadratic / eta) * direct$S)
      optimized <- optimize(function(log_eta) -normal_at_eta(exp(log_eta)),
                            interval = c(-30, 30), tol = 1e-10)
      check(close(fitted$normal_loglik,
                  max(-optimized$objective, normal_at_eta(Inf))), "Profile over eta0")
      numeric_derivative <- (piw_normal_profile(lambda + 1e-6, cache)$normal_loglik -
        piw_normal_profile(lambda - 1e-6, cache)$normal_loglik) / 2e-6
      check(abs(numeric_derivative - fitted$derivative) / (1 + abs(fitted$derivative)) < 2e-6,
            "Profile derivative")
      branches[if (is.finite(fitted$eta0)) "finite" else "infinite"] <-
        branches[if (is.finite(fitted$eta0)) "finite" else "infinite"] + 1L
      for (eta in c(.01, 20, 1e4, Inf)) {
        density <- piw_inactive_loglik(eta, direct$active_quadratic,
          direct$residual, fitted$logdet_conditional, J, L, N)
        independent <- if (is.infinite(eta)) normal_at_eta(eta) else {
          t_density(direct$residual_vector,
            (direct$active_quadratic + eta / N) / (eta + L + 2) * direct$S,
            eta + L + 2)
        }
        check(close(density, independent, 1e-7), "Student-t density or its normal limit")
      }
    }
    selected <- piw_optimize_normal(cache, .001, .95)
    boundaries[selected$boundary] <- boundaries[selected$boundary] + 1L
    grid_values <- vapply(seq(.001, .95, length.out = 2001), function(lambda) {
      piw_normal_profile(lambda, cache)$normal_loglik
    }, numeric(1))
    check(selected$lambda >= .001 && selected$lambda <= .95, "Lambda bounds")
    check(selected$normal_loglik >= max(grid_values) - 1e-7, "Bounded search benchmark")
    check(selected$converged, "Constrained stationarity")
  }
  check(all(branches > 0), "Test both eta0 branches")
  check(all(boundaries > 0), "Test both lambda boundaries and an interior solution")

  # At the variance floor the profile derivative agrees from either side.
  transition <- .23
  f <- piw_normal_profile(transition, cache)
  v <- v * sqrt(((J - L) / N) / f$residual)
  cache <- piw_prepare_configuration(v, R0, N, gamma, piw_spectrum(R0, v))
  f <- piw_normal_profile(transition, cache)
  left <- (f$normal_loglik - piw_normal_profile(transition - 1e-7, cache)$normal_loglik) / 1e-7
  right <- (piw_normal_profile(transition + 1e-7, cache)$normal_loglik - f$normal_loglik) / 1e-7
  check(max(abs(c(left, right) - f$derivative)) < 1e-4, "Derivative at variance floor")
  v[gamma] <- 0
  cache <- piw_prepare_configuration(v, R0, N, gamma, piw_spectrum(R0, v))
  f <- piw_normal_profile(.3, cache)
  check(is.infinite(f$eta0) && !f$eta0_identifiable && f$variance_scale == 1 / N,
        "Zero active signal must not create variance inflation")
  fixed <- piw_optimize_normal(cache, .3, .3)
  check(fixed$lambda == .3 && fixed$boundary == "fixed", "Singleton interval")
  cache <- piw_prepare_configuration(v, diag(J), N, gamma, piw_spectrum(diag(J), v))
  f <- piw_optimize_normal(cache, 0, 1)
  check(f$lambda == 0 && f$derivative == 0, "Flat identity-reference profile")
  normal_limit <- piw_inactive_loglik(Inf, .04, .08, -.2, J, L, N)
  check(abs(piw_inactive_loglik(1e14, .04, .08, -.2, J, L, N) - normal_limit) < 1e-6,
        "Stable large-concentration t limit")

  # Integration: count actual RSS calls, retain its posterior, and independently
  # reconstruct the complete score using the fixed, ridged active reference.
  with_rss_counter <- function(expression) {
    original <- fit_rss
    calls <- 0L
    references <- list()
    testthat::local_mocked_bindings(fit_rss = function(v, R, ...) {
      calls <<- calls + 1L
      references[[calls]] <<- R
      original(v, R, ...)
    }, .package = "susieRobust", .env = environment())
    result <- eval(substitute(expression), parent.frame())
    list(result = result, calls = calls, references = references)
  }
  set.seed(93)
  R0 <- toeplitz(.7^(0:29))
  N <- 2000
  v <- .18 * R0[, 7] - .15 * R0[, 22] + rnorm(30, sd = .055)
  counted <- with_rss_counter(fit_piw_details(v, R0, N, L = 1:3, max_iter = 1000))
  fit <- counted$result
  R_rss <- (1 - 1e-4) * R0 + 1e-4 * diag(nrow(R0))
  check(counted$calls == 3L && fit$rss_fit_count == 3L, "Exactly one RSS fit per L")
  check(fit$rss_ridge == 1e-4 && identical(fit$R_rss, R_rss), "Default RSS ridge is 1e-4")
  check(all(vapply(counted$references, function(R) identical(R, R_rss), logical(1))),
        "RSS reference must use the same fixed ridge for every candidate")
  check(any(is.finite(fit$scores$eta0)), "Exercise finite plug-in concentrations end to end")
  check(any(abs(fit$scores$normal_loglik - fit$scores$inactive_loglik) > 1e-3),
        "Selection must use the t likelihood, not the normal profile")
  for (i in seq_len(3)) {
    score <- fit$scores[i, ]
    rss <- fit$fits[[i]]
    gamma <- as.integer(strsplit(score$gamma, ",", fixed = TRUE)[[1]])
    direct <- conditional(v, R0, N, gamma, score$lambda)
    inactive <- if (is.infinite(score$eta0)) {
      normal_density(direct$residual_vector, direct$S / N)
    } else {
      t_density(direct$residual_vector,
        (direct$active_quadratic + score$eta0 / N) / (score$eta0 + length(gamma) + 2) * direct$S,
        score$eta0 + length(gamma) + 2)
    }
    components <- which(rss$V > 0)
    modes <- max.col(rss$alpha, ties.method = "first")
    index <- cbind(components, modes[components])
    group <- match(modes[components], gamma)
    means <- vapply(seq_along(gamma), function(k) sum(rss$mu[index][group == k]), numeric(1))
    variances <- vapply(seq_along(gamma), function(k) {
      sum((rss$mu2[index] - rss$mu[index]^2)[group == k])
    }, numeric(1))
    active <- R_rss[gamma, gamma, drop = FALSE]
    active_loglik <- if (!length(gamma)) 0 else
      normal_density(v[gamma] - drop(active %*% means), active / N) -
        N / 2 * sum(diag(active) * variances)
    check(close(score$objective, active_loglik + inactive - sum(rss$KL)), "Complete PIW score")
  }
  best <- which(fit$scores$selected)
  check(close(fit$selected_fit$alpha, fit$fits[[best]]$alpha), "Preserve RSS alpha")
  check(close(fit$selected_fit$pip, susieR::susie_get_pip(fit$fits[[best]])), "Preserve RSS PIPs")
  eligible <- fit$scores$L[fit$scores$objective >= max(fit$scores$objective) - fit$selection_tolerance]
  check(fit$selected_L == min(eligible), "Select L by PIW evidence with deterministic ties")
  alternative <- fit_piw_details(v, R0, N, L = 1:3, lambda_min = .4, lambda_max = .6, max_iter = 1000)
  check(all(vapply(seq_len(3), function(i) identical(fit$fits[[i]]$alpha, alternative$fits[[i]]$alpha),
                   logical(1))), "Changing lambda bounds must not change the RSS candidate fits")
  public <- susie_piw(v = v, R0 = R0, N = N, L = 1:3, max_iter = 1000, keep_fits = FALSE)
  check(inherits(public, "susie") && identical(public$alpha, fit$selected_fit$alpha), "Public API")
  check(is.null(public$piw$fits), "Optional candidate-fit storage")
  check(identical(public$reported_L, length(public$sets$cs)) &&
        identical(fit$reported_L, length(fit$selected_fit$sets$cs)),
        "Reported L counts retained credible sets")
  z <- v * sqrt((N - 2) / (1 - v^2))
  from_z <- susie_piw(z = z, R0 = R0, N = N, L = 1:2, max_iter = 1000)
  from_v <- susie_piw(v = v, R0 = R0, N = N - 1, L = 1:2, max_iter = 1000)
  check(close(from_z$scores$objective, from_v$scores$objective), "z/v finite-sample equivalence")

  # An iteration-limited candidate is scored without retries or omissions.
  unridged <- fit_piw_details(v, R0, N, L = 1, rss_ridge = 0, max_iter = 1000)
  check(identical(unridged$R_rss, R0), "Explicit zero ridge preserves R0")
  incomplete <- with_rss_counter(suppressWarnings(
    fit_piw_details(v, R0, N, L = 1:3, max_iter = 1, selection = "all")))
  check(incomplete$calls == 3L && nrow(incomplete$result$scores) == 3L,
        "RSS nonconvergence does not skip, retry, or abort later candidates")
  check(all(is.finite(incomplete$result$scores$objective)) &&
          identical(incomplete$result$scores$rss_converged, c(TRUE, FALSE, FALSE)),
        "SER is recognized while incomplete multi-effect fits keep their status")
  check(all(is.na(incomplete$result$scores$rss_last_elbo_change)),
        "One RSS iteration has no finite ELBO increment to report")
  chosen <- incomplete$result$scores[incomplete$result$scores$selected, ]
  check(identical(incomplete$result$converged,
                  chosen$rss_converged && chosen$parameter_converged) &&
          !incomplete$result$diagnostics$all_candidates_converged,
        "Selected convergence accounts for exact SER and incomplete competitors")

  # Validation and fixed-reference stabilization.
  expect_error(fit_piw_details(v, R0, N, L = 1.5), "distinct integer")
  expect_error(fit_piw_details(v, R0, N, lambda_min = .4, lambda_max = .2), "lambda_max")
  expect_error(fit_piw_details(v, R0, N, lambda_init = .5), "lambda_init")
  expect_error(susie_piw(v = v, z = z, R0 = R0, N = N), "exactly one")
  shared <- fit_piw_details(v, R0, N, L = 2, prior_weights = c(1, rep(0, 29)),
    max_iter = 1000)
  check(nrow(shared$selected_fit$alpha) == 2L,
        "Component counts need not be limited by the number of positive prior weights")
  singular <- matrix(1, 6, 6)
  # Supply the exact spectrum of this rank-one matrix: LAPACK may otherwise
  # return tiny positive values for all five mathematically zero eigenvalues.
  testthat::with_mocked_bindings(
    expect_error(fit_piw_details(rep(.03, 6), singular, N, L = 1, lambda_min = 0), "lambda_min"),
    piw_spectrum = function(reference, statistic) {
      list(values = c(6, rep(0, 5)),
           projected_squared = c(sum(statistic)^2 / 6, rep(0, 5)))
    }, .package = "susieRobust")
  ridge <- fit_piw_details(rep(.03, 6), singular, N, L = 1:2, rss_ridge = 1e-4)
  check(close(ridge$R_rss, (1 - 1e-4) * singular + 1e-4 * diag(6)), "Fixed RSS ridge")
  check(all(is.finite(ridge$scores$objective)), "Singular full reference with positive shrinkage")

})
