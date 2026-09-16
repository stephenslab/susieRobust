# AIW likelihood calculations and a normal approximation used for initialization.
# The joint Student-t optimizer is in aiw-optimization.R.

# Exact finite-eta density and derivatives, with a fourth-order expansion in
# inverse eta near infinity. This avoids cancellation in both the gamma ratio
# and the gradient as the finite density approaches the Gaussian boundary.
aiw_t_value <- function(eta0, summary, cache) {
  eta0 <- unname(eta0)
  J <- cache$J
  K <- cache$L
  N <- cache$N
  active <- N * summary$active_quadratic
  total <- N * (summary$active_quadratic + summary$residual)
  active_prime <- N * summary$active_derivative
  total_prime <- N * (summary$active_derivative + summary$residual_derivative)
  if (is.infinite(eta0) || eta0 > 1000 * max(J, total, 1)) {
    coefficients <- cache$gamma_expansion
    derivatives <- numeric(4L)
    for (m in seq_len(4L)) {
      coefficients[m] <- coefficients[m] +
        (-1)^m * (active^(m + 1L) - total^(m + 1L)) / (2 * (m + 1L)) +
        (-1)^(m + 1L) * ((K + 2) * active^m - (J + 2) * total^m) / (2 * m)
      derivatives[m] <- (-1)^m *
        (active^m * active_prime - total^m * total_prime) / 2 +
        (-1)^(m + 1L) * ((K + 2) * active^(m - 1L) * active_prime -
          (J + 2) * total^(m - 1L) * total_prime) / 2
    }
    inverse_eta <- 1 / eta0
    powers <- inverse_eta^(1:4)
    return(list(
      inactive_loglik = -(J - K) / 2 * log(2 * pi / N) -
        summary$logdet_conditional / 2 - N * summary$residual / 2 +
        sum(coefficients * powers),
      lambda_derivative = -summary$logdet_derivative / 2 -
        N * summary$residual_derivative / 2 + sum(derivatives * powers),
      inverse_eta_derivative = sum((1:4) * coefficients * inverse_eta^(0:3))))
  }
  numerator <- eta0 + active
  denominator <- eta0 + total
  derivative_eta <- (digamma((eta0 + J + 2) / 2) -
    digamma((eta0 + K + 2) / 2) -
    log1p(N * summary$residual / numerator) +
    (K + 2 - active) / numerator - (J + 2 - total) / denominator) / 2
  list(
    inactive_loglik = aiw_inactive_loglik(eta0, summary$active_quadratic,
      summary$residual, summary$logdet_conditional, J, K, N),
    lambda_derivative = -summary$logdet_derivative / 2 +
      (eta0 + K + 2) * active_prime / (2 * numerator) -
      (eta0 + J + 2) * total_prime / (2 * denominator),
    inverse_eta_derivative = -eta0^2 * derivative_eta)
}

# Bernoulli-polynomial coefficients of the log-gamma ratio about eta = Inf.
aiw_gamma_expansion <- function(J, K) {
  bernoulli <- function(x) c(x^2 - x + 1 / 6,
    x^3 - 1.5 * x^2 + x / 2,
    x^4 - 2 * x^3 + x^2 - 1 / 30,
    x^5 - 2.5 * x^4 + 5 * x^3 / 3 - x / 6)
  m <- 1:4
  (-1)^(m + 1L) * 2^m *
    (bernoulli((J + 2) / 2) - bernoulli((K + 2) / 2)) / (m * (m + 1L))
}

# Multiple bounded local searches check for competing maxima; they do not
# certify the global optimum of a potentially nonconcave profile. Both exact
# endpoints are always scored. No RSS fit or matrix factorization occurs here.
aiw_optimize_lambda <- function(cache, lambda_min, lambda_max,
                                   lambda_init = NULL, optimizer_starts = 5L,
                                   optimizer_control = list(), eta0_fixed = NULL) {
  evaluations <- 0L
  evaluate <- function(lambda) {
    evaluations <<- evaluations + 1L
    aiw_normal_profile(lambda, cache, eta0_fixed)
  }
  if (lambda_min == lambda_max) {
    result <- evaluate(lambda_min)
    result$boundary <- "fixed"
    result$converged <- TRUE
    result$scaled_stationarity_error <- 0
    result$evaluations <- evaluations
    result$candidates <- data.frame(lambda = lambda_min,
      normal_loglik = result$normal_loglik, source = "fixed", convergence = 0L)
    return(result)
  }
  span <- lambda_max - lambda_min
  from_position <- function(position) {
    min(lambda_max, max(lambda_min, lambda_min + span * position))
  }
  midpoint <- (lambda_min + lambda_max) / 2
  geometric <- if (lambda_min > 0) sqrt(lambda_min * lambda_max) else midpoint
  if (is.null(lambda_init)) lambda_init <- geometric
  starts <- unique(c(lambda_init, lambda_min, lambda_max, midpoint, geometric))
  if (length(starts) < optimizer_starts) {
    starts <- unique(c(starts, seq(lambda_min, lambda_max,
                                  length.out = optimizer_starts + 2L)))
  }
  starts <- utils::head(starts, optimizer_starts)
  control <- utils::modifyList(
    list(maxit = 200L, factr = 1e5, pgtol = 1e-8), optimizer_control)
  candidates <- list()
  add_candidate <- function(lambda, source, convergence = NA_integer_) {
    value <- evaluate(lambda)
    candidates[[length(candidates) + 1L]] <<- data.frame(
      lambda = lambda, normal_loglik = value$normal_loglik,
      source = source, convergence = convergence)
  }
  add_candidate(lambda_min, "lower endpoint")
  add_candidate(lambda_max, "upper endpoint")
  objective <- function(position) {
    -evaluate(from_position(position))$normal_loglik
  }
  gradient <- function(position) {
    -span * evaluate(from_position(position))$derivative
  }
  for (start in starts) {
    add_candidate(start, "start")
    optimized <- stats::optim(
      (start - lambda_min) / span, objective, gradient,
      method = "L-BFGS-B", lower = 0, upper = 1, control = control)
    add_candidate(from_position(optimized$par),
                  "L-BFGS-B", optimized$convergence)
  }
  # Brent supplies an independent derivative-free search, useful near the floor.
  brent <- stats::optimize(objective, interval = c(0, 1), tol = 1e-9)
  add_candidate(from_position(brent$minimum), "Brent", 0L)
  candidates <- do.call(rbind, candidates)
  best <- which.max(candidates$normal_loglik)
  # Resolve only roundoff-sized objective ties, favoring smaller shrinkage.
  tied <- which(candidates$normal_loglik >= candidates$normal_loglik[best] -
                  16 * .Machine$double.eps *
                  max(1, abs(candidates$normal_loglik[best])))
  best <- tied[which.min(candidates$lambda[tied])]
  result <- evaluate(candidates$lambda[best])
  position <- (result$lambda - lambda_min) / span
  result$boundary <- if (position <= 1e-8) "lower" else if (position >= 1 - 1e-8) {
    "upper"
  } else "interior"
  violation <- switch(result$boundary,
    lower = max(result$derivative, 0),
    upper = max(-result$derivative, 0),
    interior = abs(result$derivative)) * span
  result$converged <- violation <= 1e-5 * max(1, abs(result$normal_loglik))
  result$scaled_stationarity_error <- violation
  result$evaluations <- evaluations
  result$candidates <- candidates
  result
}

# All lambda-dependent work below consists of O(J + L) scalar operations.
# The profile includes the determinant: minimizing the residual alone would
# optimize a different objective. The derivative remains continuous at the
# variance floor, even though the formula for eta0 changes there.
aiw_normal_profile <- function(lambda, cache, eta0_fixed = NULL) {
  summary <- aiw_reference_summary(lambda, cache)
  active_quadratic <- summary$active_quadratic
  residual <- summary$residual
  logdet_conditional <- summary$logdet_conditional
  variance_scale <- if (cache$eta0_identifiable) {
    max(1 / cache$N, residual / cache$inactive_dimension)
  } else {
    1 / cache$N
  }
  eta0 <- if (!cache$eta0_identifiable ||
              residual / cache$inactive_dimension <= 1 / cache$N) {
    Inf
  } else {
    active_quadratic / (residual / cache$inactive_dimension - 1 / cache$N)
  }
  if (!is.null(eta0_fixed)) {
    eta0 <- eta0_fixed
    variance_scale <- 1 / cache$N + active_quadratic / eta0
  }
  residual_derivative <- summary$residual_derivative
  logdet_derivative <- summary$logdet_derivative
  # Profiling cancels the scale derivative by the envelope theorem. A fixed
  # finite eta0 does not: its scale changes with the active quadratic in lambda.
  scale_derivative <- if (is.null(eta0_fixed) || is.infinite(eta0_fixed)) 0 else
    summary$active_derivative / eta0_fixed
  list(
    lambda = lambda, eta0 = eta0,
    eta0_status = if (!is.null(eta0_fixed)) "fixed" else
      if (!cache$eta0_identifiable) "unidentifiable" else
        if (is.infinite(eta0)) "sampling_floor" else "estimated",
    eta0_identifiable = cache$eta0_identifiable,
    variance_scale = variance_scale,
    active_quadratic = active_quadratic, residual = residual,
    logdet_conditional = logdet_conditional,
    normal_loglik = -0.5 * (cache$inactive_dimension * log(2 * pi) +
      logdet_conditional + cache$inactive_dimension * log(variance_scale) +
      residual / variance_scale),
    derivative = -0.5 * (logdet_derivative + residual_derivative / variance_scale +
      (cache$inactive_dimension - residual / variance_scale) *
        scale_derivative / variance_scale)
  )
}

# Cached spectral summaries shared by the normal initialization and t objective.
aiw_reference_summary <- function(lambda, cache) {
  full_values <- (1 - lambda) * cache$reference$values + lambda
  active_values <- (1 - lambda) * cache$active$values + lambda
  if (any(full_values <= 0) || any(active_values <= 0)) {
    stop("The shrunken reference must be positive definite at every lambda")
  }
  full_quadratic <- sum(cache$reference$projected_squared / full_values)
  active_quadratic <- sum(cache$active$projected_squared / active_values)
  residual <- full_quadratic - active_quadratic
  roundoff <- 64 * .Machine$double.eps *
    max(full_quadratic, active_quadratic, .Machine$double.xmin)
  if (residual < -roundoff) {
    stop("A negative conditional residual exceeds roundoff; increase lambda_min")
  }
  residual <- max(residual, 0)
  logdet_conditional <- sum(log(full_values)) - sum(log(active_values))
  residual_derivative <-
    -sum(cache$reference$projected_squared * (1 - cache$reference$values) /
           full_values^2) +
    sum(cache$active$projected_squared * (1 - cache$active$values) /
          active_values^2)
  logdet_derivative <- sum((1 - cache$reference$values) / full_values) -
    sum((1 - cache$active$values) / active_values)
  active_derivative <- -sum(cache$active$projected_squared *
    (1 - cache$active$values) / active_values^2)
  list(active_quadratic = active_quadratic, residual = residual,
    logdet_conditional = logdet_conditional,
    active_derivative = active_derivative, residual_derivative = residual_derivative,
    logdet_derivative = logdet_derivative)
}

aiw_prepare_configuration <- function(v, R0, N, gamma, reference) {
  list(reference = reference,
       active = if (length(gamma)) aiw_spectrum(R0[gamma, gamma, drop = FALSE], v[gamma]) else
         list(values = numeric(), projected_squared = numeric()),
       gamma_expansion = aiw_gamma_expansion(length(v), length(gamma)),
       eta0_identifiable = any(v[gamma] != 0),
       inactive_dimension = length(v) - length(gamma),
       J = length(v), L = length(gamma), N = N)
}

# The normalized AIW t density. lbeta avoids subtracting two nearly equal
# large lgamma values; aiw_t_value adds stable derivatives and the expansion.
aiw_inactive_loglik <- function(eta0, active_quadratic, residual,
                                   logdet_conditional, J, L, N) {
  if (length(eta0) != 1L || is.na(eta0) || eta0 <= 0) {
    stop("eta0 must be positive or Inf")
  }
  inactive_dimension <- J - L
  if (is.infinite(eta0)) {
    return(-inactive_dimension / 2 * log(2 * pi / N) -
             logdet_conditional / 2 - N * residual / 2)
  }
  degrees_of_freedom <- eta0 + L + 2
  scale_numerator <- active_quadratic + eta0 / N
  lgamma(inactive_dimension / 2) -
    lbeta(degrees_of_freedom / 2, inactive_dimension / 2) -
    inactive_dimension / 2 * log(pi) - logdet_conditional / 2 -
    inactive_dimension / 2 * log(scale_numerator) -
    (degrees_of_freedom / 2 + inactive_dimension / 2) *
      log1p(residual / scale_numerator)
}

aiw_spectrum <- function(reference, statistic) {
  decomposition <- eigen(reference, symmetric = TRUE)
  tolerance <- 1e-8 * max(1, max(abs(decomposition$values)))
  if (min(decomposition$values) < -tolerance) {
    stop("R0 must be positive semidefinite; repair the reference before fitting")
  }
  # Only negative eigenvalues consistent with roundoff are truncated.
  list(values = pmax(decomposition$values, 0),
       projected_squared = drop(crossprod(decomposition$vectors, statistic))^2)
}
