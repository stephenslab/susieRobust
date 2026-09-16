# IW: optimize the free parameters of the q(omega)-profiled ELBO.
# Spectral reference calculations and posterior moments follow the optimizer.

# Maximize the q(omega)-profiled ELBO over free eta0/lambda coordinates while
# q(b) is fixed. The quantities involving q(b) are computed only once here.
collapsed_r_optimize_eta0_lambda <- function(
    current_eta0, current_lambda, v, R0, reference_spectrum, N, effects,
    eta0_bounds, lambda_min, lambda_max,
    optimizer_starts = 3L, optimizer_control = list(),
    lambda_fixed = NULL, eta0_fixed = NULL) {
  collapsed_r_validate_fixed(lambda_fixed, eta0_fixed)
  if (is.null(lambda_fixed) && lambda_min == lambda_max) lambda_fixed <- lambda_min
  free <- c(is.null(eta0_fixed), is.null(lambda_fixed))
  expected_b_R0_b <- collapsed_r_second_moment_matrix(effects, R0)
  expected_b_squared <- collapsed_r_second_moment_identity(effects)
  expected_v_b_squared <- collapsed_r_second_moment_along_v(effects, v)

  # Use comparable relative steps for eta0 and shrinkage. The default optim
  # difference of 0.001 on raw lambda is as large as many fitted lambdas.
  # A numerical offset supports an exact zero lower bound without changing
  # the model or its admissible lambda interval.
  lambda_offset <- if (lambda_min > 0) 0 else 1e-6
  objective_evaluations <- 0L

  evaluate <- function(parameters) {
    objective_evaluations <<- objective_evaluations + 1L
    eta0 <- if (free[1L]) {
      min(max(exp(parameters[1L]), eta0_bounds[1L]), eta0_bounds[2L])
    } else eta0_fixed
    lambda <- if (free[2L]) {
      min(max(exp(parameters[2L]) - lambda_offset, lambda_min), lambda_max)
    } else lambda_fixed
    reference <- collapsed_r_reference_summary(
      reference_spectrum, lambda
    )
    if (is.null(reference)) {
      return(list(objective = -Inf))
    }

    expected_b_Rbar_b <-
      (1 - lambda) * expected_b_R0_b +
      lambda * expected_b_squared
    chi <- max(0, N * (
      eta0 * expected_b_Rbar_b + N * expected_v_b_squared))
    shape <- (eta0 + 3) / 2
    log_integral <- collapsed_r_gig_log_integral(shape, chi)
    objective <-
      collapsed_r_log_null_t(v, N, eta0, reference) +
      log_integral

    list(
      objective = objective,
      eta0 = eta0,
      lambda = lambda,
      shape = shape,
      chi = chi,
      log_integral = log_integral,
      expected_b_R0_b = expected_b_R0_b,
      expected_b_squared = expected_b_squared,
      expected_b_Rbar_b = expected_b_Rbar_b,
      expected_v_b_squared = expected_v_b_squared,
      reference = reference
    )
  }

  negative_objective <- function(parameters) {
    value <- evaluate(parameters)$objective
    if (is.finite(value)) -value else 1e100
  }

  log_eta0_bounds <- log(eta0_bounds)
  current_parameters <- c(
    if (free[1L]) log(min(max(current_eta0, eta0_bounds[1L]), eta0_bounds[2L])) else 0,
    if (free[2L]) log(min(max(current_lambda, lambda_min), lambda_max) + lambda_offset) else 0
  )
  lower <- c(log_eta0_bounds[1L], log(lambda_min + lambda_offset))
  upper <- c(log_eta0_bounds[2L], log(lambda_max + lambda_offset))
  expand_parameters <- function(parameters) {
    result <- current_parameters
    result[free] <- parameters
    result
  }

  # These are independent optimizer starts, not a parameter grid. The current
  # iterate is always included, followed by the two lambda boundaries and a
  # central point if the caller requests more starts.
  proposed_starts <- rbind(
    current_parameters,
    c(current_parameters[1L], log(lambda_min + lambda_offset)),
    c(current_parameters[1L], log(lambda_max + lambda_offset)),
    c(mean(log_eta0_bounds), log((lambda_min + lambda_max) / 2 + lambda_offset)),
    c(mean(log_eta0_bounds), current_parameters[2L])
  )
  proposed_starts <- unique(proposed_starts)
  proposed_starts[, !free] <- 0
  proposed_starts <- unique(proposed_starts)
  starts <- proposed_starts[
    seq_len(min(as.integer(optimizer_starts), nrow(proposed_starts))),
    , drop = FALSE
  ]

  control <- utils::modifyList(
    list(maxit = 100L, factr = 1e7, ndeps = c(1e-4, 1e-4)),
    optimizer_control
  )
  # Keep the two-dimensional convention for controls, but optimize only free
  # coordinates. No numerical optimizer is called when both values are fixed.
  for (name in c("ndeps", "parscale")) {
    if (!is.null(control[[name]]) && length(control[[name]]) == 2L) {
      control[[name]] <- control[[name]][free]
    }
  }
  candidates <- vector("list", 0L)
  optimizer_results <- vector("list", nrow(starts))

  add_candidate <- function(parameters, source, convergence = NA_integer_) {
    value <- evaluate(parameters)
    if (is.finite(value$objective)) {
      value$source <- source
      value$convergence <- convergence
      candidates[[length(candidates) + 1L]] <<- value
    }
  }

  for (start_index in seq_len(nrow(starts))) {
    start <- starts[start_index, ]
    add_candidate(start, source = if (any(free)) "start" else "fixed")
    if (!any(free)) next

    optimized <- tryCatch(
      stats::optim(
        par = start[free],
        fn = function(parameters) negative_objective(expand_parameters(parameters)),
        method = "L-BFGS-B",
        lower = lower[free],
        upper = upper[free],
        control = control
      ),
      error = function(error) list(par = NULL, convergence = 100L,
                                  message = conditionMessage(error))
    )
    optimizer_results[start_index] <- list(optimized)
    if (!is.null(optimized$par)) {
      add_candidate(
        expand_parameters(optimized$par),
        source = "optimized",
        convergence = optimized$convergence
      )
    }
  }

  if (!length(candidates)) {
    stop(
      "No admissible (eta0, lambda) candidate was found; ",
      "check R0 and the lambda bounds"
    )
  }

  objectives <- vapply(candidates, `[[`, numeric(1), "objective")
  best_objective <- max(objectives)
  tied <- which(objectives >= best_objective - 1e-8)
  best <- tied[which.min(vapply(
    candidates[tied], `[[`, numeric(1), "lambda"
  ))]
  selected <- candidates[[best]]

  boundary_tolerance <- 1e-7 * max(1, lambda_max - lambda_min)
  selected$lambda_boundary <- if (!free[2L]) "fixed" else if (
    abs(selected$lambda - lambda_min) <= boundary_tolerance
  ) {
    "lower"
  } else if (
    abs(selected$lambda - lambda_max) <= boundary_tolerance
  ) {
    "upper"
  } else {
    "interior"
  }
  selected$eta0_boundary <- if (!free[1L]) "fixed" else if (
    abs(log(selected$eta0) - log_eta0_bounds[1L]) <= 1e-6
  ) {
    "lower"
  } else if (
    abs(log(selected$eta0) - log_eta0_bounds[2L]) <= 1e-6
  ) {
    "upper"
  } else {
    "interior"
  }
  selected_parameters <- c(
    if (free[1L]) log(selected$eta0) else 0,
    if (free[2L]) log(selected$lambda + lambda_offset) else 0)
  stationarity <- collapsed_r_stationarity(
    selected_parameters, function(x) evaluate(x)$objective, lower, upper, free)
  selected$stationarity_error <- stationarity$error
  selected$stationarity_tolerance <- 1e-4 * max(1, abs(selected$objective))
  selected$converged <- is.finite(stationarity$error) &&
    stationarity$error <= selected$stationarity_tolerance
  selected$parameter_status <- if (!any(free)) "fixed" else
    if (selected$converged) "converged" else "not_converged"
  selected$number_of_objective_evaluations <- objective_evaluations
  selected$optimizer_results <- optimizer_results
  selected
}

# Compute the spectral quantities needed by every null-t evaluation. Tiny
# negative eigenvalues caused by roundoff are set to zero; a materially
# negative eigenvalue indicates that R0 is not a valid LD matrix.
collapsed_r_prepare_reference_spectrum <- function(v, R0) {
  decomposition <- eigen(R0, symmetric = TRUE)
  eigenvalues <- decomposition$values
  scale <- max(1, max(abs(eigenvalues)))
  tolerance <- sqrt(.Machine$double.eps) * scale

  if (min(eigenvalues) < -tolerance) {
    stop(sprintf(
      paste0(
        "R0 is not positive semidefinite: its smallest eigenvalue is %.4g. ",
        "Repair R0 before fitting."
      ),
      min(eigenvalues)
    ))
  }
  eigenvalues[eigenvalues < 0] <- 0
  projected_v <- as.numeric(crossprod(decomposition$vectors, v))

  list(
    eigenvalues = eigenvalues,
    projected_v_squared = projected_v^2
  )
}

collapsed_r_make_Rbar <- function(R0, lambda) {
  Rbar <- (1 - lambda) * R0
  diag(Rbar) <- diag(Rbar) + lambda
  (Rbar + t(Rbar)) / 2
}

# Evaluate log|Rbar(lambda)| and v' Rbar(lambda)^{-1} v using the spectrum.
collapsed_r_reference_summary <- function(reference_spectrum, lambda) {
  regularized_eigenvalues <-
    (1 - lambda) * reference_spectrum$eigenvalues + lambda
  if (any(!is.finite(regularized_eigenvalues)) ||
      any(regularized_eigenvalues <= 0)) {
    return(NULL)
  }

  list(
    quadratic_form = sum(
      reference_spectrum$projected_v_squared / regularized_eigenvalues
    ),
    log_determinant = sum(log(regularized_eigenvalues))
  )
}

collapsed_r_log_null_t <- function(
    v, N, eta0, reference_summary) {
  number_of_variants <- length(v)
  # Explicitly fixed concentrations can exceed the usual estimation range.
  # Avoid cancellation between two enormous lgamma values in that regime.
  if (eta0 > 1e8) {
    return(lgamma(number_of_variants / 2) -
      lbeta((eta0 + 2) / 2, number_of_variants / 2) -
      number_of_variants / 2 * (log(pi) + log(eta0) - log(N)) -
      reference_summary$log_determinant / 2 -
      (eta0 + number_of_variants + 2) / 2 *
        log1p(N * reference_summary$quadratic_form / eta0))
  }
  log_determinant_scale <-
    number_of_variants * log(eta0 / (N * (eta0 + 2))) +
    reference_summary$log_determinant

  lgamma((eta0 + number_of_variants + 2) / 2) -
    lgamma((eta0 + 2) / 2) -
    number_of_variants / 2 * log((eta0 + 2) * pi) -
    0.5 * log_determinant_scale -
    (eta0 + number_of_variants + 2) / 2 *
      log1p(N * reference_summary$quadratic_form / eta0)
}

# Independently check feasible directional derivatives in log coordinates.
# Boundary maxima and fixed coordinates satisfy stationarity without a zero
# unconstrained gradient. An optimizer's return code alone is insufficient.
collapsed_r_stationarity <- function(parameters, objective, lower, upper, free) {
  if (!any(free)) return(list(error = 0))
  center <- objective(parameters)
  violations <- vapply(which(free), function(i) {
    step <- min(1e-4, (upper[i] - lower[i]) / 4)
    if (!is.finite(step) || step <= 0) return(Inf)
    left <- right <- parameters
    left[i] <- max(lower[i], parameters[i] - step)
    right[i] <- min(upper[i], parameters[i] + step)
    if (parameters[i] - lower[i] <= 1e-8) {
      max(0, (objective(right) - center) / (right[i] - parameters[i]))
    } else if (upper[i] - parameters[i] <= 1e-8) {
      max(0, (objective(left) - center) / (parameters[i] - left[i]))
    } else {
      abs((objective(right) - objective(left)) / (right[i] - left[i]))
    }
  }, numeric(1))
  list(error = max(violations))
}

# E_q(b' A b), evaluated without forming E_q(bb').
collapsed_r_second_moment_matrix <- function(effects, A) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- as.numeric(crossprod(total_mean, A %*% total_mean))
  diagonal <- diag(A)

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment * diagonal) -
      as.numeric(crossprod(effect$mean, A %*% effect$mean))
  }

  value
}

# E_q(b' b). This is the identity-matrix specialization of the function above.
collapsed_r_second_moment_identity <- function(effects) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- sum(total_mean^2)

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment) -
      sum(effect$mean^2)
  }

  value
}

# E_q{(v' b)^2}; vv' never needs to be formed for this calculation.
collapsed_r_second_moment_along_v <- function(effects, v) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- sum(v * total_mean)^2

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment * v^2) -
      sum(v * effect$mean)^2
  }

  max(0, value)
}
