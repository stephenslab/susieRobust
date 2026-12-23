# Constrained IW parameter search, followed by feasible stationarity checks.
# The mathematical objective is defined separately in iw-likelihood.R.

iw_optimize_parameters <- function(
    current_eta0, current_lambda, v, R0, reference_spectrum, N, effects,
    eta0_bounds, lambda_min, lambda_max,
    optimizer_starts = 3L, optimizer_control = list(),
    lambda_fixed = NULL, eta0_fixed = NULL, posterior_moments = NULL) {
  iw_validate_fixed(lambda_fixed, eta0_fixed)
  if (is.null(lambda_fixed) && lambda_min == lambda_max) lambda_fixed <- lambda_min
  free <- c(is.null(eta0_fixed), is.null(lambda_fixed))
  if (is.null(posterior_moments)) posterior_moments <- list(
    expected_b_R0_b = iw_second_moment_matrix(effects, R0),
    expected_b_squared = iw_second_moment_identity(effects),
    expected_v_b_squared = iw_second_moment_along_v(effects, v))

  # A numerical offset supports an exact zero lower bound without changing
  # the model or its admissible lambda interval.
  lambda_offset <- if (lambda_min > 0) 0 else 1e-6
  objective_evaluations <- 0L

  # L-BFGS-B asks for the value and gradient at the same point.
  last <- value <- NULL
  evaluate <- function(parameters) {
    if (identical(parameters, last)) return(value)
    objective_evaluations <<- objective_evaluations + 1L
    eta0 <- if (free[1L]) {
      min(max(exp(parameters[1L]), eta0_bounds[1L]), eta0_bounds[2L])
    } else eta0_fixed
    lambda <- if (free[2L]) {
      min(max(exp(parameters[2L]) - lambda_offset, lambda_min), lambda_max)
    } else lambda_fixed
    value <<- iw_profiled_objective(eta0, lambda, v, N, reference_spectrum,
                                    posterior_moments)
    last <<- parameters
    value
  }

  negative_objective <- function(parameters) {
    value <- evaluate(parameters)$objective
    if (is.finite(value)) -value else 1e100
  }

  negative_gradient <- function(parameters) {
    fit <- evaluate(expand_parameters(parameters))
    if (!is.finite(fit$objective)) return(numeric(sum(free)))
    # The first score is already in log eta0 coordinates.
    -(fit$gradient * c(1, fit$lambda + lambda_offset))[free]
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
    list(maxit = 100L, factr = 1e7),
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
        gr = negative_gradient,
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
  stationarity <- iw_stationarity(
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

# Independently check feasible directional derivatives in log coordinates.
# Boundary maxima and fixed coordinates satisfy stationarity without a zero
# unconstrained gradient. An optimizer's return code alone is insufficient.
iw_stationarity <- function(parameters, objective, lower, upper, free) {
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
