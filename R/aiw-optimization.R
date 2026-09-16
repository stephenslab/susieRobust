# AIW parameter-method dispatch, followed by the normal and joint t searches.
# Both methods evaluate the final candidate using the inactive Student-t density.

aiw_optimize_parameters <- function(
    cache, lambda_min, lambda_max, lambda_init = NULL, optimizer_starts = 5L,
    optimizer_control = list(), eta0_fixed = NULL, eta0_min = 1e-6,
    parameter_method = c("normal", "joint_t")) {
  parameter_method <- match.arg(parameter_method)
  if (parameter_method == "joint_t") {
    result <- aiw_optimize_joint_t(cache, lambda_min, lambda_max, lambda_init,
      optimizer_starts, optimizer_control, eta0_fixed, eta0_min)
  } else {
    result <- aiw_optimize_normal(cache, lambda_min, lambda_max, lambda_init,
      optimizer_starts, optimizer_control, eta0_fixed)
    result$inactive_loglik <- aiw_t_value(result$eta0,
      aiw_reference_summary(result$lambda, cache), cache)$inactive_loglik
    result$lambda_converged <- result$converged
    result$lambda_stationarity_error <- result$scaled_stationarity_error
    # eta0 is maximized analytically in the normal working model. If the active
    # quadratic is zero, every eta0 gives the same normal likelihood; retain
    # the Inf convention and the separate "unidentifiable" status.
    result$eta0_converged <- TRUE
    result$eta0_stationarity_error <- 0
    result$eta0_min <- NA_real_
    result$objective_type <- "inactive_normal_profile"
  }
  result$parameter_method <- parameter_method
  result
}

# Multiple bounded local searches check for competing maxima; they do not
# certify the global optimum of a potentially nonconcave profile. Both exact
# endpoints are always scored. No RSS fit or matrix factorization occurs here.
aiw_optimize_normal <- function(cache, lambda_min, lambda_max,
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

# Jointly optimize the inactive Student-t likelihood, including all boundaries.
aiw_optimize_joint_t <- function(
    cache, lambda_min, lambda_max, lambda_init = NULL, optimizer_starts = 5L,
    optimizer_control = list(), eta0_fixed = NULL, eta0_min = 1e-6,
    normal_start = NULL) {
  if (!is.null(eta0_fixed)) eta0_min <- 1e-6
  if (is.null(normal_start)) {
    normal_start <- aiw_optimize_normal(cache, lambda_min, lambda_max,
      lambda_init, optimizer_starts, optimizer_control, eta0_fixed)
  }
  lambda_span <- lambda_max - lambda_min
  eta_scale <- if (is.finite(normal_start$eta0)) {
    max(1, min(1e5, normal_start$eta0))
  } else max(1, min(1e5, cache$N * normal_start$active_quadratic))
  # rho = eta_scale / (eta0 + eta_scale) includes eta0 = Inf at zero.
  rho_max <- eta_scale / (eta0_min + eta_scale)
  free <- c(lambda_span > 0, is.null(eta0_fixed))
  evaluations <- 0L
  candidates <- list()
  last_lambda <- NULL
  last_summary <- NULL
  encode <- function(lambda, eta0) c(
    if (lambda_span > 0) (lambda - lambda_min) / lambda_span else 0,
    if (is.infinite(eta0)) 0 else eta_scale / (eta0 + eta_scale) / rho_max)
  decode <- function(position) {
    position <- pmin(1, pmax(0, position))
    lambda <- lambda_min + lambda_span * position[1L]
    eta0 <- if (!is.null(eta0_fixed)) eta0_fixed else {
      rho <- rho_max * position[2L]
      if (position[2L] == 0) Inf else if (position[2L] == 1) eta0_min else
        eta_scale * (1 - rho) / rho
    }
    c(lambda = lambda, eta0 = eta0)
  }
  evaluate <- function(position) {
    parameters <- decode(position)
    if (is.null(last_lambda) || parameters[1L] != last_lambda) {
      last_summary <<- aiw_reference_summary(parameters[1L], cache)
      last_lambda <<- parameters[1L]
    }
    value <- aiw_t_value(parameters[2L], last_summary, cache)
    rho <- rho_max * min(1, max(0, position[2L]))
    # At a user-specified floor near machine precision, rho may round to one.
    # Recover the same chain rule from the decoded finite concentration.
    inverse_eta_slope <- if (rho == 1) {
      rho_max / eta_scale * (1 + eta_scale / parameters[2L])^2
    } else rho_max / (eta_scale * (1 - rho)^2)
    gradient <- c(value$lambda_derivative * lambda_span,
      if (free[2L]) value$inverse_eta_derivative *
        inverse_eta_slope else 0)
    evaluations <<- evaluations + 1L
    list(lambda = unname(parameters[1L]), eta0 = unname(parameters[2L]),
      value = value, summary = last_summary, gradient = gradient)
  }
  add_candidate <- function(position, source, convergence = NA_integer_,
                            message = "") {
    result <- evaluate(position)
    candidates[[length(candidates) + 1L]] <<- data.frame(
      lambda = result$lambda, eta0 = result$eta0,
      inactive_loglik = result$value$inactive_loglik,
      lambda_position = position[1L], eta0_position = position[2L],
      source = source, convergence = convergence, message = message)
    result
  }
  initial_eta <- if (!is.null(eta0_fixed)) eta0_fixed else
    max(eta0_min, normal_start$eta0)
  initial <- encode(normal_start$lambda, initial_eta)
  initial[!free] <- 0
  seed <- add_candidate(initial, "normal initialization")
  objective_scale <- max(1, cache$J, abs(seed$value$inactive_loglik))
  control <- utils::modifyList(
    list(maxit = 200L, factr = 1e5, pgtol = 1e-8), optimizer_control)

  search <- function(position, varying, source, brent = FALSE) {
    add_candidate(position, paste(source, "start"))
    if (!any(varying)) return(invisible(NULL))
    assemble <- function(x) { z <- position; z[varying] <- x; z }
    objective <- function(x) -evaluate(assemble(x))$value$inactive_loglik / objective_scale
    gradient <- function(x) -evaluate(assemble(x))$gradient[varying] / objective_scale
    result <- tryCatch(stats::optim(position[varying], objective, gradient,
      method = "L-BFGS-B", lower = rep(0, sum(varying)),
      upper = rep(1, sum(varying)), control = control), error = identity)
    if (inherits(result, "error")) {
      add_candidate(position, source, 100L, conditionMessage(result))
    } else {
      add_candidate(assemble(result$par), source, result$convergence,
                    if (is.null(result$message)) "" else result$message)
    }
    if (brent && sum(varying) == 1L) {
      result <- stats::optimize(objective, c(0, 1), tol = 1e-10)
      add_candidate(assemble(result$minimum), paste(source, "Brent"), 0L)
    }
    invisible(NULL)
  }
  if (any(free)) {
    eta_seed <- if (is.finite(initial_eta)) initial_eta else eta_scale
    eta_starts <- pmax(eta0_min, eta_seed * c(1, .1, 10, .01, 100))
    lambda_starts <- c(normal_start$lambda, normal_start$lambda,
      normal_start$lambda, lambda_min + lambda_span / 2,
      if (lambda_min > 0) sqrt(lambda_min * lambda_max) else lambda_min)
    starts <- lapply(seq_len(optimizer_starts), function(i) {
      k <- (i - 1L) %% length(eta_starts) + 1L
      z <- encode(lambda_starts[k], eta_starts[k])
      z[!free] <- 0
      z
    })
    for (i in seq_along(starts)) search(starts[[i]], free,
      paste("joint", i), brent = i == 1L && sum(free) == 1L)
    # Search each face independently; corners are retained explicitly.
    for (coordinate in which(free)) {
      for (endpoint in c(0, 1)) {
        z <- initial
        z[coordinate] <- endpoint
        varying <- free
        varying[coordinate] <- FALSE
        search(z, varying, paste("boundary", coordinate, endpoint), brent = TRUE)
      }
    }
    for (x in if (free[1L]) c(0, 1) else 0) {
      for (y in if (free[2L]) c(0, 1) else 0) {
        add_candidate(c(x, y), "corner")
      }
    }
  }
  candidates <- do.call(rbind, candidates)
  best <- which.max(candidates$inactive_loglik)
  # Only floating-point ties are resolved; prefer the infinite limit when tied.
  tolerance <- 32 * .Machine$double.eps *
    max(1, abs(candidates$inactive_loglik[best]))
  tied <- which(candidates$inactive_loglik >=
                  candidates$inactive_loglik[best] - tolerance)
  best <- tied[order(-candidates$eta0[tied], candidates$lambda[tied])[1L]]
  position <- unlist(candidates[best, c("lambda_position", "eta0_position")],
                     use.names = FALSE)
  result <- evaluate(position)
  violation <- numeric(2L)
  for (i in which(free)) {
    violation[i] <- if (position[i] <= 1e-10) max(result$gradient[i], 0) else
      if (position[i] >= 1 - 1e-10) max(-result$gradient[i], 0) else
        abs(result$gradient[i])
  }
  lambda_boundary <- if (!free[1L]) "fixed" else
    if (position[1L] <= 1e-10) "lower" else
      if (position[1L] >= 1 - 1e-10) "upper" else "interior"
  eta_status <- if (!free[2L]) "fixed" else
    if (is.infinite(result$eta0)) "infinite" else
      if (position[2L] >= 1 - 1e-10) "lower" else "estimated"
  normal <- aiw_normal_profile(result$lambda, cache, result$eta0)
  c(result$summary, list(
    lambda = result$lambda, eta0 = result$eta0,
    inactive_loglik = result$value$inactive_loglik,
    normal_loglik = normal$normal_loglik, variance_scale = normal$variance_scale,
    eta0_identifiable = TRUE, eta0_status = eta_status,
    boundary = lambda_boundary, eta0_min = eta0_min,
    converged = max(violation) <= 1e-5 * objective_scale,
    lambda_converged = violation[1L] <= 1e-5 * objective_scale,
    eta0_converged = violation[2L] <= 1e-5 * objective_scale,
    scaled_stationarity_error = max(violation),
    lambda_stationarity_error = violation[1L],
    eta0_stationarity_error = violation[2L],
    gradient = result$gradient, eta_scale = eta_scale,
    evaluations = evaluations, candidates = candidates,
    initialization = normal_start, objective_type = "inactive_student_t"))
}
