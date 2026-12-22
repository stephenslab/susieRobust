# Optimize the same profiled ELBO as scalar IW with one weight per spectral
# bin. Shift the log coordinates to keep large-eigenvalue bins mobile when
# initialized near zero. Empty bins never enter the optimization.
iw_optimize_bins <- function(eta0, lambda, spectrum, N, moments, inputs,
                             optimizer_starts, optimizer_control) {
  target <- iw_bin_target(spectrum, N, moments)
  bins <- spectrum$bins
  B <- length(lambda)
  free <- c(is.null(inputs$eta0_fixed), is.null(inputs$lambda_fixed) & bins$active)
  current <- c(eta0, lambda)
  lower <- c(inputs$eta0_bounds[1L], rep(inputs$lambda_min, B))
  upper <- c(inputs$eta0_bounds[2L], rep(inputs$lambda_max, B))
  # A singular matrix excludes zero null-space shrinkage. Keep a strictly
  # feasible open endpoint for log coordinates even if lambda_min is zero.
  if (free[2L] && lower[2L] == 0) lower[2L] <- min(1e-15, lambda[1L])
  idx <- order(bins$bin)
  sums <- c(0, cumsum(pmin(0.5, spectrum$eigenvalues[idx])))[cumsum(bins$size) + 1L]
  offset <- c(0, (sums - c(0, sums[-B])) / pmax(1, bins$size))
  scale <- c(4, sqrt(pmax(1, bins$size)))
  encode <- function(par) log(par[free] + offset[free]) * scale[free]
  lo <- encode(lower)
  hi <- encode(upper)
  decode <- function(x) {
    par <- current
    par[free] <- pmin(upper[free], pmax(lower[free], exp(x / scale[free]) - offset[free]))
    par
  }
  last <- value <- best <- NULL
  count <- 0L
  attempt <- 0L
  # optim requests the loss and its derivative separately at the same point.
  evaluate <- function(x) {
    if (!identical(last, x)) {
      par <- decode(x)
      fit <- target(par[1L], par[-1L])
      if (!is.finite(fit$objective)) stop("Non-finite IW-bins objective")
      count <<- count + 1L
      if (is.null(best) || fit$objective > best$objective) {
        fit$attempt <- attempt
        best <<- fit
      }
      jacobian <- c(1, par[-1L] + offset[-1L]) / scale
      value <<- c(-fit$objective, -(fit$gradient * jacobian)[free])
      last <<- x
    }
    value
  }
  # Use log derivatives for stationarity, allowing one-sided optima.
  error <- function(fit) {
    par <- c(fit$eta0, fit$lambda)
    grad <- fit$gradient * c(1, pmax(fit$lambda, 1e-6))
    grad[(par <= lower * (1 + 1e-8) & grad < 0) |
         (par >= upper * (1 - 1e-8) & grad > 0)] <- 0
    max(c(0, abs(grad[free])))
  }
  attempts <- list()
  if (!any(free)) {
    best <- target(eta0, lambda)
    best$attempt <- 0L
    count <- 1L
  } else {
    start <- encode(current)
    center <- (lower + upper) / 2
    center[1L] <- exp(mean(log(inputs$eta0_bounds)))
    starts <- unique(rbind(start, encode(c(eta0, lower[-1L])),
                           encode(c(eta0, upper[-1L])), encode(center),
                           encode(c(center[1L], lambda))))
    solve_one <- function(x, defaults) {
      ctl <- utils::modifyList(defaults, optimizer_control)
      for (name in c("ndeps", "parscale")) {
        if (length(ctl[[name]]) == B + 1L) ctl[[name]] <- ctl[[name]][free]
      }
      stats::optim(x, function(t) evaluate(t)[1L], function(t) evaluate(t)[-1L],
                   lower = lo, upper = hi, method = "L-BFGS-B", control = ctl)
    }
    for (k in seq_len(min(nrow(starts), optimizer_starts))) {
      attempt <- k
      attempts[[k]] <- solve_one(starts[k, ], list(maxit = 120L, factr = 1e4,
                                                   lmm = min(20L, B + 1L)))
    }
    if (error(best) > 0.01) {
      attempt <- length(attempts) + 1L
      attempts[[attempt]] <- solve_one(encode(c(best$eta0, best$lambda)),
                                       list(maxit = 180L, factr = 5, lmm = 25L))
    }
  }
  par <- c(best$eta0, best$lambda)
  status <- ifelse(!free, "fixed", ifelse(par <= lower * (1 + 1e-8), "lower",
                   ifelse(par >= upper * (1 - 1e-8), "upper", "interior")))
  if (is.null(inputs$lambda_fixed)) status[which(!bins$active) + 1L] <- "flat"
  status[which(bins$size == 0L) + 1L] <- "empty"
  best$eta0_boundary <- status[1L]
  best$lambda_boundary <- status[-1L]
  best$source <- if (any(free)) "optimized" else "fixed"
  best$convergence <- if (any(free)) attempts[[best$attempt]]$convergence else NA_integer_
  best$stationarity_error <- error(best)
  best$stationarity_tolerance <- 1e-4 * max(1, abs(best$objective))
  best$converged <- is.finite(best$stationarity_error) &&
    best$stationarity_error <= best$stationarity_tolerance
  best$parameter_status <- if (!any(free)) "fixed" else
    if (best$converged) "converged" else "not_converged"
  best$number_of_objective_evaluations <- count
  best$optimizer_results <- attempts
  best
}
