# The first effect sweep uses linear IW. The first parameter search also
# probes the linear corner. Later sweeps start from the preceding solution
# and a second interior point. The offset makes w = 0 attainable.
iw_optimize_mixture <- function(theta, s, m, inputs, first, optimizer_starts,
                                optimizer_control) {
  lo <- c(inputs$eta0_bounds[1], 0, inputs$lambda_min)
  hi <- c(inputs$eta0_bounds[2], 1, inputs$lambda_max)
  if (!is.null(inputs$eta0_fixed)) lo[1] <- hi[1] <- inputs$eta0_fixed
  offset <- c(0, 1e-6, 0)
  lower <- log(lo + offset)
  upper <- log(hi + offset)
  starts <- list(log(theta + offset), log(c(theta[1], .3, .03)))
  if (first) starts[[3]] <- log(c(theta[1], hi[2:3]) + offset)
  starts <- starts[seq_len(min(length(starts), optimizer_starts))]
  control <- utils::modifyList(list(lmm = 10, factr = 1e4, maxit = 140), optimizer_control)
  attempts <- vector("list", length(starts))
  best <- last <- value <- NULL
  neval <- 0L
  evaluate <- function(x) {
    if (identical(x, last)) return(value)
    last <<- x
    a <- pmin(hi, pmax(lo, exp(x) - offset))
    a[x <= lower] <- lo[x <= lower]
    a[x >= upper] <- hi[x >= upper]
    value <<- iw_mixture_profile(a[1], a[2], a[3], s, m)
    neval <<- neval + 1L
    if (is.null(best) || value$objective > best$objective) {
      best <<- value
      best$attempt <<- i
    }
    value
  }
  for (i in seq_along(starts)) {
    start <- pmin(upper, pmax(lower, starts[[i]]))
    o <- stats::optim(start, function(x) -evaluate(x)$objective,
      function(x) -evaluate(x)$gradient * c(1, exp(x[2:3])),
      method = "L-BFGS-B", lower = lower, upper = upper, control = control)
    attempts[[i]] <- list(code = o$convergence, message = o$message, objective = -o$value)
  }

  a <- c(best$eta0, best$w, best$lambda)
  boundary <- ifelse(a <= lo, "lower", ifelse(a >= hi, "upper", "interior"))
  boundary[lo == hi] <- "fixed"
  grad <- best$gradient * c(1, best$w + offset[2], best$lambda)
  if (best$w == 0) {
    # At pure LW lambda is unidentified. The derivative in w is affine
    # in lambda, so test both extremes on the natural weight scale.
    grad[2] <- max(vapply(c(lo[3], hi[3]), function(l)
      iw_mixture_profile(best$eta0, 0, l, s, m)$gradient[2], numeric(1)))
    if (lo[3] != hi[3]) boundary[3] <- "flat"
  }
  grad[(a <= lo & grad < 0) | (a >= hi & grad > 0)] <- 0
  best$stationarity_error <- max(abs(grad))
  best$stationarity_tolerance <- 1e-4 * max(1, abs(best$objective))
  best$convergence <- attempts[[best$attempt]]$code
  best$converged <- best$convergence == 0 &&
    best$stationarity_error <= best$stationarity_tolerance
  best$parameter_status <- if (best$converged) "converged" else "check_optimizer"
  best$source <- paste0("mixture_start_", best$attempt)
  best$optimizer_results <- attempts
  best$number_of_objective_evaluations <- neval
  best$eta0_boundary <- boundary[1]
  best$weight_boundary <- boundary[2]
  best$lambda_boundary <- boundary[3]
  best
}
