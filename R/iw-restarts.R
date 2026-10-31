# Restart only the IW inference core; reporting and SER fallback run afterward.
iw_fit_with_restarts <- function(fit_args, restart_on_nonconvergence, max_restarts) {
  iw_aiw_validate_flag(restart_on_nonconvergence, "restart_on_nonconvergence")
  iw_aiw_validate_scalar(max_restarts, "max_restarts", 0, integer = TRUE)
  history <- list()
  traces <- list()
  attempt <- 0L
  repeat {
    attempt <- attempt + 1L
    fit <- do.call(iw_fit, fit_args)
    # The core validates and clips the supplied start to its search bounds.
    initial <- if (!is.null(fit$eta0_fixed)) fit$eta0_fixed else
      min(max(fit_args$eta0_init, fit$eta0_bounds[1L]), fit$eta0_bounds[2L])
    history[[attempt]] <- data.frame(
      attempt = attempt, initial_eta0 = initial, final_eta0 = fit$eta0,
      lambda = fit$selected_lambda, elbo = fit$lower_bound,
      iterations = length(fit$fit$elbo), converged = isTRUE(fit$converged),
      posterior_converged = isTRUE(fit$diagnostics$posterior$converged),
      optimizer_converged = isTRUE(fit$diagnostics$optimizer$converged))
    if (isTRUE(fit_args$track_fit)) traces[[attempt]] <- fit$optimization_trace

    if (isTRUE(fit$converged)) {
      status <- if (attempt == 1L) "not_needed" else "converged_after_restart"
      break
    }
    if (!isTRUE(restart_on_nonconvergence)) {
      status <- "disabled"
      break
    }
    if (!is.null(fit$eta0_fixed)) {
      status <- "eta0_fixed"
      break
    }
    if (attempt - 1L >= max_restarts) {
      status <- "exhausted"
      break
    }
    next_initial <- max(fit$eta0_bounds[1L], .5 * min(initial, fit$eta0))
    if (next_initial >= initial) {
      status <- "lower_bound_reached"
      break
    }
    if (isTRUE(fit_args$verbose)) {
      message(sprintf("IW restart %d/%d: eta0_init=%.6g", attempt,
                      max_restarts, next_initial))
    }
    # No fitted state is passed into the next call. In particular, lambda,
    # prior variances and all effect factors restart from the original inputs.
    fit_args$eta0_init <- next_initial
  }
  history <- do.call(rbind, history)
  restart <- list(enabled = restart_on_nonconvergence,
    max_restarts = max_restarts, n_restarts = attempt - 1L,
    total_iterations = sum(history$iterations), status = status,
    history = history, traces = if (isTRUE(fit_args$track_fit)) traces else NULL)
  fit$diagnostics$restart <- restart
  fit$fit$diagnostics$restart <- restart
  fit
}
