# Independent IW cores; select before credible-set reporting or SER fallback.
iw_fit_multistart <- function(fit_args, R0_eigen = NULL, check_R0_eigen = FALSE,
                              mixture_N0 = NULL) {
  fixed <- !is.null(fit_args$eta0_fixed)
  starts <- if (fixed) fit_args$eta0_fixed else fit_args$eta0_init
  if (!fixed && (!is.numeric(starts) || is.complex(starts) ||
      !is.null(dim(starts)) || !length(starts) ||
      any(!is.finite(starts)) || any(starts <= 0))) {
    stop("eta0_init must be a nonempty numeric vector of positive finite numbers")
  }
  # Validate shared arguments before attempting any candidate. Each core
  # starts from the original priors.
  args <- fit_args
  args$eta0_init <- starts[1L]
  inputs <- do.call(iw_prepare_inputs, args)
  if (!is.null(mixture_N0) && inputs$lambda_min <= 0) {
    stop("Mixture requires positive lambda_min or positive lambda_fixed")
  }
  bounds <- inputs$eta0_bounds
  # The normalized R0 and projected v are identical across starts. Keep this
  # cache local to the current call; every core still initializes its own q(b).
  spectrum_started <- iw_elapsed_time()
  reference_spectrum <- iw_prepare_reference_spectrum(
    inputs$v, inputs$R0, R0_eigen = R0_eigen,
    check_R0_eigen = check_R0_eigen, record_timing = TRUE,
    eigen_bins = inputs$eigen_bins, lambda_fixed = inputs$lambda_fixed,
    mixture_N0 = mixture_N0)
  reference_timing <- reference_spectrum$timing
  reference_spectrum$timing <- NULL
  spectrum_elapsed <- iw_elapsed_time() - spectrum_started
  initial <- if (fixed) starts else pmin(pmax(starts, bounds[1L]), bounds[2L])
  n <- length(starts)
  history <- vector("list", n)
  traces <- if (isTRUE(fit_args$track_fit)) vector("list", n) else NULL
  best_any <- best_converged <- NULL
  best_any_elbo <- best_converged_elbo <- -Inf

  for (i in seq_along(starts)) {
    args <- fit_args
    args$eta0_init <- starts[i]
    args$reference_spectrum <- reference_spectrum
    args$return_R <- FALSE
    # Only the concentration changes. Share validated inputs, never posteriors.
    args$prepared_inputs <- inputs
    args$prepared_inputs$eta0 <- initial[i]
    if (isTRUE(fit_args$verbose)) {
      message(sprintf("IW initialization %d/%d: eta0_init=%.6g", i, n, initial[i]))
    }
    warnings <- character()
    started <- iw_elapsed_time()
    core <- tryCatch(withCallingHandlers(do.call(iw_fit, args),
      warning = function(w) warnings <<- c(warnings, conditionMessage(w))),
      error = function(e) {
        if (n == 1L) stop(e)
        e
      })
    elapsed <- iw_elapsed_time() - started
    failed <- inherits(core, "error")
    elbo <- if (failed) NA_real_ else core$lower_bound
    finite <- length(elbo) == 1L && is.finite(elbo)
    if (!finite) elbo <- NA_real_
    posterior_converged <- !failed && isTRUE(core$diagnostics$posterior$converged)
    optimizer_converged <- !failed && isTRUE(core$diagnostics$optimizer$converged)
    converged <- !failed && isTRUE(core$converged) &&
      posterior_converged && optimizer_converged
    eligible <- finite && converged
    history[[i]] <- data.frame(
      initialization = i, requested_eta0 = starts[i], initial_eta0 = initial[i],
      final_eta0 = if (failed) NA_real_ else core$eta0,
      lambda = iw_lambda_column(if (failed) rep(NA_real_, inputs$eigen_bins) else core$selected_lambda),
      elbo = elbo,
      iterations = if (failed) NA_integer_ else length(core$fit$elbo),
      elapsed_seconds = elapsed, converged = converged,
      posterior_converged = posterior_converged,
      optimizer_converged = optimizer_converged, eligible = eligible,
      selected = FALSE,
      error = if (failed) conditionMessage(core) else if (!finite)
        "Non-finite final ELBO" else "",
      warnings = paste(unique(warnings), collapse = " | "))
    if (!is.null(mixture_N0)) {
      history[[i]]$w_mix <- if (failed) NA_real_ else core$w_mix
    }
    if (!is.null(traces)) {
      traces[i] <- list(if (failed) NULL else core$optimization_trace)
    }
    # Strict improvements preserve the first supplied start on exact ties.
    # Retain at most two candidate posteriors, not every dense covariance.
    if (finite && elbo > best_any_elbo) {
      best_any <- core
      best_any_elbo <- elbo
    }
    if (eligible && elbo > best_converged_elbo) {
      best_converged <- core
      best_converged_elbo <- elbo
    }
  }

  history <- do.call(rbind, history)
  pool <- which(history$eligible)
  any_converged <- length(pool) > 0L
  if (!any_converged) pool <- which(is.finite(history$elbo))
  if (!length(pool)) {
    stop("No IW initialization produced a finite ELBO. ",
         paste(unique(history$error[nzchar(history$error)]), collapse = "; "))
  }
  chosen <- pool[which.max(history$elbo[pool])]
  history$selected[chosen] <- TRUE
  fit <- if (any_converged) best_converged else best_any
  fit$converged <- history$converged[chosen]
  fit$fit$converged <- fit$converged
  fit$diagnostics$converged <- fit$converged
  fit$diagnostics$multistart <- list(
    mode = if (fixed) "eta0_fixed" else if (n == 1L) "single" else "multiple",
    status = if (any_converged) "selected_converged" else "selected_nonconverged",
    selection_pool = if (any_converged) "converged" else "all_finite",
    selected_initialization = chosen,
    selected_initial_eta0 = history$initial_eta0[chosen],
    n_initializations = n, n_converged = sum(history$eligible),
    total_iterations = sum(history$iterations, na.rm = TRUE),
    spectrum_elapsed_seconds = spectrum_elapsed,
    elapsed_seconds = spectrum_elapsed + sum(history$elapsed_seconds),
    history = history, traces = traces)
  fit$reference_timing <- reference_timing
  # Only the reporting layer needs the positive eigenvectors after fitting.
  fit$bins <- reference_spectrum$bins
  if (!is.null(mixture_N0)) {
    ref <- reference_spectrum$mixture
    fit$mixture <- iw_mixture_operator(ref, fit$w_mix, fit$selected_lambda)
    fit$mixture$rank <- ncol(ref$U)
    fit$mixture$L0 <- if (ncol(ref$U) < ref$p) ref$anchor else NA_real_
  }
  fit$fit$diagnostics <- fit$diagnostics
  if (n > 1L && !any_converged) {
    warning("No IW initialization converged; returning the finite fit with ",
            "highest ELBO (converged = FALSE).", call. = FALSE)
  }
  fit
}
