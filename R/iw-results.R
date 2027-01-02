# IW result assembly, iteration diagnostics and conversion to SuSiE objects.

iw_build_result <- function(
    effects, prior_variances, eta0, lambda, Rbar, inverse_omega_mean,
    shape, chi, omega_kl, elbo, trace_rows, inputs, converged, track_fit,
    supplied_call, optimized) {
  v <- inputs$v
  R0 <- inputs$R0
  N <- inputs$N
  L <- inputs$L
  number_of_variants <- length(v)
  lambda_min <- inputs$lambda_min
  lambda_max <- inputs$lambda_max
  eta0_bounds <- inputs$eta0_bounds
  alpha <- do.call(rbind, lapply(effects, `[[`, "alpha"))
  rownames(alpha) <- paste0("effect", seq_len(L))
  colnames(alpha) <- paste0("j", seq_len(number_of_variants))
  pip <- 1 - apply(1 - alpha, 2L, prod)
  optimization_trace <- do.call(rbind, trace_rows)
  posterior_converged <- converged
  converged <- posterior_converged && isTRUE(optimized$converged)
  parameter_diagnostics <- data.frame(
    parameter = c("lambda", "eta0"), value = c(lambda, eta0),
    estimated = c(is.null(inputs$lambda_fixed), is.null(inputs$eta0_fixed)),
    status = c(optimized$lambda_boundary, optimized$eta0_boundary))
  diagnostics <- list(
    converged = converged,
    posterior = list(converged = posterior_converged, criterion = "relative_elbo",
      iterations = length(elbo), max_iter = inputs$max_iter,
      tolerance = inputs$tol,
      relative_change = if (length(elbo) > 1L) abs(diff(utils::tail(elbo, 2))) /
        (1 + abs(elbo[length(elbo) - 1L])) else NA_real_,
      elbo_decreases = sum(diff(elbo) < -1e-8 * (1 + abs(utils::head(elbo, -1L))))),
    optimizer = list(converged = isTRUE(optimized$converged),
      status = optimized$parameter_status, source = optimized$source,
      code = optimized$convergence, stationarity_error = optimized$stationarity_error,
      stationarity_tolerance = optimized$stationarity_tolerance,
      attempts = optimized$optimizer_results),
    parameters = parameter_diagnostics,
    fallback = list(used = FALSE, converged = NA, status = "not_used"))

  internal_fit <- list(
    alpha = alpha,
    lbf = vapply(effects, `[[`, numeric(1), "lbf"),
    pip = pip,
    gamma_hat = apply(alpha, 1L, which.max),
    effects = effects,
    prior_variances = prior_variances,
    sigma2 = prior_variances,
    eta0 = eta0,
    nu0 = eta0,
    lambda = lambda,
    Rbar = Rbar,
    eta = inverse_omega_mean,
    inverse_omega_mean = inverse_omega_mean,
    shape = shape,
    chi = chi,
    omega_kl = omega_kl,
    lower_bound = utils::tail(elbo, 1L),
    elbo = elbo,
    optimization_trace = if (isTRUE(track_fit)) optimization_trace else NULL,
    v = v,
    x = v,
    R0 = R0,
    N = N,
    L = L,
    converged = converged,
    diagnostics = diagnostics
  )

  result <- list(
    method = "collapsed-R",
    fit = internal_fit,
    alpha = alpha,
    pip = as.numeric(pip),
    selected_lambda = lambda,
    selected_Rbar = Rbar,
    eta0 = eta0,
    eta0_estimated = is.null(inputs$eta0_fixed),
    lambda_estimated = is.null(inputs$lambda_fixed),
    lambda_fixed = inputs$lambda_fixed, eta0_fixed = inputs$eta0_fixed,
    lambda_min = lambda_min,
    lambda_max = lambda_max,
    eta0_bounds = eta0_bounds,
    L = L,
    lower_bound = utils::tail(elbo, 1L),
    optimization_trace = optimization_trace,
    converged = converged,
    diagnostics = diagnostics,
    call = supplied_call
  )
  class(result) <- "collapsed_r_fit"
  result
}

# Record and optionally print a completed iteration; no inference occurs here.
iw_iteration_diagnostics <- function(
    iteration, elbo, optimized, inverse_omega_mean, effects, verbose) {
  row <- data.frame(
    iteration = iteration,
    elbo = elbo,
    eta0 = optimized$eta0,
    lambda = optimized$lambda,
    lambda_boundary = optimized$lambda_boundary,
    eta0_boundary = optimized$eta0_boundary,
    optimizer_source = optimized$source,
    optimizer_convergence = optimized$convergence,
    optimizer_converged = isTRUE(optimized$converged),
    stationarity_error = if (is.null(optimized$stationarity_error)) NA_real_ else
      optimized$stationarity_error,
    inverse_omega_mean = inverse_omega_mean,
    chi = optimized$chi,
    objective_evaluations = optimized$number_of_objective_evaluations,
    stringsAsFactors = FALSE
    )

  if (isTRUE(verbose) &&
      (iteration == 1L || iteration %% 10L == 0L)) {
    top_variants <- vapply(effects, function(effect) {
      which.max(effect$alpha)
    }, integer(1))
    message(sprintf(
      paste0(
        "iteration=%d elbo=%.6f eta0=%.5g lambda=%.5g ",
        "E(1/omega)=%.5g top=(%s)"
      ),
      iteration, elbo, optimized$eta0, optimized$lambda,
      inverse_omega_mean, paste(top_variants, collapse = ",")
    ))
  }
  row
}

# Convert an internal collapsed-R fit to the core layout returned by susieR.
# A genuine susie fit is returned unchanged apart from refreshing its PIPs.
iw_as_susie_object <- function(fit) {
  if (inherits(fit, "susie")) {
    fit$pip <- iw_get_pip(fit)
    return(fit)
  }
  if (is.null(fit$alpha) || is.null(fit$effects)) {
    stop("Cannot convert the internal fit to a susie-compatible object")
  }
  result <- list(
    alpha = as.matrix(fit$alpha),
    lbf = fit$lbf,
    mu = do.call(rbind, lapply(fit$effects, `[[`, "mu")),
    mu2 = do.call(rbind, lapply(fit$effects, `[[`, "m2")),
    V = as.numeric(fit$sigma2),
    pip = as.numeric(fit$pip),
    elbo = as.numeric(fit$elbo),
    converged = isTRUE(fit$converged),
    niter = length(fit$elbo),
    sets = NULL
  )
  class(result) <- "susie"
  result
}
