# Assemble posterior, optimization, and parameter diagnostics.
# No parameter or posterior updates are performed in this file.

# Preserve the public result schema and compatibility aliases in one place.
collapsed_r_build_result <- function(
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

# Assemble the existing return fields after selection and purity filtering.
aiw_build_result <- function(
    selected_fit, selected, fits, scores, configurations, optimizations,
    inputs, R_rss, supplied_call, purity_R) {
  R0 <- inputs$R0
  J <- length(inputs$v)
  L <- inputs$L
  rss_ridge <- inputs$rss_ridge
  lambda_min <- inputs$lambda_min
  lambda_max <- inputs$lambda_max
  prior_weights <- inputs$prior_weights
  selection_tolerance <- inputs$selection_tolerance
  keep_fits <- inputs$keep_fits
  selected_lambda <- scores$lambda[selected]
  converged <- all(scores$rss_converged & scores$parameter_converged)
  diagnostics <- list(
    converged = converged,
    posterior = list(converged = all(scores$rss_converged),
      criterion = "rss_elbo", max_iter = inputs$max_iter, tolerance = inputs$tol,
      candidates = scores[, c("L", "rss_converged", "rss_iterations")]),
    optimizer = list(converged = all(scores$parameter_converged),
      criterion = "joint_inactive_student_t",
      status = if (!is.null(inputs$lambda_fixed) && !is.null(inputs$eta0_fixed)) "fixed" else
        if (all(scores$parameter_converged)) "converged" else "not_converged",
      candidates = scores[, c("L", "lambda_boundary", "lambda_converged",
        "lambda_stationarity_error", "eta0_converged", "eta0_stationarity_error",
        "eta0_status", "eta0_identifiable", "parameter_converged")]),
    parameters = data.frame(parameter = c("lambda", "eta0"),
      value = c(selected_lambda, scores$eta0[selected]),
      estimated = c(is.null(inputs$lambda_fixed), is.null(inputs$eta0_fixed)),
      status = c(scores$lambda_boundary[selected], scores$eta0_status[selected])),
    fallback = list(used = FALSE, converged = NA, status = "not_used"),
    purity = list(matrix = inputs$purity_matrix, coverage = inputs$coverage,
      min_abs_corr = inputs$min_abs_corr, exact = TRUE,
      reported_L = length(selected_fit$sets$cs)))
  structure(list(
    selected_fit = selected_fit, selected_L = L[selected],
    reported_L = length(selected_fit$sets$cs),
    selected_lambda = selected_lambda, eta0 = scores$eta0[selected],
    selected_eta0 = scores$eta0[selected],
    selected_gamma = configurations[[selected]]$gamma,
    selected_component_gamma = configurations[[selected]]$component_gamma,
    selected_active_L = configurations[[selected]]$active_L,
    configurations = configurations, eta0_min = inputs$eta0_min,
    objective = scores$objective[selected], scores = scores,
    selected_Rbar = (1 - selected_lambda) * R0 + selected_lambda * diag(J),
    R_rss = R_rss, selected_Rtilde = R_rss, rss_ridge = rss_ridge,
    lambda_min = lambda_min, lambda_max = lambda_max,
    lambda_fixed = inputs$lambda_fixed, eta0_fixed = inputs$eta0_fixed,
    lambda_estimated = is.null(inputs$lambda_fixed), eta0_estimated = is.null(inputs$eta0_fixed),
    purity_matrix = inputs$purity_matrix, purity_R = purity_R,
    diagnostics = diagnostics,
    parameter_optimizations = optimizations,
    lambda_optimizations = optimizations,
    fits = if (keep_fits) fits else NULL,
    rss_fit_count = length(L),
    prior_weights = prior_weights,
    selection_tolerance = selection_tolerance,
    converged = converged,
    call = supplied_call), class = "aiw_fit")
}

# Record and optionally print a completed iteration; no inference occurs here.
collapsed_r_iteration_diagnostics <- function(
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

# Record a candidate without changing its posterior or evidence score.
aiw_candidate_diagnostics <- function(
    L, fit, configuration, fixed, optimized, inactive_loglik, objective) {
  data.frame(
    L = L, active_L = configuration$active_L,
    positive_components = length(configuration$components),
    zero_variance_components = length(configuration$zero_variance),
    duplicated_components = configuration$duplicates,
    lambda = optimized$lambda, eta0 = optimized$eta0,
    eta0_identifiable = optimized$eta0_identifiable,
    eta0_status = optimized$eta0_status,
    objective = objective, active_loglik = fixed$active_loglik,
    inactive_loglik = inactive_loglik, KL = fixed$KL,
    normal_loglik = optimized$normal_loglik,
    active_quadratic = optimized$active_quadratic,
    residual = optimized$residual,
    logdet_conditional = optimized$logdet_conditional,
    variance_scale = optimized$variance_scale,
    lambda_boundary = optimized$boundary,
    lambda_converged = optimized$lambda_converged,
    lambda_stationarity_error = optimized$lambda_stationarity_error,
    eta0_converged = optimized$eta0_converged,
    eta0_stationarity_error = optimized$eta0_stationarity_error,
    parameter_converged = optimized$converged,
    parameter_stationarity_error = optimized$scaled_stationarity_error,
    objective_evaluations = optimized$evaluations,
    rss_converged = isTRUE(fit$converged),
    rss_iterations = fit$niter,
    configuration_log_probability = configuration$log_probability,
    gamma = paste(configuration$gamma, collapse = ","),
    component_gamma = paste(configuration$component_gamma, collapse = ","))
}
