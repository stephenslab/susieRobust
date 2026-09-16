# AIW result assembly and candidate diagnostics; no inference updates.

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
      criterion = if (inputs$parameter_method == "normal") "normal_profile" else
        "joint_inactive_student_t",
      parameter_method = inputs$parameter_method,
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
    parameter_method = inputs$parameter_method,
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

# Record a candidate without changing its posterior or evidence score.
aiw_candidate_diagnostics <- function(
    L, fit, configuration, fixed, optimized, inactive_loglik, objective) {
  data.frame(
    L = L, parameter_method = optimized$parameter_method,
    active_L = configuration$active_L,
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
