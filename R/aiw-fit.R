# SuSiE-PIW candidate fitting, selection, result assembly, and diagnostics.
# See aiw-optimization.R for parameter search and aiw-likelihood.R for scoring.

aiw_fit <- function(inputs, supplied_call) {
  v <- inputs$v
  R0 <- inputs$R0
  N <- inputs$N
  J <- length(v)
  L_candidates <- inputs$L

  # 1. Prepare the fixed RSS reference and cache the full reference spectrum.
  reference <- aiw_spectrum(R0, v)
  if (min((1 - inputs$lambda_min) * reference$values + inputs$lambda_min) <= 0) {
    stop("Use a positive lambda_min or lambda_fixed when R0 is singular")
  }
  R_rss <- (1 - inputs$rss_ridge) * R0 + inputs$rss_ridge * diag(J)
  fits <- vector("list", length(L_candidates))
  scores <- vector("list", length(L_candidates))
  configurations <- vector("list", length(L_candidates))
  optimizations <- vector("list", length(L_candidates))
  names(fits) <- names(configurations) <- names(optimizations) <-
    as.character(L_candidates)

  for (i in seq_along(L_candidates)) {
    # 2. Fit RSS once for this candidate and freeze its posterior and priors.
    fit <- withCallingHandlers(
      fit_rss(v, R_rss, N, L_candidates[i],
        scaled_prior_variance = inputs$scaled_prior_variance,
        estimate_prior_variance = inputs$estimate_prior_variance,
        prior_weights = inputs$prior_weights, max_iter = inputs$max_iter, tol = inputs$tol),
      warning = function(w) {
        # Suppress only the upstream iteration-limit warning for SER; validate
        # the returned posterior below. Other numerical warnings remain visible.
        if (L_candidates[i] == 1L &&
            grepl("^IBSS algorithm did not converge", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      },
      message = function(m) {
        # Recent susieR also emits a message for the same iteration-limit event.
        if (L_candidates[i] == 1L &&
            grepl("IBSS algorithm did not converge", conditionMessage(m), fixed = TRUE)) {
          invokeRestart("muffleMessage")
        }
      })
    fit$rss_converged_upstream <- isTRUE(fit$converged)
    fit$rss_convergence_reason <- "rss_elbo"
    fit$ser_posterior_verified <- FALSE
    if (L_candidates[i] == 1L) fit <- aiw_validate_ser(fit, v, R_rss, N)
    if (!isTRUE(fit$converged)) {
      warning("SuSiE-RSS did not converge for L = ", L_candidates[i],
        " within max_iter = ", inputs$max_iter,
        "; PIW will score and retain its final iterate",
        if (inputs$selection == "converged") " but exclude it from selection." else
          " and include it in selection.",
        " Inspect candidate diagnostics.",
        call. = FALSE)
    }
    configuration <- aiw_dominant_configuration(fit$alpha, fit$V)
    fixed <- aiw_fixed_score(fit, v, R_rss, N, configuration)

    # 3. Estimate the free parameters by the chosen working likelihood.
    # Repeated locations enter once; exactly zero-variance components do not
    # enter the active block. Fixed lambda uses equal effective bounds.
    cache <- aiw_prepare_configuration(v, R0, N, configuration$gamma, reference)
    optimized <- aiw_optimize_parameters(cache, inputs$lambda_min, inputs$lambda_max,
      inputs$lambda_init, inputs$optimizer_starts, inputs$optimizer_control,
      inputs$eta0_fixed, inputs$eta0_min, parameter_method = inputs$parameter_method)
    if (!optimized$converged) {
      warning("The ", inputs$parameter_method,
              " parameter search did not meet its stationarity tolerance for L = ",
              L_candidates[i])
    }

    # 4. Use the t density at the fitted parameters for either method, then
    # add the frozen active expectation and full original RSS KL penalty.
    inactive_loglik <- optimized$inactive_loglik
    objective <- fixed$active_loglik + inactive_loglik - fixed$KL
    if (!is.finite(objective)) stop("Non-finite PIW score for L = ", L_candidates[i])

    scores[[i]] <- aiw_candidate_diagnostics(
      L_candidates[i], fit, configuration, fixed, optimized, inactive_loglik, objective)
    fits[[i]] <- fit
    configurations[[i]] <- configuration
    optimizations[[i]] <- optimized
    if (inputs$verbose) message(sprintf(
      "L=%d lambda=%.6g eta0=%.6g PIW score=%.6f (%s)",
      L_candidates[i], optimized$lambda, optimized$eta0, objective, optimized$boundary))
  }

  # 5. Select a candidate, favoring the smaller count within the score tolerance.
  scores <- do.call(rbind, scores)
  scores$eligible <- if (inputs$selection == "converged") scores$rss_converged else
    rep(TRUE, nrow(scores))
  pool <- which(scores$eligible)
  if (!length(pool)) stop(
    'No RSS-converged candidate is available. Increase max_iter, include L = 1 ',
    'or use selection = "all".', call. = FALSE)
  near_best <- pool[scores$objective[pool] >=
    max(scores$objective[pool]) - inputs$selection_tolerance]
  selected <- near_best[which.min(scores$L[near_best])]
  scores$selected <- seq_len(nrow(scores)) == selected

  if (!scores$rss_converged[selected] || !scores$parameter_converged[selected]) {
    warning("Selected PIW candidate L = ", L_candidates[selected],
      " has incomplete RSS or parameter convergence; returning the fit with converged = FALSE.",
      call. = FALSE)
  }

  # 6. Retain the selected RSS posterior; reported L counts filtered credible sets.
  selected_fit <- fits[[selected]]
  selected_fit$pip <- susieR::susie_get_pip(selected_fit)
  purity_R <- switch(inputs$purity_matrix,
    R0 = R0, Rrss = R_rss,
    Rbar = (1 - scores$lambda[selected]) * R0 + scores$lambda[selected] * diag(J))
  purity_R <- stats::cov2cor(purity_R)
  purity_R <- (purity_R + t(purity_R)) / 2
  selected_fit$sets <- susieR::susie_get_cs(selected_fit, Xcorr = purity_R,
    coverage = inputs$coverage, min_abs_corr = inputs$min_abs_corr, n_purity = J)
  aiw_build_result(selected_fit, selected, fits, scores, configurations,
                      optimizations, inputs, R_rss, supplied_call, purity_R)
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
  converged <- scores$rss_converged[selected] && scores$parameter_converged[selected]
  all_candidates_converged <- all(scores$rss_converged & scores$parameter_converged)
  diagnostics <- list(
    converged = converged,
    all_candidates_converged = all_candidates_converged,
    selection = list(L = L[selected], converged = converged,
      rule = inputs$selection, eligible_L = scores$L[scores$eligible],
      excluded_L = scores$L[!scores$eligible],
      rss_nonconverged_L = scores$L[!scores$rss_converged],
      parameter_nonconverged_L = scores$L[!scores$parameter_converged]),
    posterior = list(converged = scores$rss_converged[selected],
      all_candidates_converged = all(scores$rss_converged),
      criterion = scores$rss_convergence_reason[selected],
      max_iter = inputs$max_iter, tolerance = inputs$tol,
      candidates = scores[, c("L", "rss_converged", "rss_converged_upstream",
        "rss_convergence_reason", "ser_posterior_verified", "rss_iterations", "rss_last_elbo_change")]),
    optimizer = list(converged = scores$parameter_converged[selected],
      all_candidates_converged = all(scores$parameter_converged),
      criterion = if (inputs$parameter_method == "normal") "normal_profile" else
        "joint_inactive_student_t",
      parameter_method = inputs$parameter_method,
      status = if (!is.null(inputs$lambda_fixed) && !is.null(inputs$eta0_fixed)) "fixed" else
        if (scores$parameter_converged[selected]) "converged" else "not_converged",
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
    selection = inputs$selection,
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
    rss_converged_upstream = fit$rss_converged_upstream,
    rss_convergence_reason = fit$rss_convergence_reason,
    ser_posterior_verified = fit$ser_posterior_verified,
    rss_iterations = fit$niter,
    rss_last_elbo_change = if (length(fit$elbo) > 1L) utils::tail(diff(fit$elbo), 1L) else NA_real_,
    configuration_log_probability = configuration$log_probability,
    gamma = paste(configuration$gamma, collapse = ","),
    component_gamma = paste(configuration$component_gamma, collapse = ","))
}
