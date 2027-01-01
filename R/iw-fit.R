# SuSiE-IW coordinate ascent first, then single-effect updates and initialization.
# See iw-optimization.R for parameter search and iw-likelihood.R for its objective.

iw_fit <- function(
    v, R0, N, L = 5L,
    lambda_min = 1e-5,
    lambda_max = 0.2,
    lambda_init = NULL,
    eta0_init = 10000,
    eta0_bounds = c(1, 1e8),
    prior_variance = 0.2,
    estimate_prior_variance = TRUE,
    prior_weights = NULL,
    max_iter = 200L,
    tol = 1e-4,
    optimizer_starts = 3L,
    optimizer_control = list(),
    verbose = FALSE,
    track_fit = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, reference_spectrum = NULL,
    return_R = TRUE, eigen_bins = 1L, prepared_inputs = NULL) {
  supplied_call <- match.call()
  inputs <- if (!is.null(prepared_inputs)) prepared_inputs else iw_prepare_inputs(
    v, R0, N, L, lambda_min, lambda_max, lambda_init, eta0_init, eta0_bounds,
    prior_variance, estimate_prior_variance, prior_weights, max_iter, tol,
    optimizer_starts, optimizer_control, verbose, track_fit,
    lambda_fixed, eta0_fixed, eigen_bins)
  v <- inputs$v
  R0 <- inputs$R0
  N <- inputs$N
  L <- inputs$L
  number_of_variants <- length(v)
  lambda_min <- inputs$lambda_min
  lambda_max <- inputs$lambda_max
  eta0_bounds <- inputs$eta0_bounds
  eta0 <- inputs$eta0
  lambda <- inputs$lambda
  prior_variances <- inputs$prior_variances
  prior_weights <- inputs$prior_weights
  lambda_fixed <- inputs$lambda_fixed
  eta0_fixed <- inputs$eta0_fixed

  # 1. Initialize the effect factors
  # Reuse the spectrum supplied by the multi-start driver. Direct core calls
  # prepare it here, so scalar internal use needs no additional setup.
  effects <- lapply(seq_len(L), function(effect_index) {
    iw_initialize_effect(
      number_of_variants,
      prior_variances[effect_index],
      prior_weights
    )
  })

  if (is.null(reference_spectrum)) {
    reference_spectrum <- iw_prepare_reference_spectrum(
      v, R0, eigen_bins = eigen_bins, lambda_fixed = lambda_fixed)
  }
  if (is.null(iw_reference_summary(
    reference_spectrum, lambda
  ))) {
    stop(
      "Rbar is not positive definite at the chosen lambda; ",
      "use a positive lambda_fixed, or increase lambda_init or lambda_min"
    )
  }
  bins <- reference_spectrum$bins
  mix <- reference_spectrum$mixture
  if (!is.null(mix)) {
    mix_spectrum <- iw_mixture_spectrum(mix, N)
    w <- 1
    theta <- c(eta0, .05, .1)
  }
  low_rank <- reference_spectrum$low_rank
  reference_diagonal <- diag(R0)
  # Cache R0 m_l for scalar IW and U_+' m_l for both spectral models.
  basis <- if (!is.null(mix)) mix$U else bins$U
  cache_size <- if (is.null(basis)) number_of_variants else ncol(basis)
  reference_means <- lapply(effects, function(effect) numeric(cache_size))

  # Start q(omega) at its
  # chi-square prior, then update it after the first effect sweep.
  chi <- 0
  shape <- (eta0 + 3) / 2
  inverse_omega_mean <- 1 / (eta0 + 1)
  log_integral <- 0

  elbo <- numeric()
  converged <- FALSE
  trace_rows <- vector("list", as.integer(max_iter))

  for (iteration in seq_len(max_iter)) {
    if (!is.null(mix)) {
      total_mean <- rowSums(do.call(cbind, lapply(effects, `[[`, "mean")))
      total_reference_mean <- rowSums(do.call(cbind, reference_means))
      op <- iw_mixture_operator(mix, w, lambda)
      diagonal <- op$diagonal
      weights <- op$weights
      anchor <- op$anchor
    } else {
      total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
      total_reference_mean <- Reduce(`+`, reference_means)
      if (is.null(bins)) {
        diagonal <- (1 - lambda) * reference_diagonal + lambda
      } else {
        diagonal <- iw_bin_diagonal(bins, lambda)
        weights <- iw_bin_weights(bins, lambda)
        anchor <- lambda[1L]
      }
    }
    working_diagonal <- eta0 * diagonal + N * v^2

    # 2. Update each single-effect posterior with the current surrogate covariance.
    for (effect_index in seq_len(L)) {
      mean_without_effect <- total_mean - effects[[effect_index]]$mean
      old_mean <- effects[[effect_index]]$mean
      other <- total_reference_mean - reference_means[[effect_index]]
      reference_product <- if (is.null(basis)) {
        (1 - lambda) * other + lambda * mean_without_effect
      } else {
        anchor * mean_without_effect + drop(basis %*% (weights * other))
      }

      effects[[effect_index]] <- iw_update_effect(
        mean_without_effect = mean_without_effect,
        v = v,
        contribution_from_other_effects = eta0 * reference_product +
          N * v * sum(v * mean_without_effect),
        working_diagonal = working_diagonal,
        N = N,
        prior_variance = prior_variances[effect_index],
        inverse_omega_mean = inverse_omega_mean,
        prior_weights = prior_weights
      )
      m <- effects[[effect_index]]$mean
      updated_reference_mean <- if (!is.null(basis)) {
        as.numeric(crossprod(basis, m))
      } else if (!is.null(low_rank)) {
        as.numeric(low_rank$U %*% (low_rank$weighted_t %*% m))
      } else {
        as.numeric(R0 %*% m)
      }
      total_reference_mean <- other + updated_reference_mean
      reference_means[[effect_index]] <- updated_reference_mean
      total_mean <- total_mean - old_mean + effects[[effect_index]]$mean
    }

    # 3. Update the prior variances by empirical Bayes.
    if (isTRUE(estimate_prior_variance)) {
      prior_variances <- vapply(effects, function(effect) {
        max(sum(effect$alpha * effect$second_moment), 1e-12)
      }, numeric(1))
    }

    # 4. Hold q(b) fixed and profile q(omega) over free parameters.
    optimized <- if (!is.null(mix)) {
      moments <- iw_mixture_moments(mix, effects, do.call(cbind, reference_means), v)
      iw_optimize_mixture(theta, mix_spectrum, moments, inputs, iteration == 1L,
                          optimizer_starts, optimizer_control)
    } else if (!is.null(bins)) {
      moments <- iw_bin_moments(bins, effects, reference_means, v)
      iw_optimize_bins(eta0, lambda, reference_spectrum, N, moments,
                       inputs, optimizer_starts, optimizer_control)
    } else iw_optimize_parameters(
      current_eta0 = eta0,
      current_lambda = lambda,
      v = v,
      R0 = R0,
      reference_spectrum = reference_spectrum,
      N = N,
      effects = effects,
      posterior_moments = list(
        expected_b_R0_b = iw_second_moment_cached(effects, reference_means, reference_diagonal),
        expected_b_squared = iw_second_moment_identity(effects),
        expected_v_b_squared = iw_second_moment_along_v(effects, v)),
      eta0_bounds = eta0_bounds,
      lambda_min = lambda_min,
      lambda_max = lambda_max,
      optimizer_starts = optimizer_starts,
      optimizer_control = optimizer_control,
      lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed
    )

    # 5. Update q(omega) and the surrogate covariance for the next sweep.
    eta0 <- optimized$eta0
    lambda <- optimized$lambda
    if (!is.null(mix)) {
      w <- optimized$w
      theta <- c(eta0, w, lambda)
    }
    shape <- optimized$shape
    chi <- optimized$chi
    log_integral <- optimized$log_integral
    inverse_omega_mean <- optimized$inverse_omega_mean
    omega_kl <- iw_gig_chisq_kl(chi, inverse_omega_mean, log_integral)

    # 6. Evaluate the full ELBO and check the relative improvement.
    negative_effect_kl <- iw_negative_effect_kl(
      effects, prior_variances, prior_weights
    )
    if (is.null(mix)) total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
    elbo[iteration] <- optimized$objective +
      N * sum(v * total_mean) +
      negative_effect_kl

    trace_rows[[iteration]] <- iw_iteration_diagnostics(
      iteration, elbo[iteration], optimized, inverse_omega_mean, effects, verbose)

    if (iteration > 1L) {
      elbo_change <- abs(elbo[iteration] - elbo[iteration - 1L])
      if (is.finite(elbo_change) &&
          elbo_change < tol * (1 + abs(elbo[iteration - 1L]))) {
        converged <- TRUE
        elbo <- elbo[seq_len(iteration)]
        trace_rows <- trace_rows[seq_len(iteration)]
        break
      }
    }
  }

  Rbar <- if (isTRUE(return_R)) {
    iw_make_Rbar(R0, lambda, bins, if (!is.null(mix)) iw_mixture_operator(mix, w, lambda))
  } else NULL
  iw_build_result(
    effects, prior_variances, eta0, lambda, Rbar, inverse_omega_mean,
    shape, chi, omega_kl, elbo, trace_rows, inputs, converged, track_fit,
    supplied_call, optimized)
}

iw_update_effect <- function(
    mean_without_effect, v, working_matrix = NULL, working_diagonal, N,
    prior_variance, inverse_omega_mean, prior_weights,
    contribution_from_other_effects = NULL) {
  if (is.null(contribution_from_other_effects)) {
    contribution_from_other_effects <- as.numeric(working_matrix %*% mean_without_effect)
  }
  natural_mean <- v -
    inverse_omega_mean * contribution_from_other_effects

  posterior_variance <- 1 / (
    1 / prior_variance +
      N * inverse_omega_mean * working_diagonal
  )
  posterior_mean <- posterior_variance * N * natural_mean
  posterior_second_moment <- posterior_mean^2 + posterior_variance

  log_bayes_factor <-
    0.5 * (
      log(posterior_variance / prior_variance) + 1 -
        posterior_second_moment / prior_variance
    ) +
    N * posterior_mean * natural_mean -
    0.5 * N * inverse_omega_mean *
      working_diagonal * posterior_second_moment

  # The normalizer of the SNP posterior is the single-effect Bayes factor.
  log_weights <- log(prior_weights) + log_bayes_factor
  offset <- max(log_weights)
  weights <- exp(log_weights - offset)
  total <- sum(weights)
  alpha <- weights / total

  list(
    alpha = alpha,
    lbf = offset + log(total),
    mu = posterior_mean,
    variance = posterior_variance,
    second_moment = posterior_second_moment,
    mean = alpha * posterior_mean,
    s2 = posterior_variance,
    m2 = posterior_second_moment,
    m = alpha * posterior_mean
  )
}

iw_initialize_effect <- function(
    number_of_variants, prior_variance, prior_weights) {
  posterior_variance <- rep(prior_variance, number_of_variants)
  posterior_second_moment <- posterior_variance
  posterior_mean_vector <- numeric(number_of_variants)
  list(
    alpha = prior_weights,
    mu = numeric(number_of_variants),
    variance = posterior_variance,
    second_moment = posterior_second_moment,
    mean = posterior_mean_vector,
    # Compatibility aliases used by the shared SER and plotting utilities.
    s2 = posterior_variance,
    m2 = posterior_second_moment,
    m = posterior_mean_vector
  )
}

iw_negative_effect_kl <- function(
    effects, prior_variances, prior_weights) {
  value <- 0

  for (effect_index in seq_along(effects)) {
    effect <- effects[[effect_index]]
    active <- effect$alpha > 0
    normal_term <- 0.5 * (
      log(effect$variance / prior_variances[effect_index]) + 1 -
        effect$second_moment / prior_variances[effect_index]
    )
    value <- value + sum(effect$alpha[active] * (
      log(prior_weights[active]) - log(effect$alpha[active]) +
        normal_term[active]
    ))
  }

  value
}
