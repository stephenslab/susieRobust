# IW-specific input normalization and parameter domains.

# Normalize inputs and initial parameter settings without updating the posterior.
iw_prepare_inputs <- function(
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
    lambda_fixed = NULL, eta0_fixed = NULL, eigen_bins = 1L) {
  for (name in c("estimate_prior_variance", "verbose", "track_fit")) {
    iw_piw_validate_flag(get(name), name)
  }
  iw_piw_validate_scalar(max_iter, "max_iter", 1, integer = TRUE)
  iw_piw_validate_scalar(optimizer_starts, "optimizer_starts", 1, integer = TRUE)
  if (!is.list(optimizer_control) || (length(optimizer_control) &&
      (is.null(names(optimizer_control)) || any(!nzchar(names(optimizer_control)))))) {
    stop("optimizer_control must be a named list")
  }
  iw_piw_validate_scalar(eigen_bins, "eigen_bins", 1, length(v) + 1, integer = TRUE)
  eigen_bins <- as.integer(eigen_bins)
  iw_validate_fixed(lambda_fixed, eta0_fixed, eigen_bins)
  if (is.null(lambda_fixed) && length(lambda_min) == 1L &&
      length(lambda_max) == 1L && isTRUE(lambda_min == lambda_max)) {
    lambda_fixed <- lambda_min
  }
  checked <- iw_validate_inputs(
    v, R0, N, L,
    if (is.null(lambda_fixed)) lambda_min else min(lambda_fixed),
    if (is.null(lambda_fixed)) lambda_max else max(lambda_fixed),
    if (is.null(eta0_fixed)) eta0_bounds else c(1, 1e8)
  )
  v <- checked$v
  R0 <- checked$R0
  N <- checked$N
  L <- checked$L
  lambda_min <- checked$lambda_min
  lambda_max <- checked$lambda_max
  eta0_bounds <- checked$eta0_bounds
  number_of_variants <- length(v)

  if (!is.null(eta0_fixed)) eta0_init <- eta0_fixed
  if (is.null(eta0_fixed) &&
      (length(eta0_init) != 1L || !is.finite(eta0_init) || eta0_init <= 0)) {
    stop("eta0_init must be one positive finite number")
  }
  eta0 <- if (is.null(eta0_fixed)) {
    min(max(eta0_init, eta0_bounds[1L]), eta0_bounds[2L])
  } else eta0_fixed

  if (!is.null(lambda_fixed)) {
    lambda_fixed <- rep_len(lambda_fixed, eigen_bins)
    lambda_init <- lambda_fixed
  }
  if (is.null(lambda_init)) {
    lambda_init <- if (lambda_min > 0) {
      sqrt(lambda_min * lambda_max)
    } else {
      (lambda_min + lambda_max) / 2
    }
  }
  if (!is.numeric(lambda_init) || is.complex(lambda_init) || !is.null(dim(lambda_init)) ||
      !length(lambda_init) %in% c(1L, eigen_bins) || any(!is.finite(lambda_init)) ||
      any(lambda_init < lambda_min | lambda_init > lambda_max)) {
    stop("lambda_init must lie between lambda_min and lambda_max and have length 1 or eigen_bins")
  }
  lambda <- rep_len(as.numeric(lambda_init), eigen_bins)

  if (length(prior_variance) == 1L) {
    prior_variances <- rep(as.numeric(prior_variance), L)
  } else {
    prior_variances <- as.numeric(prior_variance)
  }
  if (length(prior_variances) != L ||
      any(!is.finite(prior_variances)) || any(prior_variances <= 0)) {
    stop("prior_variance must contain one positive value or one per effect")
  }

  if (is.null(prior_weights)) {
    prior_weights <- rep(1 / number_of_variants, number_of_variants)
  }
  prior_weights <- as.numeric(prior_weights)
  if (length(prior_weights) != number_of_variants ||
      any(!is.finite(prior_weights)) || any(prior_weights <= 0)) {
    stop("prior_weights must contain one positive value per variant")
  }
  if (!is.finite(sum(prior_weights))) stop("prior_weights must have a finite positive sum")
  prior_weights <- prior_weights / sum(prior_weights)

  if (length(max_iter) != 1L || max_iter < 1L ||
      length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("max_iter must be positive and tol must be a positive finite number")
  }
  if (length(optimizer_starts) != 1L || optimizer_starts < 1L) {
    stop("optimizer_starts must be a positive integer")
  }

  list(v = v, R0 = R0, N = N, L = L,
       lambda_min = lambda_min, lambda_max = lambda_max, eta0_bounds = eta0_bounds,
       eta0 = eta0, lambda = lambda, prior_variances = prior_variances,
       prior_weights = prior_weights, max_iter = max_iter, tol = tol,
       lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed, eigen_bins = eigen_bins)
}

iw_validate_inputs <- function(
    v, R0, N, L, lambda_min, lambda_max, eta0_bounds) {
  iw_piw_validate_summary_vector(v, "v")
  # The public interface checks the input type before passing the numeric
  # matrix to the core. A Ledoit-Wolf estimate can have non-unit diagonal.
  R0 <- iw_piw_validate_reference_matrix(R0, length(v), unit_diagonal = FALSE)
  iw_piw_validate_scalar(N, "N", lower = 0)
  v <- as.numeric(v)
  R0 <- as.matrix(R0)
  number_of_variants <- length(v)

  if (number_of_variants < 2L || any(!is.finite(v))) {
    stop("v must be a finite vector containing at least two variants")
  }
  if (!all(dim(R0) == c(number_of_variants, number_of_variants)) ||
      any(!is.finite(R0))) {
    stop("R0 must be a finite length(v) by length(v) matrix")
  }
  if (length(N) != 1L || !is.finite(N) || N <= 0) {
    stop("N must be one positive finite number")
  }

  if (!is.numeric(L) || is.complex(L) || length(L) != 1L ||
      !is.finite(L) || L != floor(L) || L < 1L || L >= number_of_variants) {
    stop("L must be one integer between 1 and length(v) - 1")
  }
  L <- as.integer(L)
  if (length(lambda_min) != 1L || length(lambda_max) != 1L ||
      !is.finite(lambda_min) || !is.finite(lambda_max) ||
      lambda_min < 0 || lambda_max > 1 || lambda_min > lambda_max) {
    stop("lambda_min and lambda_max must satisfy 0 <= min <= max <= 1")
  }

  eta0_bounds <- as.numeric(eta0_bounds)
  if (length(eta0_bounds) != 2L || any(!is.finite(eta0_bounds)) ||
      eta0_bounds[1L] <= 0 || eta0_bounds[2L] <= eta0_bounds[1L]) {
    stop("eta0_bounds must contain two increasing positive values")
  }

  list(
    v = v,
    R0 = (R0 + t(R0)) / 2,
    N = as.numeric(N),
    L = L,
    lambda_min = as.numeric(lambda_min),
    lambda_max = as.numeric(lambda_max),
    eta0_bounds = eta0_bounds
  )
}

iw_validate_fixed <- function(lambda_fixed, eta0_fixed, eigen_bins = 1L) {
  if (!is.null(lambda_fixed) &&
      (!is.numeric(lambda_fixed) || is.complex(lambda_fixed) ||
       !is.null(dim(lambda_fixed)) || !length(lambda_fixed) %in% c(1L, eigen_bins) ||
       any(!is.finite(lambda_fixed)) || any(lambda_fixed < 0 | lambda_fixed > 1))) {
    stop("lambda_fixed must be NULL or one finite number in [0, 1]",
         " or a vector of eigen_bins such numbers")
  }
  if (!is.null(eta0_fixed) &&
      (!is.numeric(eta0_fixed) || is.complex(eta0_fixed) ||
       length(eta0_fixed) != 1L || !is.finite(eta0_fixed) || eta0_fixed <= 0)) {
    stop("eta0_fixed must be NULL or one positive finite number; ",
         "use SuSiE-RSS for the infinite-concentration limit")
  }
}
