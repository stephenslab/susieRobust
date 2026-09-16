# Input conventions, parameter domains, and method-specific validation.

# Validate either the paper's marginal association v = X'y/N or a marginal
# z-score vector. The v interface uses N exactly. The z interface mirrors the
# finite-sample adjustment in susieR::susie_rss and therefore has working
# sufficient statistics XtX = (N - 1) R0 and yty = N - 1.
iw_prepare_summary_inputs <- function(v = NULL, R0, N, z = NULL) {
  iw_require_susieR()
  has_v <- !is.null(v)
  has_z <- !is.null(z)
  if (has_v == has_z) {
    stop("Provide exactly one of v and z")
  }
  validate_summary_vector(if (has_v) v else z, if (has_v) "v" else "z")
  R0 <- validate_reference_matrix(R0, length(if (has_v) v else z))
  validate_scalar(N, "N", lower = 2)
  summary_statistic <- if (has_v) as.numeric(v) else as.numeric(z)
  if (!length(summary_statistic) || any(!is.finite(summary_statistic))) {
    stop(if (has_v) "v must be a nonempty finite vector" else
      "z must be a nonempty finite vector")
  }
  if (!all(dim(R0) == c(length(summary_statistic),
                        length(summary_statistic))) ||
      any(!is.finite(R0))) {
    stop("R0 must be a finite square matrix matching the summary statistic")
  }
  if (length(N) != 1L || !is.finite(N) || N <= 0) {
    stop("N must be one positive finite number")
  }

  if (has_v) {
    internal_v <- summary_statistic
    adjusted_z <- NULL
    effective_N <- as.numeric(N)
    input <- "v"
  } else {
    if (N <= 2) stop("N must be greater than 2 when z is supplied")
    if (max(abs(summary_statistic)) > sqrt(.Machine$double.xmax) / 2) {
      # Preserve the established arithmetic for ordinary inputs, but scale
      # first when squaring a large finite z-score would overflow.
      scale <- pmax(abs(summary_statistic), sqrt(N - 2))
      internal_v <- (summary_statistic / scale) /
        sqrt((summary_statistic / scale)^2 + (sqrt(N - 2) / scale)^2)
      adjusted_z <- internal_v * sqrt(N - 1)
    } else {
      adjusted_z <- summary_statistic * sqrt(
        (N - 1) / (summary_statistic^2 + N - 2)
      )
    }
    effective_N <- as.numeric(N - 1)
    internal_v <- adjusted_z / sqrt(effective_N)
    input <- "z"
  }

  list(
    input = input,
    v = internal_v,
    z = if (has_z) summary_statistic else NULL,
    adjusted_z = adjusted_z,
    R0 = (R0 + t(R0)) / 2,
    supplied_N = as.numeric(N),
    effective_N = effective_N
  )
}

# Normalize inputs and initial parameter settings without updating the posterior.
collapsed_r_prepare_inputs <- function(
    v, R0, N, L = 5L,
    lambda_min = 1e-5,
    lambda_max = 0.2,
    lambda_init = NULL,
    eta0_init = 100,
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
    lambda_fixed = NULL, eta0_fixed = NULL) {
  for (name in c("estimate_prior_variance", "verbose", "track_fit")) {
    validate_flag(get(name), name)
  }
  validate_scalar(max_iter, "max_iter", 1, integer = TRUE)
  validate_scalar(optimizer_starts, "optimizer_starts", 1, integer = TRUE)
  if (!is.list(optimizer_control) || (length(optimizer_control) &&
      (is.null(names(optimizer_control)) || any(!nzchar(names(optimizer_control)))))) {
    stop("optimizer_control must be a named list")
  }
  collapsed_r_validate_fixed(lambda_fixed, eta0_fixed)
  if (is.null(lambda_fixed) && length(lambda_min) == 1L &&
      length(lambda_max) == 1L && isTRUE(lambda_min == lambda_max)) {
    lambda_fixed <- lambda_min
  }
  checked <- collapsed_r_validate_inputs(
    v, R0, N, L,
    if (is.null(lambda_fixed)) lambda_min else lambda_fixed,
    if (is.null(lambda_fixed)) lambda_max else lambda_fixed,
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

  if (!is.null(lambda_fixed)) lambda_init <- lambda_fixed
  if (is.null(lambda_init)) {
    lambda_init <- if (lambda_min > 0) {
      sqrt(lambda_min * lambda_max)
    } else {
      (lambda_min + lambda_max) / 2
    }
  }
  if (length(lambda_init) != 1L || !is.finite(lambda_init) ||
      lambda_init < lambda_min || lambda_init > lambda_max) {
    stop("lambda_init must lie between lambda_min and lambda_max")
  }
  lambda <- as.numeric(lambda_init)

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
       lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed)
}

collapsed_r_validate_inputs <- function(
    v, R0, N, L, lambda_min, lambda_max, eta0_bounds) {
  validate_summary_vector(v, "v")
  R0 <- validate_reference_matrix(R0, length(v))
  validate_scalar(N, "N", lower = 0)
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

collapsed_r_validate_fixed <- function(lambda_fixed, eta0_fixed) {
  if (!is.null(lambda_fixed) &&
      (!is.numeric(lambda_fixed) || is.complex(lambda_fixed) ||
       length(lambda_fixed) != 1L || !is.finite(lambda_fixed) ||
       lambda_fixed < 0 || lambda_fixed > 1)) {
    stop("lambda_fixed must be NULL or one finite number in [0, 1]")
  }
  if (!is.null(eta0_fixed) &&
      (!is.numeric(eta0_fixed) || is.complex(eta0_fixed) ||
       length(eta0_fixed) != 1L || !is.finite(eta0_fixed) || eta0_fixed <= 0)) {
    stop("eta0_fixed must be NULL or one positive finite number; ",
         "use SuSiE-RSS for the infinite-concentration limit")
  }
}

# Validate once at the fitting boundary; return normalized data and settings.
aiw_validate_inputs <- function(
    v, R0, N, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-6, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0",
    eta0_min = 1e-6) {
  validate_summary_vector(v, "v")
  R0 <- validate_reference_matrix(R0, length(v))
  v <- as.numeric(v)
  R0 <- as.matrix(R0)
  J <- length(v)
  if (J < 2L || any(!is.finite(v)) || !is.numeric(R0) ||
      !identical(dim(R0), c(J, J)) || any(!is.finite(R0))) {
    stop("v and R0 must be finite and have matching dimensions with J >= 2")
  }
  if (max(abs(R0 - t(R0))) > 1e-8 * max(1, max(abs(R0)))) {
    stop("R0 must be symmetric")
  }
  R0 <- (R0 + t(R0)) / 2
  if (max(abs(diag(R0) - 1)) > 1e-6) {
    stop("R0 must have unit diagonal for the standardized RSS model")
  }
  validate_scalar(N, "N", lower = 2)
  if (!is.null(lambda_fixed)) {
    validate_scalar(lambda_fixed, "lambda_fixed", 0, 1)
    lambda_min <- lambda_max <- lambda_init <- lambda_fixed
  }
  if (!is.null(eta0_fixed) &&
      (!is.numeric(eta0_fixed) || is.complex(eta0_fixed) ||
       length(eta0_fixed) != 1L || is.na(eta0_fixed) || eta0_fixed <= 0)) {
    stop("eta0_fixed must be NULL or one positive number (including Inf)")
  }
  if (is.null(eta0_fixed)) validate_scalar(eta0_min, "eta0_min", .Machine$double.eps)
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rrss"))
  validate_scalar(lambda_min, "lambda_min", 0, 1)
  validate_scalar(lambda_max, "lambda_max", lambda_min, 1)
  if (lambda_min == lambda_max) lambda_fixed <- lambda_min
  if (!is.null(lambda_init)) {
    validate_scalar(lambda_init, "lambda_init", lambda_min, lambda_max)
  }
  validate_scalar(rss_ridge, "rss_ridge", 0, 1)
  validate_scalar(scaled_prior_variance, "scaled_prior_variance", 0)
  validate_scalar(max_iter, "max_iter", 1, integer = TRUE)
  validate_scalar(tol, "tol", .Machine$double.eps)
  validate_scalar(selection_tolerance, "selection_tolerance", 0)
  validate_scalar(coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  validate_scalar(min_abs_corr, "min_abs_corr", 0, 1)
  validate_scalar(optimizer_starts, "optimizer_starts", 1, integer = TRUE)
  if (!is.list(optimizer_control) ||
      (length(optimizer_control) &&
       (is.null(names(optimizer_control)) || any(!nzchar(names(optimizer_control))))) ||
      length(setdiff(names(optimizer_control), c("maxit", "factr", "pgtol", "trace", "REPORT")))) {
    stop("optimizer_control may contain maxit, factr, pgtol, trace and REPORT")
  }
  for (flag in c("estimate_prior_variance", "keep_fits", "verbose")) {
    value <- get(flag)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(flag, " must be TRUE or FALSE")
    }
  }
  if (!is.numeric(L) || is.complex(L) || !length(L) || any(!is.finite(L)) ||
      any(L != floor(L)) || any(L < 1 | L >= J) || anyDuplicated(L)) {
    stop("L must contain distinct integer candidates between 1 and J - 1")
  }
  L <- sort(as.integer(L))
  if (is.null(prior_weights)) prior_weights <- rep(1 / J, J)
  if (!is.numeric(prior_weights) || length(prior_weights) != J ||
      any(!is.finite(prior_weights)) || any(prior_weights < 0) ||
      sum(prior_weights) <= 0 || !is.finite(sum(prior_weights))) {
    stop("prior_weights must have J nonnegative finite entries and positive sum")
  }
  prior_weights <- prior_weights / sum(prior_weights)
  list(v = v, R0 = R0, N = N, L = L, prior_weights = prior_weights,
       lambda_min = lambda_min, lambda_max = lambda_max, rss_ridge = rss_ridge,
       selection_tolerance = selection_tolerance, keep_fits = keep_fits,
       lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed, purity_matrix = purity_matrix,
       eta0_min = if (is.null(eta0_fixed)) eta0_min else NA_real_,
       max_iter = max_iter, tol = tol, coverage = coverage, min_abs_corr = min_abs_corr)
}

validate_scalar <- function(x, name, lower = -Inf, upper = Inf,
                          integer = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (integer && x != floor(x))) {
    stop(name, " must be a finite ", if (integer) "integer " else "number ",
         "in [", lower, ", ", upper, "]", call. = FALSE)
  }
  invisible(x)
}

validate_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE", call. = FALSE)
  }
  invisible(x)
}

validate_summary_vector <- function(x, name) {
  if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) || length(x) < 2L ||
      any(!is.finite(x))) {
    stop(name, " must be a finite numeric vector with at least two variants", call. = FALSE)
  }
  invisible(x)
}

validate_reference_matrix <- function(R0, J) {
  R0 <- as.matrix(R0)
  if (!is.numeric(R0) || is.complex(R0) || !identical(dim(R0), c(J, J)) ||
      any(!is.finite(R0))) {
    stop("R0 must be a finite numeric square matrix matching the summary statistic")
  }
  if (max(abs(R0 - t(R0))) > 1e-8 * max(1, max(abs(R0)))) {
    stop("R0 must be symmetric")
  }
  if (max(abs(diag(R0) - 1)) > 1e-6) {
    stop("R0 must have unit diagonal for the standardized model")
  }
  # Eigenvalue validation is deferred to the cached decomposition in each
  # method, so validation does not require an additional factorization.
  R0
}
