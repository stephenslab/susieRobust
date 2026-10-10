# AIW-specific input normalization and parameter domains.

# Validate once at the fitting boundary; return normalized data and settings.
aiw_validate_inputs <- function(
    v, R0, N, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-4, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0",
    eta0_min = 1e-6, parameter_method = c("normal", "joint_t")) {
  parameter_method <- match.arg(parameter_method)
  iw_aiw_validate_summary_vector(v, "v")
  R0 <- iw_aiw_validate_reference_matrix(R0, length(v))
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
  iw_aiw_validate_scalar(N, "N", lower = 2)
  if (!is.null(lambda_fixed)) {
    iw_aiw_validate_scalar(lambda_fixed, "lambda_fixed", 0, 1)
    lambda_min <- lambda_max <- lambda_init <- lambda_fixed
  }
  if (!is.null(eta0_fixed) &&
      (!is.numeric(eta0_fixed) || is.complex(eta0_fixed) ||
       length(eta0_fixed) != 1L || is.na(eta0_fixed) || eta0_fixed <= 0)) {
    stop("eta0_fixed must be NULL or one positive number (including Inf)")
  }
  if (parameter_method == "joint_t" && is.null(eta0_fixed)) {
    iw_aiw_validate_scalar(eta0_min, "eta0_min", .Machine$double.eps)
  }
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rrss"))
  iw_aiw_validate_scalar(lambda_min, "lambda_min", 0, 1)
  iw_aiw_validate_scalar(lambda_max, "lambda_max", lambda_min, 1)
  if (lambda_min == lambda_max) lambda_fixed <- lambda_min
  if (!is.null(lambda_init)) {
    iw_aiw_validate_scalar(lambda_init, "lambda_init", lambda_min, lambda_max)
  }
  iw_aiw_validate_scalar(rss_ridge, "rss_ridge", 0, 1)
  iw_aiw_validate_scalar(scaled_prior_variance, "scaled_prior_variance", 0)
  iw_aiw_validate_scalar(max_iter, "max_iter", 1, integer = TRUE)
  iw_aiw_validate_scalar(tol, "tol", .Machine$double.eps)
  iw_aiw_validate_scalar(selection_tolerance, "selection_tolerance", 0)
  iw_aiw_validate_scalar(coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  iw_aiw_validate_scalar(min_abs_corr, "min_abs_corr", 0, 1)
  iw_aiw_validate_scalar(optimizer_starts, "optimizer_starts", 1, integer = TRUE)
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
       parameter_method = parameter_method,
       eta0_min = if (parameter_method == "joint_t" && is.null(eta0_fixed)) eta0_min else NA_real_,
       max_iter = max_iter, tol = tol, coverage = coverage, min_abs_corr = min_abs_corr)
}
