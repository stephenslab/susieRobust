# Shared IW/AIW summary-statistic conversion and basic validators.
# The z interface follows the known-sample-size Wald convention of susie_rss.

# The v interface uses N directly. The z interface uses working cross-products
# XtX = (N - 1) R0, Xty = (N - 1) v, and yty = N - 1. Preserve both the
# supplied sample size and the working size in the returned metadata.
iw_aiw_prepare_summary_inputs <- function(v = NULL, R0, N, z = NULL) {
  iw_aiw_require_susieR()
  has_v <- !is.null(v)
  has_z <- !is.null(z)
  if (has_v == has_z) {
    stop("Provide exactly one of v and z")
  }
  iw_aiw_validate_summary_vector(if (has_v) v else z, if (has_v) "v" else "z")
  R0 <- iw_aiw_validate_reference_matrix(R0, length(if (has_v) v else z))
  iw_aiw_validate_scalar(N, "N", lower = 2)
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

iw_aiw_validate_scalar <- function(x, name, lower = -Inf, upper = Inf,
                          integer = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (integer && x != floor(x))) {
    stop(name, " must be a finite ", if (integer) "integer " else "number ",
         "in [", lower, ", ", upper, "]", call. = FALSE)
  }
  invisible(x)
}

iw_aiw_validate_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE", call. = FALSE)
  }
  invisible(x)
}

iw_aiw_validate_summary_vector <- function(x, name) {
  if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) || length(x) < 2L ||
      any(!is.finite(x))) {
    stop(name, " must be a finite numeric vector with at least two variants", call. = FALSE)
  }
  invisible(x)
}

iw_aiw_validate_reference_matrix <- function(R0, J) {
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
