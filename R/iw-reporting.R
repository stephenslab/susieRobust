# IW public-result assembly, purity references, and set construction.

# Build the public Collapsed-R object returned by susie_iw(). The fields
# familiar from susieR describe the final, post-processed solution. The exact
# pre-fallback method fit is retained under raw_fit, with raw_alpha and raw_pip
# supplied as convenient aliases.
iw_finalize_public_fit <- function(
    method_fit, v, N, R, method, subclass,
    coverage = 0.95, min_abs_corr = 0.5,
    ser_fallback = TRUE, partition_ser = FALSE, max_partition_sets = 3L,
    min_partition_probability = 0.1,
    prior_variance = 0.2, max_iter = 500L, tol = 1e-3,
    call = NULL, diagnostics = list()) {
  raw_fit <- iw_piw_unwrap_fit(method_fit)
  raw_susie <- iw_as_susie_object(raw_fit)
  raw_credible_sets <- iw_piw_get_cs(
    raw_susie, Xcorr = R, coverage = coverage,
    min_abs_corr = min_abs_corr, n_purity = ncol(R), check_symmetric = !inherits(R, "iw_ld_operator")
  )
  raw_sets <- iw_piw_cs_list(raw_credible_sets)

  if (isTRUE(ser_fallback)) {
    postprocessed <- iw_apply_ser_fallback(
      method_fit, v = v, N = N, R = R,
      coverage = coverage, min_abs_corr = min_abs_corr,
      partition_ser = partition_ser,
      max_partition_sets = max_partition_sets,
      min_partition_probability = min_partition_probability,
      prior_variance = prior_variance, max_iter = max_iter, tol = tol
    )
  } else {
    postprocessed <- structure(list(
      raw_sets = raw_sets,
      reported_sets = raw_sets,
      fallback_used = FALSE,
      partition_used = FALSE,
      partition = NULL,
      reported_fit = raw_fit,
      pip = as.numeric(raw_susie$pip),
      raw_credible_sets = raw_credible_sets
    ), class = "iw_postprocessed_fit")
  }

  final_fit <- iw_as_susie_object(postprocessed$reported_fit)
  final_fit$pip <- as.numeric(postprocessed$pip)
  final_fit$sets <- if (isTRUE(postprocessed$partition_used)) {
    iw_reported_sets_object(postprocessed$reported_sets, final_fit, R, coverage)
  } else {
    # Preserve the actual component indices and nominal coverage from susieR.
    iw_piw_get_cs(final_fit, Xcorr = R, coverage = coverage,
      min_abs_corr = min_abs_corr, n_purity = ncol(R), check_symmetric = !inherits(R, "iw_ld_operator"))
  }
  postprocessed$reported_sets <- iw_piw_cs_list(final_fit$sets)
  final_fit$method <- method
  final_fit$raw_fit <- raw_fit
  final_fit$raw_alpha <- as.matrix(raw_susie$alpha)
  final_fit$raw_pip <- as.numeric(raw_susie$pip)
  final_fit$raw_sets <- raw_sets
  final_fit$reported_sets <- postprocessed$reported_sets
  final_fit$postprocess <- postprocessed
  final_fit$iw <- diagnostics
  final_fit$diagnostics <- method_fit$diagnostics
  fallback_converged <- if (isTRUE(postprocessed$fallback_used)) {
    isTRUE(postprocessed$reported_fit$converged)
  } else NA
  final_fit$diagnostics$fallback <- list(
    used = isTRUE(postprocessed$fallback_used), converged = fallback_converged,
    status = if (!isTRUE(postprocessed$fallback_used)) "not_used" else
      if (fallback_converged) "converged" else "not_converged",
    iterations = if (isTRUE(postprocessed$fallback_used)) final_fit$niter else NA_integer_)
  final_fit$converged <- isTRUE(method_fit$converged) &&
    (!isTRUE(postprocessed$fallback_used) || isTRUE(fallback_converged))
  final_fit$diagnostics$converged <- final_fit$converged
  final_fit$call <- call
  class(final_fit) <- unique(c(subclass, "susie", class(final_fit)))
  final_fit
}

# The same chosen correlation matrix controls both the fallback trigger and
# filtering of the final set. Rhat is the core IW surrogate, even after SER.
iw_purity_reference <- function(method_fit, R0, purity_matrix = "R0",
                                materialize = TRUE) {
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rhat"))
  core <- method_fit$fit
  U <- weights <- NULL
  reference <- R0
  if (purity_matrix == "R0") {
    coefficients <- c(1, 0, 0)
    # Mixture always takes raw correlations. Preserve their off-diagonal
    # values for purity ties when diag(R0) differs from one by roundoff.
    diagonal <- diag(R0)
    if (!is.null(method_fit$mixture) && max(abs(diagonal - 1)) < 1e-12) {
      diagonal[] <- 1
    }
  } else {
    scale <- max(core$eta0, core$N)
    a <- if (purity_matrix == "Rbar") 1 else core$eta0 / scale
    b <- if (purity_matrix == "Rbar") 0 else core$N / scale
    if (!is.null(method_fit$mixture)) {
      op <- method_fit$mixture
      U <- op$U
      weights <- op$weights
      coefficients <- c(a, a * op$anchor, b)
      diagonal <- a * op$diagonal + b * core$v^2
    } else if (is.null(method_fit$bins)) {
      coefficients <- c(a * (1 - core$lambda), a * core$lambda, b)
      diagonal <- coefficients[1] * diag(R0) + coefficients[2] + b * core$v^2
    } else if (!is.null(core$Rbar)) {
      reference <- core$Rbar
      coefficients <- c(a, 0, b)
      diagonal <- a * diag(reference) + b * core$v^2
    } else {
      U <- method_fit$bins$U
      weights <- iw_bin_weights(method_fit$bins, core$lambda)
      coefficients <- c(a, a * core$lambda[1L], b)
      diagonal <- a * iw_bin_diagonal(method_fit$bins, core$lambda) + b * core$v^2
    }
  }
  if (any(!is.finite(diagonal)) || any(diagonal <= 0)) {
    stop("The chosen purity matrix must have finite entries and a positive diagonal")
  }
  operator <- structure(list(reference = reference, v = core$v, coefficients = coefficients,
    U = U, weights = weights,
    inverse_sd = 1 / sqrt(diagonal)), class = "iw_ld_operator")
  if (materialize) operator[, , drop = FALSE] else operator
}

# Internal correlation operator: construct only requested credible-set blocks.
#' @noRd
#' @export
dim.iw_ld_operator <- function(x) dim(x$reference)
#' @noRd
#' @export
`[.iw_ld_operator` <- function(x, i, j, ..., drop = TRUE) {
  if (missing(i)) i <- seq_len(nrow(x$reference))
  if (missing(j)) j <- seq_len(ncol(x$reference))
  ii <- seq_len(nrow(x$reference))[i]
  jj <- seq_len(ncol(x$reference))[j]
  a <- x$coefficients
  block <- if (is.null(x$U)) x$reference[i, j, drop = FALSE] else {
    value <- x$U[ii, , drop = FALSE] %*% (x$weights * t(x$U[jj, , drop = FALSE]))
    dimnames(value) <- dimnames(x$reference[i, j, drop = FALSE])
    value
  }
  if (a[1] != 1) block <- a[1] * block
  if (a[2] != 0) block <- block + a[2] * outer(ii, jj, `==`)
  if (a[3] != 0) block <- block + a[3] * outer(x$v[i], x$v[j])
  if (any(x$inverse_sd[c(i, j)] != 1)) {
    block <- x$inverse_sd[i] * t(t(block) * x$inverse_sd[j])
  }
  if (identical(ii, jj) && !anyDuplicated(ii)) {
    diag(block) <- 1
  } else {
    for (k in intersect(ii, jj)) block[ii == k, jj == k] <- 1
  }
  if (drop) drop(block) else block
}

iw_get_credible_sets <- function(
    object, R = NULL, coverage = 0.95, min_abs_corr = 0.5) {
  fit <- iw_piw_unwrap_fit(object)
  R <- iw_piw_selected_ld(object, R)
  if (is.null(R)) {
    stop("Supply R, or use a method object that stores selected_Rbar")
  }
  iw_piw_get_cs(
    fit, Xcorr = R, coverage = coverage, min_abs_corr = min_abs_corr,
    n_purity = ncol(R), check_symmetric = !inherits(R, "iw_ld_operator")
  )
}

iw_reported_sets_object <- function(sets, fit, R, coverage = 0.95) {
  sets <- iw_piw_cs_list(sets)
  if (!length(sets)) {
    return(list(
      cs = NULL, purity = NULL, cs_index = NULL, coverage = NULL,
      requested_coverage = coverage
    ))
  }
  if (is.null(names(sets)) || any(!nzchar(names(sets)))) {
    names(sets) <- paste0("L", seq_along(sets))
  }
  purity <- t(vapply(sets, function(variants) {
    if (length(variants) <= 1L) return(rep(1, 3L))
    values <- abs(R[variants, variants, drop = FALSE])
    values <- values[upper.tri(values)]
    c(min(values), mean(values), stats::median(values))
  }, numeric(3L)))
  colnames(purity) <- c("min.abs.corr", "mean.abs.corr", "median.abs.corr")
  rownames(purity) <- names(sets)

  alpha <- as.matrix(fit$alpha)
  set_coverage <- vapply(sets, function(variants) {
    if (nrow(alpha) == 1L) return(sum(alpha[1L, variants]))
    max(rowSums(alpha[, variants, drop = FALSE]))
  }, numeric(1L))
  list(
    cs = sets,
    purity = as.data.frame(purity),
    cs_index = seq_along(sets),
    coverage = set_coverage,
    requested_coverage = coverage
  )
}

iw_minimum_set_correlation <- function(variants, R) {
  variants <- as.integer(variants)
  if (length(variants) <= 1L) return(1)
  within_set <- abs(R[variants, variants, drop = FALSE])
  min(within_set[upper.tri(within_set)])
}
