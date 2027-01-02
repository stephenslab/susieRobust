# Registered S3 methods for public and internal fit classes.

#' @export
#' @noRd
print.susie_iw <- function(x, ...) {
  cat("SuSiE-IW (collapsed-R) fit\n")
  cat("  lambda:", format(x$selected_lambda), "\n")
  cat("  eta0:", format(x$eta0), "\n")
  cat("  reported CS:", length(credible_sets(x)),
      " SER fallback:", isTRUE(x$postprocess$fallback_used), "\n")
  cat("  purity matrix:", x$purity_matrix, "\n")
  cat("  parameter status: lambda", x$diagnostics$parameters$status[1L],
      "; eta0", x$diagnostics$parameters$status[2L], "\n")
  cat("  converged:", isTRUE(x$converged), "\n")
  invisible(x)
}

#' @export
#' @noRd
print.collapsed_r_fit <- function(x, ...) {
  cat("Collapsed-R fit\n")
  cat("  lambda:", format(x$selected_lambda),
      " bounds: [", format(x$lambda_min), ", ",
      format(x$lambda_max), "]\n", sep = "")
  cat("  eta0:", format(x$eta0), "\n")
  cat("  L:", x$L, " converged:", x$converged, "\n")
  invisible(x)
}

#' Summary and plot methods for SuSiE-IW fits
#'
#' @param object A fitted model to summarize.
#' @param x A fitted model to plot.
#' @param y Unused; leave as `NULL`.
#' @param ... Additional arguments passed to [summarize_fit()] or [plot_pip()].
#' @return Summary methods return a one-row data frame. Plot methods return
#'   the plotted PIPs and credible sets invisibly.
#' @name fit-methods
#' @export
summary.susie_iw <- function(object, ...) {
  summarize_fit(object, ...)
}

#' @rdname fit-methods
#' @export
plot.susie_iw <- function(x, y = NULL, ...) {
  if (!is.null(y)) stop("y is not used when plotting a fitted model")
  plot_pip(x, ...)
}
