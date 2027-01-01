# Registered S3 methods for public and internal fit classes.

#' @export
#' @noRd
print.susie_iw <- function(x, ...) {
  cat("SuSiE-IW (collapsed-R) fit\n")
  if (!is.null(x$w_mix)) {
    cat("  linear mixture weight: ", format(x$w_mix),
        " (", x$diagnostics$parameters$status[3L], ")\n", sep = "")
  }
  cat("  lambda:", format(x$selected_lambda), "\n")
  cat("  eta0:", format(x$eta0), "\n")
  cat("  reported CS:", length(credible_sets(x)),
      " SER fallback:", isTRUE(x$postprocess$fallback_used), "\n")
  cat("  purity matrix:", x$purity_matrix, "\n")
  status <- x$diagnostics$parameters$status
  cat("  parameter status: lambda", status[seq_along(x$selected_lambda)],
      "; eta0", status[length(x$selected_lambda) + 1L], "\n")
  cat("  converged:", isTRUE(x$converged), "\n")
  invisible(x)
}

#' @export
#' @noRd
print.susie_piw <- function(x, ...) {
  print(x$piw)
  cat("  Reported credible sets:", length(x$sets$cs), "\n")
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

#' @export
#' @noRd
print.piw_fit <- function(x, ...) {
  cat("SuSiE-PIW: reported L =", x$reported_L, " lambda =", format(x$selected_lambda),
      " eta0 =", format(x$eta0), "\n")
  cat("  Selected candidate components (fitting diagnostic):", x$selected_L, "\n")
  if (!is.null(x$parameter_method)) cat("  Parameter method:", x$parameter_method, "\n")
  if (!is.null(x$selection)) cat("  Selection rule:", x$selection, "\n")
  cat("  Purity matrix:", x$purity_matrix, "\n")
  cat("  Parameter status: lambda", x$diagnostics$parameters$status[1L],
      "; eta0", x$diagnostics$parameters$status[2L], "\n")
  cat("  PIW score:", format(x$objective),
      " RSS fits:", x$rss_fit_count, " selected converged:", x$converged, "\n")
  if (!is.null(x$diagnostics$all_candidates_converged)) {
    cat("  All candidates converged:", x$diagnostics$all_candidates_converged, "\n")
    if (length(x$diagnostics$selection$rss_nonconverged_L)) {
      cat("  Unconverged RSS candidates:",
          paste(x$diagnostics$selection$rss_nonconverged_L, collapse = ", "), "\n")
    }
  }
  invisible(x)
}

#' Summary and plot methods for robust SuSiE fits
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
summary.susie_piw <- function(object, ...) {
  summarize_fit(object, ...)
}

#' @rdname fit-methods
#' @export
plot.susie_iw <- function(x, y = NULL, ...) {
  if (!is.null(y)) stop("y is not used when plotting a fitted model")
  plot_pip(x, ...)
}

#' @rdname fit-methods
#' @export
plot.susie_piw <- function(x, y = NULL, ...) {
  if (!is.null(y)) stop("y is not used when plotting a fitted model")
  plot_pip(x, ...)
}
