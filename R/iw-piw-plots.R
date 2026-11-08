# PIP plots and comparisons use the final reported posterior and sets.

#' Plot posterior inclusion probabilities and reported credible sets
#'
#' @param object A fitted model.
#' @param postprocessed Optional internal IW postprocessing result.
#' @param sets Optional list of variant-index sets to display; defaults to the
#'   sets already stored in `object`.
#' @param causal Optional known causal variant indices to highlight.
#' @param R Optional correlation matrix for displayed purity values. Defaults
#'   to the fit's purity matrix; this does not recompute or filter the sets.
#' @param main,xlab,ylab Plot title and axis labels.
#' @param point_cex,title_cex Size multipliers for PIP points and title.
#' @param credible_set_cex,credible_set_lwd Size and line width of set markers.
#' @param legend_cex,legend_point_cex Size multipliers for legend text and symbols.
#' @param causal_cex Size multiplier for known-causal markers.
#' @param legend_position Position of the credible-set legend, passed to
#'   [graphics::legend()].
#' @param credible_set_colors Vector of colors, assigned in credible-set order
#'   and recycled when exhausted. The default is the 23-color palette used by
#'   `susieR::susie_plot()`.
#' @return Invisibly, a list containing the plotted `pip` vector and `sets`.
#' @seealso [plot_comparison()], [credible_sets()]
#' @export
plot_pip <- function(
    object, postprocessed = NULL, sets = NULL, causal = integer(),
    R = NULL, main = iw_piw_method_label(object),
    xlab = "Variant index", ylab = "PIP",
    point_cex = 0.7, title_cex = 0.9,
    credible_set_cex = 1.5, credible_set_lwd = 2.5,
    legend_cex = 0.62, legend_point_cex = 1.2,
    causal_cex = 1.15,
    credible_set_colors = c(
      "dodgerblue2", "green4", "#6A3D9A", "#FF7F00", "gold1",
      "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F",
      "gray70", "khaki2", "maroon", "orchid1", "deeppink1", "blue1",
      "steelblue4", "darkturquoise", "green1", "yellow4", "yellow3",
      "darkorange4", "brown"
    ), legend_position = "topright") {
  use_stored_purity <- is.null(sets) && is.null(postprocessed)
  pip <- if (is.null(postprocessed)) iw_piw_pip(object) else postprocessed$pip
  if (is.null(sets) && !is.null(postprocessed)) sets <- postprocessed$reported_sets
  if (is.null(sets) && !is.null(object$sets)) sets <- iw_piw_cs_list(object$sets)
  if (is.null(sets)) sets <- list()
  R <- iw_piw_selected_ld(object, R)
  J <- length(pip)
  graphics::plot(
    seq_len(J), pip, type = "n", ylim = c(0, 1),
    xlab = xlab, ylab = ylab, main = main,
    cex.main = title_cex, las = 1
  )
  graphics::grid(col = "grey82", lty = 3)
  graphics::points(seq_len(J), pip, pch = 16, cex = point_cex, col = "black")

  legend_labels <- character(length(sets))
  legend_colors <- character(length(sets))
  for (i in seq_along(sets)) {
    variants <- sets[[i]]
    color <- credible_set_colors[
      (i - 1L) %% length(credible_set_colors) + 1L
    ]
    graphics::points(
      variants, pip[variants], pch = 1, lwd = credible_set_lwd,
      cex = credible_set_cex,
      col = color
    )
    purity <- if (!is.null(R)) {
      iw_minimum_set_correlation(variants, R)
    } else if (use_stored_purity &&
               !is.null(object$sets$purity) &&
               i <= nrow(object$sets$purity)) {
      object$sets$purity[i, "min.abs.corr"]
    } else NA_real_
    set_name <- if (!is.null(names(sets)) && nzchar(names(sets)[i])) {
      names(sets)[i]
    } else {
      paste0("L", i)
    }
    legend_labels[i] <- if (is.finite(purity)) {
      sprintf("%s: size=%d, purity=%.3f", set_name, length(variants), purity)
    } else {
      sprintf("%s: size=%d", set_name, length(variants))
    }
    legend_colors[i] <- color
  }
  if (length(causal)) {
    graphics::points(
      causal, pip[causal], pch = 16, cex = causal_cex, col = "firebrick"
    )
    graphics::rug(causal, col = "firebrick", lwd = 1.5)
  }
  if (length(sets)) {
    graphics::legend(
      legend_position, legend = legend_labels, col = legend_colors,
      pch = 1, pt.cex = legend_point_cex, pt.lwd = credible_set_lwd,
      cex = legend_cex, bty = "n"
    )
  }
  invisible(list(pip = pip, sets = sets))
}

#' Compare PIP plots from several fitted models
#'
#' @param results Named list of fitted models. Each entry may alternatively
#'   contain `object`, optional `postprocessed`, and optional `R`.
#' @param ncol Number of plot columns.
#' @param main Optional overall title.
#' @param point_cex Size multiplier for PIP points.
#' @inheritParams plot_pip
#' @return Invisibly, the input `results`. Graphics layout is restored on exit.
#' @seealso [plot_pip()]
#' @export
plot_comparison <- function(
    results, causal = integer(), ncol = 3L,
    main = NULL, point_cex = 0.65,
    credible_set_cex = 1.5, credible_set_lwd = 2.5,
    legend_cex = 0.62, legend_point_cex = 1.2,
    causal_cex = 1.15, legend_position = "topright") {
  if (is.null(names(results))) names(results) <- paste("Method", seq_along(results))
  nrow <- ceiling(length(results) / ncol)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(nrow, ncol), mar = c(4.2, 4.2, 3.1, 0.8),
                oma = c(0, 0, if (is.null(main)) 0 else 2, 0))
  for (i in seq_along(results)) {
    item <- results[[i]]
    if (is.list(item) && !is.null(item$object)) {
      plot_pip(
        item$object, postprocessed = item$postprocessed,
        causal = causal, R = item$R,
        main = names(results)[i], point_cex = point_cex,
        credible_set_cex = credible_set_cex,
        credible_set_lwd = credible_set_lwd,
        legend_cex = legend_cex,
        legend_point_cex = legend_point_cex,
        causal_cex = causal_cex, legend_position = legend_position
      )
    } else {
      plot_pip(
        item, causal = causal, main = names(results)[i], point_cex = point_cex,
        credible_set_cex = credible_set_cex,
        credible_set_lwd = credible_set_lwd,
        legend_cex = legend_cex,
        legend_point_cex = legend_point_cex,
        causal_cex = causal_cex, legend_position = legend_position
      )
    }
  }
  if (!is.null(main)) graphics::mtext(main, outer = TRUE, line = 0.4, cex = 1.15)
  invisible(results)
}
