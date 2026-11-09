# Plot posterior inclusion probabilities and reported credible sets

Plot posterior inclusion probabilities and reported credible sets

## Usage

``` r
plot_pip(
  object,
  postprocessed = NULL,
  sets = NULL,
  causal = integer(),
  R = NULL,
  main = iw_piw_method_label(object),
  xlab = "Variant index",
  ylab = "PIP",
  point_cex = 0.7,
  title_cex = 0.9,
  credible_set_cex = 1.5,
  credible_set_lwd = 2.5,
  legend_cex = 0.62,
  legend_point_cex = 1.2,
  causal_cex = 1.15,
  credible_set_colors = c("dodgerblue2", "green4", "#6A3D9A", "#FF7F00", "gold1",
    "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F", "gray70", "khaki2",
    "maroon", "orchid1", "deeppink1", "blue1", "steelblue4", "darkturquoise", "green1",
    "yellow4", "yellow3", "darkorange4", "brown"),
  legend_position = "topright"
)
```

## Arguments

- object:

  A fitted model.

- postprocessed:

  Optional internal IW postprocessing result.

- sets:

  Optional list of variant-index sets to display; defaults to the sets
  already stored in `object`.

- causal:

  Optional known causal variant indices to highlight.

- R:

  Optional correlation matrix for displayed purity values. Defaults to
  the fit's purity matrix; this does not recompute or filter the sets.

- main, xlab, ylab:

  Plot title and axis labels.

- point_cex, title_cex:

  Size multipliers for PIP points and title.

- credible_set_cex, credible_set_lwd:

  Size and line width of set markers.

- legend_cex, legend_point_cex:

  Size multipliers for legend text and symbols.

- causal_cex:

  Size multiplier for known-causal markers.

- credible_set_colors:

  Vector of colors, assigned in credible-set order and recycled when
  exhausted. The default is the 23-color palette used by
  [`susieR::susie_plot()`](https://rdrr.io/pkg/susieR/man/susie_plots.html).

- legend_position:

  Position of the credible-set legend, passed to
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html).

## Value

Invisibly, a list containing the plotted `pip` vector and `sets`.

## See also

[`plot_comparison()`](https://stephenslab.github.io/susieRobust/reference/plot_comparison.md),
[`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md)
