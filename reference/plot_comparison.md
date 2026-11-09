# Compare PIP plots from several fitted models

Compare PIP plots from several fitted models

## Usage

``` r
plot_comparison(
  results,
  causal = integer(),
  ncol = 3L,
  main = NULL,
  point_cex = 0.65,
  credible_set_cex = 1.5,
  credible_set_lwd = 2.5,
  legend_cex = 0.62,
  legend_point_cex = 1.2,
  causal_cex = 1.15,
  legend_position = "topright"
)
```

## Arguments

- results:

  Named list of fitted models. Each entry may alternatively contain
  `object`, optional `postprocessed`, and optional `R`.

- causal:

  Optional known causal variant indices to highlight.

- ncol:

  Number of plot columns.

- main:

  Optional overall title.

- point_cex:

  Size multiplier for PIP points.

- credible_set_cex, credible_set_lwd:

  Size and line width of set markers.

- legend_cex, legend_point_cex:

  Size multipliers for legend text and symbols.

- causal_cex:

  Size multiplier for known-causal markers.

- legend_position:

  Position of the credible-set legend, passed to
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html).

## Value

Invisibly, the input `results`. Graphics layout is restored on exit.

## See also

[`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)
