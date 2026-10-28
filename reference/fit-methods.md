# Summary and plot methods for robust SuSiE fits

Summary and plot methods for robust SuSiE fits

## Usage

``` r
# S3 method for class 'susie_iw'
summary(object, ...)

# S3 method for class 'susie_piw'
summary(object, ...)

# S3 method for class 'susie_iw'
plot(x, y = NULL, ...)

# S3 method for class 'susie_piw'
plot(x, y = NULL, ...)
```

## Arguments

- object:

  A fitted model to summarize.

- ...:

  Additional arguments passed to
  [`summarize_fit()`](https://stephenslab.github.io/susieRobust/reference/summarize_fit.md)
  or
  [`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md).

- x:

  A fitted model to plot.

- y:

  Unused; leave as `NULL`.

## Value

Summary methods return a one-row data frame. Plot methods return the
plotted PIPs and credible sets invisibly.
