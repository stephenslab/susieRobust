# Extract the final reported credible sets

Return sets already stored in the fit, using its chosen purity rule.
This accessor does not recompute sets or change the reporting threshold.

## Usage

``` r
credible_sets(fit)
```

## Arguments

- fit:

  A fitted `susie_iw`, `susie_aiw`, or compatible `susie` object.

## Value

An unnamed list of integer variant-index vectors; an empty list when no
sets were retained. Full purity and coverage metadata are in `fit$sets`.

## See also

[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md),
[`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
