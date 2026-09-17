# Summarize parameters, credible sets, and convergence

Summarize parameters, credible sets, and convergence

## Usage

``` r
summarize_fit(object, postprocessed = NULL, causal = NULL)
```

## Arguments

- object:

  A fitted model.

- postprocessed:

  Optional internal IW postprocessing object; usually leave as `NULL` to
  summarize the public fit.

- causal:

  Optional vector of known causal variant indices, for simulations.

## Value

A one-row data frame with method, lambda, eta0, model component count,
reported credible-set count, convergence, purity reference, and fallback
status. If `causal` is supplied, also report the fraction of causal
variants in the set union, whether all are covered, and the number of
sets containing no causal variant. Detailed diagnostics remain in
`object$diagnostics`.

## See also

[`summary.susie_iw()`](https://stephenslab.github.io/susieRobust/reference/fit-methods.md),
[`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md)
