# Compatibility alias for SuSiE-PIW

`susie_aiw()` is the former name of
[`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md).
It accepts the same arguments and now defaults to RSS-converged
candidates. Use `selection = "all"` to recover the previous all-fit
selection rule.

## Usage

``` r
susie_aiw(
  v = NULL,
  R0,
  N,
  z = NULL,
  L = seq_len(min(5L, ncol(R0) - 1L)),
  lambda_min = 1e-05,
  lambda_max = 0.2,
  lambda_init = NULL,
  rss_ridge = 1e-04,
  scaled_prior_variance = 0.2,
  estimate_prior_variance = TRUE,
  prior_weights = NULL,
  max_iter = 100L,
  tol = 0.001,
  selection_tolerance = 0.001,
  coverage = 0.95,
  min_abs_corr = 0.5,
  optimizer_starts = 5L,
  optimizer_control = list(),
  keep_fits = TRUE,
  verbose = FALSE,
  lambda_fixed = NULL,
  eta0_fixed = NULL,
  purity_matrix = "R0",
  eta0_min = 1e-06,
  parameter_method = c("normal", "joint_t"),
  selection = c("converged", "all")
)
```

## Arguments

- v:

  Numeric length-J vector of marginal associations, `X'y/N`, with
  standardized genotypes and phenotype variance one. Supply exactly one
  of `v` and `z`; variants must have the same order and effect-allele
  orientation in the summary statistics and `R0`.

- R0:

  Symmetric positive-semidefinite J-by-J reference LD correlation matrix
  with unit diagonal. J must be at least two.

- N:

  GWAS sample size. Must exceed two when `z` is supplied.

- z:

  Optional numeric vector of marginal Wald statistics. As in
  [`susieR::susie_rss()`](https://rdrr.io/pkg/susieR/man/susie_rss.html)
  with known sample size, the working statistic is
  `z / sqrt(z^2 + N - 2)` and the effective sample size is `N - 1`. The
  `v` interface uses the supplied `N` directly.

- L:

  Vector of distinct candidate component counts in `1:(J - 1)`. Defaults
  to `1:min(5, J - 1)`. Candidates are evaluated in increasing order.

- lambda_min, lambda_max:

  Search bounds satisfying `0 <= lambda_min <= lambda_max <= 1`. Equal
  bounds fix lambda. A singular reference requires positive shrinkage.
  Ignored when `lambda_fixed` is set.

- lambda_init:

  Initial shrinkage within the search bounds, or `NULL` for an
  automatically chosen start. Ignored when `lambda_fixed` is set.

- rss_ridge:

  Fixed reference shrinkage for RSS fitting and the active likelihood,
  default `1e-4`. It is separate from the estimated lambda.

- scaled_prior_variance:

  Initial nonnegative RSS prior variance relative to the working
  phenotype variance, as interpreted by `susieR`.

- estimate_prior_variance:

  Whether to update effect prior variances.

- prior_weights:

  Nonnegative variant weights, normalized internally; `NULL` uses
  uniform weights. Weights are passed to `susieR`.

- max_iter, tol:

  RSS iteration limit (default 100) and absolute ELBO tolerance.

- selection_tolerance:

  Choose the smallest candidate L whose PIW score is within this
  nonnegative distance of the maximum. Default `1e-3`.

- coverage:

  Requested credible-set posterior probability, strictly between zero
  and one. Defaults to 0.95.

- min_abs_corr:

  Minimum absolute pairwise correlation within each reported credible
  set, between zero and one. Defaults to 0.5.

- optimizer_starts:

  Number of initial points for the bounded searches.

- optimizer_control:

  Named list of numerical optimizer controls.

- keep_fits:

  Whether to retain all candidate RSS fits under `piw$fits`.

- verbose:

  Whether to print iteration or candidate diagnostics.

- lambda_fixed, eta0_fixed:

  `NULL` estimates the corresponding parameter; a scalar fixes it
  exactly, overriding its search bounds and initialization. Fixed lambda
  is in `[0, 1]`; fixed eta0 is positive or `Inf`.

- purity_matrix:

  Reference for exact purity filtering: `"R0"` (default), `"Rbar"`, or
  `"Rrss"`. Rrss includes the fixed RSS ridge. Rhat is an IW surrogate
  and is not available for PIW.

- eta0_min:

  Positive finite lower bound for concentration estimated by
  `parameter_method = "joint_t"`, default `1e-6`. Its upper boundary is
  `Inf`. Ignored for `"normal"` and when `eta0_fixed` is supplied. The
  normal profile has no imposed positive lower bound; fixed values may
  lie below this bound.

- parameter_method:

  Mismatch parameter estimation method: `"normal"` (default) profiles
  eta0 analytically and optimizes lambda under the normal working
  likelihood; `"joint_t"` jointly optimizes the inactive Student-t
  likelihood. Both methods use the Student-t likelihood for final
  scoring.

- selection:

  Candidate eligibility: `"converged"` (default) selects only RSS fits
  with `rss_converged = TRUE`; `"all"` also allows their final
  nonconverged iterates. Parameter convergence does not filter
  candidates.

## Value

A `susie_piw` fit, also inheriting from `susie_aiw` for compatibility.

## See also

[`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md)
