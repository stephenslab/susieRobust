# Fine-map with the collapsed-R SuSiE-IW approximation

Fit a sum of single effects while accounting for uncertainty in
reference LD through an inverse-Wishart model. Coordinate ascent
alternates effect updates and continuous estimation of the free mismatch
parameters.

## Usage

``` r
susie_iw(
  v = NULL,
  R0,
  N,
  z = NULL,
  L = min(10L, ncol(R0) - 1L),
  lambda_min = 1e-05,
  lambda_max = 0.2,
  lambda_init = NULL,
  eta0_init = c(100, 1000, 5000, 10000),
  eta0_bounds = c(1, 1e+08),
  scaled_prior_variance = 0.2,
  estimate_prior_variance = TRUE,
  prior_weights = NULL,
  coverage = 0.95,
  min_abs_corr = 0.5,
  ser_fallback = TRUE,
  partition_ser = FALSE,
  max_partition_sets = 3L,
  min_partition_probability = 0.1,
  max_iter = 200L,
  tol = 0.0001,
  optimizer_starts = 3L,
  optimizer_control = list(),
  verbose = FALSE,
  track_fit = FALSE,
  lambda_fixed = NULL,
  eta0_fixed = NULL,
  purity_matrix = "R0",
  return_R = FALSE,
  R0_eigen = NULL,
  check_R0_eigen = FALSE,
  non_unit_diag_R = FALSE
)
```

## Arguments

- v:

  Numeric vector of marginal associations. This should be
  `v = drop(t(X) %*% y)/N`, where `X` and `y` are the centered and
  rescaled versions of the X, y inputs to
  [`susieR::susie()`](https://rdrr.io/pkg/susieR/man/susie.html),
  `X = scale(X,center = TRUE,scale = TRUE)`,
  `y = scale(y,center = TRUE,scale = TRUE).` Supply exactly one of `v`
  and `z`; variants must have the same order and effect-allele
  orientation in the summary statistics and `R0`.

- R0:

  Symmetric positive-semidefinite J-by-J reference LD matrix. J must be
  at least two. The diagonal must be one by default.

- N:

  GWAS sample size. Must exceed two when `z` is supplied.

- z:

  Optional numeric vector of marginal Wald statistics. As in
  [`susieR::susie_rss()`](https://rdrr.io/pkg/susieR/man/susie_rss.html)
  with known sample size, the working statistic is
  `z / sqrt(z^2 + N - 2)` and the effective sample size is `N - 1`. The
  `v` interface uses the supplied `N` directly.

- L:

  Number of fitted components; one integer in `1:(J - 1)`. Defaults to
  `min(10, J - 1)`. This is not the reported credible-set count.

- lambda_min, lambda_max:

  Search bounds satisfying `0 <= lambda_min <= lambda_max <= 1`. Equal
  bounds fix lambda. A singular reference requires positive shrinkage.
  Ignored when `lambda_fixed` is set.

- lambda_init:

  Initial shrinkage within the search bounds, or `NULL` for an
  automatically chosen start. Ignored when `lambda_fixed` is set.

- eta0_init:

  Positive finite initial concentration or vector of independent starts,
  defaulting to `c(100, 1000, 5000, 10000)`. A scalar runs one fit.
  Starts are clipped to `eta0_bounds`. Ignored when `eta0_fixed` is set.

- eta0_bounds:

  Two increasing positive finite bounds for estimating eta0. Ignored
  when `eta0_fixed` is set.

- scaled_prior_variance:

  Initial effect variance, positive and either scalar or length L. The
  phenotype variance is one.

- estimate_prior_variance:

  Whether to update effect prior variances.

- prior_weights:

  Positive variant prior weights, normalized internally; `NULL` uses
  uniform weights.

- coverage:

  Requested credible-set posterior probability, strictly between zero
  and one. Defaults to 0.95.

- min_abs_corr:

  Minimum absolute pairwise correlation within each reported credible
  set, between zero and one. Defaults to 0.5.

- ser_fallback:

  If `TRUE`, replace the reported posterior with a single-effect RSS fit
  when the core fit has at most one pure credible set. The core
  posterior remains available in `raw_fit`, `raw_alpha`, and `raw_pip`.

- partition_ser:

  Experimental option to partition an impure fallback set into separated
  pure groups. Defaults to `FALSE`. Individual child groups need not
  have the requested `coverage`; inspect `sets$coverage`.

- max_partition_sets:

  Maximum number of groups for optional partitioning.

- min_partition_probability:

  Minimum SER posterior mass per group.

- max_iter, tol:

  CAVI iteration limit and relative ELBO tolerance, defaulting to 200
  per initialization and 1e-4, respectively.

- optimizer_starts:

  Number of initial points for the bounded searches.

- optimizer_control:

  Named list of numerical optimizer controls.

- verbose:

  Whether to print iteration or candidate diagnostics.

- track_fit:

  Whether to retain the full iteration trace in the core fit and public
  `iw$optimization_trace` field, and every initialization's trace in
  `diagnostics$multistart$traces`.

- lambda_fixed, eta0_fixed:

  `NULL` estimates the corresponding parameter; a scalar fixes it
  exactly, overriding its search bounds and initialization. Fixed lambda
  is in `[0, 1]`; fixed eta0 must be positive and finite.

- purity_matrix:

  Reference for purity: `"R0"` (default), `"Rbar"`, or `"Rhat"`. Rbar is
  `(1 - lambda) * R0 + lambda * I`; Rhat is the correlation-normalized
  fitted IW surrogate.

- return_R:

  Whether to retain LD matrices in the result (default FALSE). If TRUE,
  `raw_fit` includes `R0`, `Rbar`, and unnormalized `Rhat`. Dense fitted
  matrices are constructed only for the selected fit when TRUE. If
  FALSE, updates use structured products and purity checks use only
  requested set blocks; LD matrices and their reporting aliases are
  omitted. PIPs, credible sets, and their purity summaries are still
  retained.

- R0_eigen:

  Optional full eigendecomposition of `R0`, as returned by
  `eigen(R0, symmetric = TRUE)`, with `values` of length J and a J-by-J
  `vectors` matrix. Include zero eigenvalues and their eigenvectors; a
  truncated decomposition is not supported. It must correspond to the
  same (symmetrized) `R0`, SNP order, and allele orientation. `R0` is
  still required. `NULL` computes the decomposition once per call and
  shares it across starts. A supplied decomposition can be reused across
  different association vectors; the projection of the current working
  `v` is recomputed on every call.

- check_R0_eigen:

  Whether to run three deterministic matrix-vector consistency probes on
  a supplied decomposition (default FALSE). These O(J^2) checks detect
  many mismatches but do not establish full consistency. Dimensions,
  finite real entries, and eigenvalue tolerances are always checked.
  Tiny negative eigenvalues are clipped to zero; materially negative
  values are rejected. The caller remains responsible for supplying the
  correct decomposition. Ignored when `R0_eigen = NULL`.

- non_unit_diag_R:

  Set to `TRUE` to allow any strictly positive diagonal in `R0`, for
  example after nonlinear shrinkage. The fit uses the supplied scale and
  shrinks toward the identity. Supply an estimate on the scale of the
  standardized summary statistics. Purity uses correlations.

## Value

An object of classes `susie_iw` and `susie`, containing:

- `alpha`, `mu`, `mu2`, `V`, and `pip`: final reported posterior.

- `lbf`: natural log Bayes factor for each single effect at its last
  update, in the row order of `alpha`. After SER fallback this contains
  one value. `raw_fit$lbf` always contains all `L` IW values.

- `sets`: credible sets with purity, component indices, and coverage.

- `reported_L`: number of final credible sets, possibly zero.

- `eta0`, `selected_lambda`: fitted or fixed mismatch parameters.

- `lambda_estimated`, `eta0_estimated`: parameter estimation flags.

- `selected_Rbar`, `purity_matrix`, and `purity_R`: fitted reference and
  the selected purity rule and correlation matrix. Matrix fields are
  only retained when `return_R = TRUE`.

- `raw_fit`, `raw_alpha`, `raw_pip`, `raw_sets`, `postprocess`: core
  results and any fallback processing. When `return_R = TRUE`,
  `raw_fit$Rhat` stores the unnormalized surrogate
  `inverse_omega_mean * (eta0 * Rbar + N * tcrossprod(v))`, alongside
  `raw_fit$R0` and `raw_fit$Rbar`. Use `cov2cor(raw_fit$Rhat)` for
  correlation-based plotting. Storing Rhat adds approximately `8 * J^2`
  bytes for J variants.

- `converged`, `diagnostics`: aggregate status and separate posterior,
  optimizer, parameter, fallback, purity, and initialization
  diagnostics. `diagnostics$multistart` includes the candidate history,
  selected start, selection pool, total IW iterations, runtime, and
  (with `track_fit = TRUE`) a trace for every initialization. History
  records requested and bounded initial eta0, final eta0/lambda, ELBO,
  iterations, runtime, convergence, eligibility, errors, warnings, and
  selection. Other posterior fields and traces describe the selected
  core or its reported SER fallback.

- `diagnostics$timing`: wall-clock seconds measured within this call.
  `total_seconds` covers input processing, all starts, selection, purity
  checks, SER fallback, and optional returned matrices.
  `eigendecomposition_seconds` measures only the internal
  [`eigen()`](https://rdrr.io/r/base/eigen.html) call; it is zero when
  the decomposition is supplied. `projection_seconds` measures the
  projection of the working `v` onto the eigenvectors.
  `without_eigendecomposition_seconds` is total minus eigendecomposition
  time; validation, projection, and reporting remain included.
  `eigendecomposition_source` is `"computed"` or `"supplied"`. Very
  short phases may measure zero at the clock's resolution.

- `iw`: input convention, effective sample size, and optional trace.

## Details

Every credible set, including a sole fallback set, is checked using all
its variants. Changing the purity reference affects reporting and can
also change whether SER fallback is triggered. With
`ser_fallback = FALSE`, it does not change the fitted posterior.

The free parameters maximize the q(omega)-profiled ELBO using bounded
L-BFGS-B searches in log coordinates. Estimated eta0 has the finite
bounds in `eta0_bounds`. For the infinite-concentration limit, fit
SuSiE-RSS directly with the desired regularized reference;
`eta0_fixed = Inf` is not supported by this function.

With multiple initializations, all starts run independently from the
supplied effect priors and lambda initialization. Select the largest
finite core ELBO among fits passing both posterior convergence and
parameter stationarity. Exact ties select the first supplied start. If
no fit converges, warn and select the largest finite ELBO across all
returned fits, retaining `converged = FALSE`. Candidate errors are
recorded and excluded; if none has a finite ELBO, the function errors.
Invalid shared inputs fail immediately. The reference eigendecomposition
and projected summary statistics are shared across starts within a call.
Candidate runtimes exclude this shared setup;
`diagnostics$multistart$spectrum_elapsed_seconds` records its cost, and
`diagnostics$multistart$elapsed_seconds` includes setup plus all core
runtimes. These legacy fields do not measure the complete public call:
spectrum setup includes projection, and multistart time excludes final
reporting. Use `diagnostics$timing` for end-to-end runtime with and
without eigendecomposition. For both measurements from one run, leave
`R0_eigen = NULL`. For reuse, compute the decomposition before calling
`susie_iw()` and pass the resulting object; its external computation
time is not recorded by the function. Passing an unevaluated
`eigen(...)` expression as the argument evaluates it during the call and
does not provide an eigendecomposition-free timing measurement. A scalar
initialization or fixed eta0 runs once and returns the usual fit with
its convergence flag. Credible-set reporting and optional SER fallback
occur only after selection, so fallback does not determine the winning
start.

`converged` requires the relative ELBO criterion, final feasible
parameter stationarity, and convergence of any SER fallback. A
successful fallback does not conceal a failed core fit. Convergence does
not certify a global variational optimum. Inspect `diagnostics` before
interpreting a fit.

## See also

[`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md),
[`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md),
[`summarize_fit()`](https://stephenslab.github.io/susieRobust/reference/summarize_fit.md),
[`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)

## Examples

``` r
R0 <- toeplitz(0.7^(0:11))
v <- 0.15 * R0[, 3] - 0.10 * R0[, 10]
fit <- susie_iw(v = v, R0 = R0, N = 2000, L = 3,
                   lambda_fixed = 0.001, eta0_fixed = 200)
summary(fit)
#>                   method lambda eta0 model_L reported_L converged purity_matrix
#> 1 SuSiE-IW (collapsed-R)  0.001  200       3          2      TRUE            R0
#>   fallback partitioned_SER
#> 1    FALSE           FALSE
credible_sets(fit)
#> [[1]]
#> [1] 3
#> 
#> [[2]]
#> [1] 10 11
#> 
fit$diagnostics$parameters
#>   parameter value estimated status
#> 1    lambda 1e-03     FALSE  fixed
#> 2      eta0 2e+02     FALSE  fixed
```
