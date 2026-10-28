# Fine-map with RSS-guided SuSiE-PIW

Fit RSS once per candidate component count, aggregate repeated active
locations, and estimate mismatch parameters using a normal profile by
default, or joint Student-t optimization. Both methods compare candidate
scores using the inactive PIW Student-t likelihood at the fitted
parameters.

## Usage

``` r
susie_piw(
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

An object of classes `susie_piw` and `susie`, containing:

- `alpha`, `mu`, `mu2`, `V`, and `pip`: the selected RSS posterior.

- `sets`, `reported_L`: final credible sets and their count after purity
  filtering. The count can be zero.

- `selected_L`: selected candidate component count, before filtering.

- `eta0`, `selected_lambda`: selected estimated or fixed parameter
  values.

- `lambda_estimated`, `eta0_estimated`: parameter estimation flags.

- `selected_gamma`, `selected_active_L`: unique positive-variance active
  variants and their count.

- `selected_component_gamma`: ordered modes of all selected RSS
  components.

- `parameter_method`: `"normal"` or `"joint_t"`.

- `eta0_min`: joint concentration lower bound, or `NA` when unused.

- `selected_Rbar`, `R_rss`, `purity_matrix`, `purity_R`: reference
  matrices.

- `scores`: one row per candidate, including active and inactive
  likelihoods, KL, total score, parameters, and convergence diagnostics.

- `piw`: candidate fits, optimizer attempts, and `rss_fit_count`. The
  `aiw` field is retained as a compatibility alias.

- `selection`: the candidate eligibility rule. `scores$eligible` records
  which candidates were allowed to compete.

- `converged`: RSS and parameter convergence of the selected candidate.

- `diagnostics`: selected and all-candidate convergence, candidate
  failure lists, and posterior, optimizer, parameter, fallback, and
  purity details.

- `input`, `supplied_N`, `effective_N`: summary-statistic convention.

## Details

The dominant ordered configuration consists of the componentwise modes.
Exactly zero prior variances are excluded from the active support; small
positive variances are retained. Conditional posterior means and
variances are summed at repeated locations. The active expectation uses
these sums, while the KL penalty retains the full original RSS
variational distribution.

Full and unique-active-block spectra are cached before optimization.
With `parameter_method = "normal"`, eta0 is maximized analytically at
each lambda and a bounded one-dimensional search maximizes the normal
profile. The resulting parameters are then plugged into the inactive t
density. Eta0 can be `Inf` at the sampling-variance floor. If the active
quadratic is zero (including an empty active set), the normal likelihood
does not identify eta0; `Inf` is used by convention and `eta0_status` is
`"unidentifiable"`.

With `parameter_method = "joint_t"`, the free parameters maximize the
inactive Student-t likelihood using analytic derivatives, multiple
bounded searches, and explicit searches on the lambda endpoints, eta0
lower boundary, and eta0 = Inf boundary. The infinite boundary uses its
normal limit and a stable inverse-eta expansion for derivatives. The
normal profile initializes this joint search. Empty active sets have an
inactive J-dimensional t likelihood; eta0 remains estimable under this
likelihood.

The selection score is `active_loglik + inactive_loglik - KL`. Neither
parameter estimation method refits the frozen RSS posterior or certifies
a global optimum. The dominant-configuration approximation is not itself
guaranteed to be a variational lower bound.

RSS nonconvergence produces a warning; the final iterate is retained and
scored for diagnostics. By default only RSS-converged candidates
compete. Set `selection = "all"` to reproduce the previous all-fit
selection rule. The score tolerance is applied within the eligible pool.
If no candidate is eligible, an error asks you to increase `max_iter`,
include `L = 1`, or explicitly choose `"all"`. For `L = 1`, the
single-effect posterior is exact conditional on the upstream fitted
prior variance and fixed residual variance. PIW validates finite
posterior output, normalized nonnegative probabilities, and the
closed-form conditional means and second moments, then marks RSS
convergence as true even when `max_iter = 1`. Invalid output raises an
error. This certifies the conditional posterior, not global
prior-variance optimality. The original flag remains in
`rss_converged_upstream`; the reason is
`rss_convergence_reason = "single_effect_exact"` and
`ser_posterior_verified = TRUE`. Parameter convergence is still checked
separately. These fields are stored in `scores`, candidate fits, and the
posterior diagnostics table. No candidate is retried with a different
ridge. Invalid fits or non-finite scores still raise errors. The small
ridge does not guarantee convergence.

`converged` and `diagnostics$converged` require RSS and parameter
convergence of the selected candidate only. An unconverged winner is
returned with `converged = FALSE` and a warning.
`diagnostics$all_candidates_converged` separately checks every
candidate; `diagnostics$selection` lists the selected L, eligibility
rule, eligible/excluded L values, and all nonconverged RSS and parameter
candidates. The posterior and optimizer diagnostic blocks each contain
selected-candidate convergence, an `all_candidates_converged` flag, and
a full candidate table. `scores` includes `rss_converged`,
`rss_iterations`, and `rss_last_elbo_change` (NA when fewer than two
ELBO values are available). Full candidate objects, including
unconverged posteriors and ELBO traces, are retained under `piw$fits`
when `keep_fits = TRUE`.

Parameter stationarity failure also produces a warning. Checks refer to
the selected estimation criterion: normal profile stationarity with an
analytic eta0 update, or joint t stationarity. An unidentified eta0
under the normal model is recorded separately and is not itself
nonconvergence. Selection compares finite-iteration scores; an
incompletely optimized competitor's score can change with a larger
iteration budget even when the selected candidate converges. Every final
set undergoes exact purity filtering; there is no SER fallback for PIW.

## See also

[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md),
[`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md),
[`summarize_fit()`](https://stephenslab.github.io/susieRobust/reference/summarize_fit.md),
[`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)

## Examples

``` r
R0 <- toeplitz(0.7^(0:11))
v <- 0.15 * R0[, 3] - 0.10 * R0[, 10]
fit <- susie_piw(v = v, R0 = R0, N = 2000, L = 1:3,
                   lambda_fixed = 0.001, eta0_fixed = 200)
summary(fit)
#>      method lambda eta0 model_L reported_L converged purity_matrix fallback
#> 1 SuSiE-PIW  0.001  200       2          2      TRUE            R0    FALSE
#>   partitioned_SER
#> 1           FALSE
credible_sets(fit)
#> [[1]]
#> [1] 3
#> 
#> [[2]]
#> [1] 10
#> 
fit$diagnostics$parameters
#>   parameter value estimated status
#> 1    lambda 1e-03     FALSE  fixed
#> 2      eta0 2e+02     FALSE  fixed
```
