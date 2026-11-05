# Convergence and diagnostics

This guide covers purity filtering, parameter options, convergence
checks, and interpretation of SuSiE-IW and SuSiE-PIW results. For
simulation and an end-to-end fitting example, see [Getting
started](https://stephenslab.github.io/susieRobust/articles/getting-started.md).

## Inputs and scaling

Supply a reference correlation matrix `R0`, the GWAS sample size `N`,
and exactly one of `v` or `z`. The summary statistics and LD matrix must
have the same variant order and effect-allele orientation. The package
does not align variants or harmonize alleles automatically.

With `v`, the input is \\X^\top y/N\\ for standardized genotypes and
phenotype variance one; the supplied `N` is used directly. With marginal
Wald z-scores, the package uses \\ v_j=\frac{z_j}{\sqrt{z_j^2+N-2}} \\
and effective sample size `N - 1`. Supply the original GWAS sample size
to `N`; the conversion is performed internally. Both methods use a
working residual variance of one. `N` is not the LD reference-panel
sample size.

`R0` must be finite, symmetric, positive semidefinite, and have unit
diagonal. A singular reference requires positive regularization for
matrices that are inverted during fitting.

## A small reproducible example

Each vignette runs independently. This example uses matched Toeplitz LD
and Gaussian summary statistics; it is intended to demonstrate the
diagnostic fields rather than compare method performance.

``` r

library(susieRobust)
set.seed(17)
N <- 10000
J <- 40
R0 <- toeplitz(0.7^(0:(J - 1)))
v <- 0.10 * R0[, 10] - 0.07 * R0[, 30] +
  drop(t(chol(R0)) %*% rnorm(J)) / sqrt(N)

iw <- susie_iw(v = v, R0 = R0, N = N, L = 3,
               max_iter = 500, track_fit = TRUE)
piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:3,
                 max_iter = 500, keep_fits = TRUE)
```

IW defaults to independent starts `c(100, 1000, 5000, 10000)` and
relative ELBO tolerance `1e-4`. The iteration ceiling applies to each
start. It selects the highest-ELBO converged core before reporting or
SER fallback. If none converges, it warns and returns the highest-ELBO
finite fit with `converged = FALSE`. A scalar `eta0_init` runs once.
Inspect the candidate history and, with `track_fit = TRUE`, each
initialization’s trajectory:

``` r

iw$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0 lambda     elbo
#> 1              1            100          100   99499657  1e-05 130.4363
#> 2              2           1000         1000   99316186  1e-05 130.4373
#> 3              3           5000         5000   99856689  1e-05 130.4374
#> 4              4          10000        10000   99310986  1e-05 130.4375
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1         10           3.117      TRUE                TRUE                TRUE
#> 2          4           2.355      TRUE                TRUE                TRUE
#> 3          3           1.819      TRUE                TRUE                TRUE
#> 4          3           1.979      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE    FALSE               
#> 2     TRUE    FALSE               
#> 3     TRUE    FALSE               
#> 4     TRUE     TRUE
```

## Choose the matrix for purity filtering

Both methods default to `purity_matrix = "R0"`. The alternatives are:

| Choice | SuSiE-IW | SuSiE-PIW | Matrix used for purity |
|----|----|----|----|
| `"R0"` | Yes | Yes | Original reference LD |
| `"Rbar"` | Yes | Yes | `(1 - lambda) * R0 + lambda * I` at the fitted lambda |
| `"Rhat"` | Yes | No | IW surrogate, normalized to a correlation matrix |
| `"Rrss"` | No | Yes | Fixed regularized reference used to fit RSS candidates |

Choose the matrix when fitting, for example:

``` r

iw_Rhat <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  purity_matrix = "Rhat", max_iter = 500
)
piw_Rbar <- susie_piw(
  v = v, R0 = R0, N = N, L = 1:3,
  purity_matrix = "Rbar", max_iter = 500
)
```

The defaults are 95% credible sets and a minimum absolute within-set
correlation of 0.5, controlled by `coverage` and `min_abs_corr`. Every
set is checked using all its variants, including when there is only one
set. Singletons have purity one. The actual matrix is stored in
`fit$purity_R`.

For PIW, the choice affects credible-set reporting while preserving the
selected posterior and PIPs. For IW, it also controls whether
single-effect fallback is triggered, so changing the matrix can change
the reported PIPs. With `ser_fallback = FALSE`, IW retains the core
posterior for all purity choices. Details of fallback are given below.

`credible_sets(fit)` returns the stored final sets. Passing `R` to
[`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)
changes the displayed purity values; it does not recompute or filter the
sets.

## Distinguish component counts from reported credible sets

| Quantity | Meaning |
|----|----|
| IW input `L` | Number of fitted single-effect components |
| PIW input `L` | Candidate component counts to compare, such as `1:5` |
| PIW `selected_L` | Candidate selected by approximate evidence |
| `reported_L` | Number of final credible sets after purity filtering |
| PIW `selected_active_L` | Number of distinct positive-variance active locations in the selected approximation |

Use **`reported_L`** when reporting credible-set counts. It can be
smaller than the fitted component count, including zero. A successful
fit reporting zero sets is different from a failed fit.

``` r

summary(piw)[, c("reported_L", "eta0", "lambda", "converged")]
#>   reported_L eta0 lambda converged
#> 1          2  Inf  1e-05      TRUE
credible_sets(piw)
#> [[1]]
#> [1] 10
#> 
#> [[2]]
#> [1] 30
piw$sets$purity
#>    min.abs.corr mean.abs.corr median.abs.corr
#> L1            1             1               1
#> L2            1             1               1
```

## Start with the aggregate status

``` r

knitr::kable(data.frame(
  method = c("SuSiE-IW", "SuSiE-PIW"),
  converged = c(iw$converged, piw$converged),
  reported_L = c(iw$reported_L, piw$reported_L)
))
```

| method    | converged | reported_L |
|:----------|:----------|-----------:|
| SuSiE-IW  | TRUE      |          2 |
| SuSiE-PIW | TRUE      |          2 |

For IW, `converged` combines the core posterior stopping rule, final
parameter stationarity, and convergence of any single-effect fallback.
For PIW, it requires RSS and parameter convergence of the **selected
candidate**. `piw$diagnostics$all_candidates_converged` separately
checks every candidate, including those not selected. In PIW’s posterior
and optimizer blocks, `converged` describes the selected candidate and
`all_candidates_converged` summarizes all candidates. These checks do
not certify a global optimum.

| Diagnostic | What it describes |
|----|----|
| `fit$diagnostics$posterior` | Posterior iterations and stopping criterion |
| `fit$diagnostics$optimizer` | Mismatch parameter optimization |
| `fit$diagnostics$parameters` | Parameter estimates, estimation flags, and statuses |
| `fit$diagnostics$fallback` | Whether IW used its single-effect fallback |
| `fit$diagnostics$purity` | Purity rule and final credible-set count |

## Inspect IW’s ELBO

Use `iw$raw_fit$elbo` for the core IW trace. This remains the IW ELBO
even when a fallback supplies the reported posterior.

``` r

elbo <- iw$raw_fit$elbo
plot(seq_along(elbo), elbo, type = "b", pch = 16,
     xlab = "Iteration", ylab = "Core IW ELBO")
```

![](convergence-diagnostics_files/figure-html/iw-elbo-1.png)

``` r

iw$diagnostics$posterior
#> $converged
#> [1] TRUE
#> 
#> $criterion
#> [1] "relative_elbo"
#> 
#> $iterations
#> [1] 3
#> 
#> $max_iter
#> [1] 500
#> 
#> $tolerance
#> [1] 1e-04
#> 
#> $relative_change
#> [1] 1.103541e-05
#> 
#> $elbo_decreases
#> [1] 0
```

The posterior stops when the absolute ELBO change, divided by one plus
the absolute previous ELBO, falls below `tol`. A flat trace is only one
part of the aggregate check. The posterior diagnostics also count ELBO
decreases larger than the numerical reporting threshold.

With `track_fit = TRUE`, inspect parameter estimates and optimizer
status alongside the ELBO:

``` r

head(iw$iw$optimization_trace[, c(
  "iteration", "elbo", "eta0", "lambda", "optimizer_converged"
)])
#>   iteration     elbo     eta0 lambda optimizer_converged
#> 1         1 130.1894 99303981  1e-05                TRUE
#> 2         2 130.4360 99263164  1e-05                TRUE
#> 3         3 130.4375 99310986  1e-05                TRUE
iw$diagnostics$optimizer[c("converged", "status", "stationarity_error",
                           "stationarity_tolerance")]
#> $converged
#> [1] TRUE
#> 
#> $status
#> [1] "converged"
#> 
#> $stationarity_error
#> [1] 0.0003541447
#> 
#> $stationarity_tolerance
#> [1] 0.003640995
```

## Inspect every PIW candidate

PIW’s approximate evidence score compares candidates; it is not an
iteration trace or a guaranteed variational lower bound. Check the RSS
and parameter flags separately for each candidate:

``` r

knitr::kable(piw$scores[, c(
  "L", "objective", "rss_iterations", "rss_converged", "parameter_converged"
)], digits = 4)
```

|   L | objective | rss_iterations | rss_converged | parameter_converged |
|----:|----------:|---------------:|:--------------|:--------------------|
|   1 |  118.6256 |              2 | TRUE          | TRUE                |
|   2 |  128.3647 |              2 | TRUE          | TRUE                |
|   3 |  131.1132 |              4 | TRUE          | TRUE                |

When `keep_fits = TRUE`, the underlying RSS fits are stored under
character names such as `"1"`, `"2"`, and `"3"`. For example, plot the
selected candidate’s **RSS ELBO**:

``` r

candidate <- piw$piw$fits[[as.character(piw$selected_L)]]
plot(seq_along(candidate$elbo), candidate$elbo, type = "b", pch = 16,
     xlab = "Iteration", ylab = "RSS ELBO",
     main = paste("PIW candidate: L =", piw$selected_L))
```

![](convergence-diagnostics_files/figure-html/piw-rss-elbo-1.png)

PIW selects the smallest candidate within `selection_tolerance` of the
maximum eligible score (default `1e-3`). Thus a numerical tie need not
select the literal maximizer. If the selected candidate is the largest
count tried, consider whether the candidate range is broad enough for
the locus.

Repeated component modes are aggregated when constructing the PIW active
block. Exactly zero prior variances are excluded from that block; small
positive variances remain. `selected_gamma` contains the distinct active
locations, while `selected_component_gamma` retains all component modes.
This bookkeeping preserves the full RSS KL penalty and does not prune
the selected RSS posterior.

## Fix or estimate mismatch parameters

`lambda_fixed = NULL` and `eta0_fixed = NULL` request estimation. Set
either argument to a scalar to fix that parameter, or supply both to fix
both:

``` r

fixed_lambda <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  lambda_fixed = 0.001, max_iter = 500
)
fixed_eta <- susie_piw(
  v = v, R0 = R0, N = N, L = 1:3,
  eta0_fixed = 200, max_iter = 500
)
fixed_both <- susie_piw(
  v = v, R0 = R0, N = N, L = 1:3,
  lambda_fixed = 0.001, eta0_fixed = 200, max_iter = 500
)
fixed_both$diagnostics$parameters
#>   parameter value estimated status
#> 1    lambda 1e-03     FALSE  fixed
#> 2      eta0 2e+02     FALSE  fixed
```

Fixed values override initialization and estimation bounds. Lambda can
be fixed in `[0, 1]`, subject to positive definiteness of the required
matrices. For estimation, `lambda_min` and `lambda_max` default to
`1e-5` and `0.2`; equal bounds also fix lambda.

IW requires positive finite eta0 and estimates it within `eta0_bounds`,
default `c(1, 1e8)`. To fit the infinite-concentration IW limit, use
ordinary SuSiE-RSS with the desired regularized reference. PIW accepts
`eta0_fixed = Inf`.

### PIW parameter estimation methods

The default `parameter_method = "normal"` profiles eta0 analytically and
optimizes lambda using a normal working likelihood. It then evaluates
the inactive **Student-t likelihood at those parameter estimates** for
the final candidate score.

Use `parameter_method = "joint_t"` to jointly optimize the inactive
Student-t likelihood instead:

``` r

piw_joint <- susie_piw(
  v = v, R0 = R0, N = N, L = 1:3,
  parameter_method = "joint_t", max_iter = 500
)
piw_joint$parameter_method
#> [1] "joint_t"
```

Both methods preserve the frozen RSS candidate posterior, active
likelihood term, and full KL penalty. Both respect fixed parameters and
lambda bounds. `eta0_min` (default `1e-6`) bounds free concentration
under `"joint_t"` only; that search includes the `Inf` boundary
explicitly. The normal profile has no imposed positive lower bound.

### RSS ridge versus estimated shrinkage

PIW uses `rss_ridge = 1e-4` for all RSS candidate fits and the active
likelihood. The estimated lambda regularizes the inactive reference in
the PIW score. These are separate parameters with different roles;
estimating lambda does not refit the RSS candidates.

## Interpret boundary and fixed parameter estimates

``` r

iw$diagnostics$parameters
#>   parameter        value estimated   status
#> 1    lambda 1.000000e-05      TRUE    lower
#> 2      eta0 9.931099e+07      TRUE interior
knitr::kable(piw$scores[, c(
  "L", "lambda", "lambda_boundary", "eta0", "eta0_status", "eta0_identifiable"
)], digits = 6)
```

|   L | lambda | lambda_boundary |      eta0 | eta0_status    | eta0_identifiable |
|----:|-------:|:----------------|----------:|:---------------|:------------------|
|   1 |  1e-05 | lower           |  100.8211 | estimated      | TRUE              |
|   2 |  1e-05 | lower           | 6639.3477 | estimated      | TRUE              |
|   3 |  1e-05 | lower           |       Inf | sampling_floor | TRUE              |

An estimate at an allowed boundary can be a converged constrained
solution. A parameter supplied through `lambda_fixed` or `eta0_fixed` is
recorded as fixed. Neither condition is itself an optimization failure.

Under PIW’s default normal profile, `eta0 = Inf` can arise at the
sampling-variance floor. It is also used by convention when the active
quadratic is zero and eta0 is unidentified. Use `eta0_status` and
`eta0_identifiable` to distinguish these cases. IW estimates eta0 within
finite bounds; an estimate at its upper bound is recorded as a boundary
solution rather than infinity.

## Interpret the reported posterior and IW fallback

``` r

iw$diagnostics$fallback
#> $used
#> [1] FALSE
#> 
#> $converged
#> [1] NA
#> 
#> $status
#> [1] "not_used"
#> 
#> $iterations
#> [1] NA
piw$diagnostics$purity
#> $matrix
#> [1] "R0"
#> 
#> $coverage
#> [1] 0.95
#> 
#> $min_abs_corr
#> [1] 0.5
#> 
#> $exact
#> [1] TRUE
#> 
#> $reported_L
#> [1] 2
credible_sets(piw)
#> [[1]]
#> [1] 10
#> 
#> [[2]]
#> [1] 30
```

PIW retains the selected candidate’s PIPs when filtering its credible
sets. Extracting another candidate with `L = piw$reported_L` instead
gives a different fitted posterior, and that candidate needs its own
purity filtering. That alternative exists in `piw$piw$fits` only if it
was included in the candidate grid and `keep_fits = TRUE`. When
`reported_L = 0`, there is no zero-component candidate to extract.
Parameters for an alternative candidate come from its own row of
`piw$scores`.

IW defaults to `ser_fallback = TRUE`: it replaces its reported posterior
with a single-effect RSS fit when the core solution has at most one pure
set. The chosen purity matrix controls the trigger and the final
filtering. The core solution remains in `raw_fit`, `raw_alpha`, and
`raw_pip`. The aggregate convergence flag still checks the core fit even
when fallback succeeds.

Set `ser_fallback = FALSE` to report the core IW posterior directly. PIW
has no such replacement. Optional IW SER partitioning is experimental
and off by default; its child groups do not individually inherit the
parent’s requested coverage. Inspect their actual probabilities in
`sets$coverage`.

## Handle a fit that does not converge

A PIW RSS iteration-limit warning does not abort candidate selection.
PIW scores and retains the final iterate for diagnostics, but the
default `selection = "converged"` excludes it from selection. Set
`selection = "all"` to include it in the same comparison as converged
fits. The score tolerance is applied within this eligible pool;
`scores$eligible` records membership. Parameter convergence is reported
separately and does not filter eligibility. No candidate is given a
different ridge. If no RSS fit converges, the default rule errors;
increase `max_iter`, include `L = 1` (validated as an exact
single-effect posterior), or explicitly use `"all"`. Invalid fits and
non-finite scores remain errors.

``` r

result <- susie_piw(v = v, R0 = R0, N = N, L = 1:3, max_iter = 500)
result$scores[, c("L", "selected", "eligible", "objective", "rss_converged",
                  "rss_iterations", "rss_last_elbo_change", "parameter_converged")]
result$converged                          # Selected RSS and parameter convergence
result$diagnostics$all_candidates_converged
result$diagnostics$selection              # Selected L and nonconverged candidate lists
# With keep_fits = TRUE (the default), inspect an incomplete candidate's trace:
for (L in result$diagnostics$selection$rss_nonconverged_L) {
  print(tail(result$piw$fits[[as.character(L)]]$elbo))
}
```

An unconverged selected RSS fit or parameter search produces a warning
and `converged = FALSE`, but the selected posterior and final credible
sets are still returned. A converged winner can have incompletely
optimized competitors; those warnings and candidate flags remain visible
even with `keep_fits = FALSE`. The final ELBO change is NA if fewer than
two ELBO values are available.

Consider a larger `max_iter` for an incomplete fit, especially an
unconverged winner or close competitor. RSS ELBO and PIW score are
different quantities: a rising RSS ELBO does not imply a monotone PIW
score. A large current score gap is not a bound on a competitor’s
eventual score. For parameter stationarity failures, inspect
`diagnostics$optimizer` and the parameter statuses. Also check that
summary statistics and LD have consistent variant ordering and
effect-allele orientation. A small RSS ridge does not guarantee
convergence under LD mismatch.

## Local documentation and further help

GitHub installation does not build vignettes by default. To install the
tutorials for offline use:

``` r

remotes::install_github(
  "stephenslab/susieRobust",
  build_vignettes = TRUE,
  dependencies = TRUE
)
vignette("convergence-diagnostics", package = "susieRobust")
```

Building vignettes requires Pandoc; the suggested R packages include
`knitr` and `rmarkdown`. Runtime fitting requires `susieR` (\>= 0.14.2)
and standard R packages. The CRAN release of susieR is sufficient.
susieRobust itself requires no compiled code or Python runtime.

For complete argument definitions, use
[`?susie_iw`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
and
[`?susie_piw`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md).
The [development
guide](https://github.com/stephenslab/susieRobust/blob/main/DEVELOPMENT.md)
describes the algorithms, source organization, and local development
workflow. The [validation
records](https://github.com/stephenslab/susieRobust/tree/main/validation)
document numerical and compatibility checks.
