# Convergence and diagnostics

This guide covers purity filtering, parameter options, convergence
checks, and interpretation of SuSiE-IW results. For simulation and an
end-to-end fitting example, see [Getting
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
to `N`; the conversion is performed internally. IW uses a working
residual variance of one. `N` is not the LD reference-panel sample size.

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
iw100 <- susie_iw(v = v, R0 = R0, N = N, L = 3, eta0_init = 100,
                  max_iter = 500, track_fit = TRUE)
```

IW defaults to independent starts `c(100, 1000, 5000, 10000)` and
relative ELBO tolerance `1e-4`, with `max_iter = 200` per start. It
selects the highest-ELBO converged core before reporting or SER
fallback. If none converges, it warns and returns the highest-ELBO
finite fit with `converged = FALSE`. A scalar `eta0_init` runs once.
Inspect the candidate history and, with `track_fit = TRUE`, each
initialization’s trajectory:

``` r

iw$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0 lambda     elbo
#> 1              1            100          100   98850173  1e-05 130.4363
#> 2              2           1000         1000   99867971  1e-05 130.4373
#> 3              3           5000         5000   99860228  1e-05 130.4374
#> 4              4          10000        10000   99643126  1e-05 130.4375
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1         10           2.535      TRUE                TRUE                TRUE
#> 2          4           1.562      TRUE                TRUE                TRUE
#> 3          3           1.774      TRUE                TRUE                TRUE
#> 4          3           1.703      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE    FALSE               
#> 2     TRUE    FALSE               
#> 3     TRUE    FALSE               
#> 4     TRUE     TRUE
iw100$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0 lambda     elbo
#> 1              1            100          100   98850173  1e-05 130.4363
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1         10           2.324      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE     TRUE
```

## Reuse eigendecompositions and measure runtime

A normal call records both total runtime and runtime excluding only the
internal eigendecomposition:

``` r

iw$diagnostics$timing
#> $total_seconds
#> [1] 7.58
#> 
#> $eigendecomposition_seconds
#> [1] 0.001
#> 
#> $projection_seconds
#> [1] 0
#> 
#> $without_eigendecomposition_seconds
#> [1] 7.579
#> 
#> $eigendecomposition_source
#> [1] "computed"
```

`total_seconds` includes input processing, all initializations, credible
sets, any SER fallback, and optional returned matrices.
`without_eigendecomposition_seconds` subtracts only the internal
[`eigen()`](https://rdrr.io/r/base/eigen.html) time. Projection of the
current association vector and all validation stay included. Both
measurements come from the same run.

To reuse the same LD matrix across association replicates, supply its
full [`eigen()`](https://rdrr.io/r/base/eigen.html) result, including
zero eigenvalues and their eigenvectors:

``` r

eig <- eigen(R0, symmetric = TRUE)
iw_cached <- susie_iw(v = v, R0 = R0, N = N, L = 3,
                      max_iter = 500, R0_eigen = eig)
iw_cached$diagnostics$timing
#> $total_seconds
#> [1] 7.27
#> 
#> $eigendecomposition_seconds
#> [1] 0
#> 
#> $projection_seconds
#> [1] 0
#> 
#> $without_eigendecomposition_seconds
#> [1] 7.27
#> 
#> $eigendecomposition_source
#> [1] "supplied"
```

This recomputes the projection for the new `v` but skips
eigendecomposition. The recorded eigendecomposition time is zero, and
total time equals the time excluding eigendecomposition. Compute `eig`
outside the timed call; do not pass an inline `eigen(...)` expression
when benchmarking this path.

The eigenpairs must match `R0` and its SNP order. Basic validation
always runs; `check_R0_eigen = TRUE` adds inexpensive deterministic
consistency probes. These probes are not a full verification. Singular
LD is supported with positive shrinkage; only rounding-level negative
eigenvalues are clipped.

The older `diagnostics$multistart$spectrum_elapsed_seconds` includes
both spectral preparation and projection, and multistart time excludes
final reporting. Use the new `diagnostics$timing` fields for runtime
comparisons.

## Choose the matrix for purity filtering

IW defaults to `purity_matrix = "R0"`. The alternatives are:

| Choice   | Matrix used for purity                                |
|----------|-------------------------------------------------------|
| `"R0"`   | Original reference LD                                 |
| `"Rbar"` | `(1 - lambda) * R0 + lambda * I` at the fitted lambda |
| `"Rhat"` | IW surrogate, normalized to a correlation matrix      |

Choose the matrix when fitting, for example:

``` r

iw_Rhat <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  purity_matrix = "Rhat", max_iter = 500
)
iw_Rbar <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  purity_matrix = "Rbar", max_iter = 500
)
```

The defaults are 95% credible sets and a minimum absolute within-set
correlation of 0.5, controlled by `coverage` and `min_abs_corr`. Every
set is checked using all its variants, including when there is only one
set. Singletons have purity one. With `return_R = TRUE`, the matrix is
stored in `fit$purity_R`.

For IW, the choice also controls whether single-effect fallback is
triggered, so changing the matrix can change the reported PIPs. With
`ser_fallback = FALSE`, IW retains the core posterior for all purity
choices. Details of fallback are given below.

`credible_sets(fit)` returns the stored final sets. Passing `R` to
[`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)
changes the displayed purity values; it does not recompute or filter the
sets.

## Distinguish component counts from reported credible sets

| Quantity     | Meaning                                              |
|--------------|------------------------------------------------------|
| IW input `L` | Number of fitted single-effect components            |
| `reported_L` | Number of final credible sets after purity filtering |

Use **`reported_L`** when reporting credible-set counts. It can be
smaller than the fitted component count, including zero. A successful
fit reporting zero sets is different from a failed fit.

``` r

summary(iw)[, c("reported_L", "eta0", "lambda", "converged")]
#>   reported_L     eta0 lambda converged
#> 1          2 99643126  1e-05      TRUE
credible_sets(iw)
#> [[1]]
#> [1] 10
#> 
#> [[2]]
#> [1] 30
iw$sets$purity
#>    min.abs.corr mean.abs.corr median.abs.corr
#> L1            1             1               1
#> L2            1             1               1
```

## Start with the aggregate status

``` r

knitr::kable(data.frame(
  method = c("IW: default starts", "IW: eta0 init = 100"),
  converged = c(iw$converged, iw100$converged),
  reported_L = c(iw$reported_L, iw100$reported_L)
))
```

| method              | converged | reported_L |
|:--------------------|:----------|-----------:|
| IW: default starts  | TRUE      |          2 |
| IW: eta0 init = 100 | TRUE      |          2 |

For IW, `converged` combines the core posterior stopping rule, final
parameter stationarity, and convergence of any single-effect fallback.
The same checks apply to the single-start fit. These checks do not
certify a global optimum.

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
#> [1] 1.103591e-05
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
#> 1         1 130.1894 98755321  1e-05                TRUE
#> 2         2 130.4360 99857077  1e-05                TRUE
#> 3         3 130.4375 99643126  1e-05                TRUE
iw$diagnostics$optimizer[c("converged", "status", "stationarity_error",
                           "stationarity_tolerance")]
#> $converged
#> [1] TRUE
#> 
#> $status
#> [1] "converged"
#> 
#> $stationarity_error
#> [1] 0.0009501394
#> 
#> $stationarity_tolerance
#> [1] 0.003640995
```

## Fix or estimate mismatch parameters

`lambda_fixed = NULL` and `eta0_fixed = NULL` request estimation. Set
either argument to a scalar to fix that parameter, or supply both to fix
both:

``` r

fixed_lambda <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  lambda_fixed = 0.001, max_iter = 500
)
fixed_eta <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
  eta0_fixed = 200, max_iter = 500
)
fixed_both <- susie_iw(
  v = v, R0 = R0, N = N, L = 3,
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
ordinary SuSiE-RSS with the desired regularized reference.

## Interpret boundary and fixed parameter estimates

``` r

iw$diagnostics$parameters
#>   parameter        value estimated   status
#> 1    lambda 1.000000e-05      TRUE    lower
#> 2      eta0 9.964313e+07      TRUE interior
```

An estimate at an allowed boundary can be a converged constrained
solution. A parameter supplied through `lambda_fixed` or `eta0_fixed` is
recorded as fixed. Neither condition is itself an optimization failure.

IW estimates eta0 within finite bounds; an estimate at its upper bound
is recorded as a boundary solution rather than infinity.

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
iw$diagnostics$purity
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
credible_sets(iw)
#> [[1]]
#> [1] 10
#> 
#> [[2]]
#> [1] 30
```

IW defaults to `ser_fallback = TRUE`: it replaces its reported posterior
with a single-effect RSS fit when the core solution has at most one pure
set. The chosen purity matrix controls the trigger and the final
filtering. The core solution remains in `raw_fit`, `raw_alpha`, and
`raw_pip`. The aggregate convergence flag still checks the core fit even
when fallback succeeds.

Set `ser_fallback = FALSE` to report the core IW posterior directly.
Optional IW SER partitioning is experimental and off by default; its
child groups do not individually inherit the parent’s requested
coverage. Inspect their actual probabilities in `sets$coverage`.

## Handle a fit that does not converge

Inspect each initialization before increasing the iteration limit:

``` r

iw$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0 lambda     elbo
#> 1              1            100          100   98850173  1e-05 130.4363
#> 2              2           1000         1000   99867971  1e-05 130.4373
#> 3              3           5000         5000   99860228  1e-05 130.4374
#> 4              4          10000        10000   99643126  1e-05 130.4375
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1         10           2.535      TRUE                TRUE                TRUE
#> 2          4           1.562      TRUE                TRUE                TRUE
#> 3          3           1.774      TRUE                TRUE                TRUE
#> 4          3           1.703      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE    FALSE               
#> 2     TRUE    FALSE               
#> 3     TRUE    FALSE               
#> 4     TRUE     TRUE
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
#> [1] 1.103591e-05
#> 
#> $elbo_decreases
#> [1] 0
iw$diagnostics$optimizer
#> $converged
#> [1] TRUE
#> 
#> $status
#> [1] "converged"
#> 
#> $source
#> [1] "optimized"
#> 
#> $code
#> [1] 0
#> 
#> $stationarity_error
#> [1] 0.0009501394
#> 
#> $stationarity_tolerance
#> [1] 0.003640995
#> 
#> $attempts
#> $attempts[[1]]
#> $attempts[[1]]$par
#> [1]  18.41925 -11.51293
#> 
#> $attempts[[1]]$value
#> [1] 36.40995
#> 
#> $attempts[[1]]$counts
#> function gradient 
#>       21       21 
#> 
#> $attempts[[1]]$convergence
#> [1] 52
#> 
#> $attempts[[1]]$message
#> [1] "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"
#> 
#> 
#> $attempts[[2]]
#> $attempts[[2]]$par
#> [1]  18.41711 -11.51293
#> 
#> $attempts[[2]]$value
#> [1] 36.40995
#> 
#> $attempts[[2]]$counts
#> function gradient 
#>       48       48 
#> 
#> $attempts[[2]]$convergence
#> [1] 0
#> 
#> $attempts[[2]]$message
#> [1] "CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
#> 
#> 
#> $attempts[[3]]
#> $attempts[[3]]$par
#> [1]  18.41198 -11.51293
#> 
#> $attempts[[3]]$value
#> [1] 36.40995
#> 
#> $attempts[[3]]$counts
#> function gradient 
#>       68       68 
#> 
#> $attempts[[3]]$convergence
#> [1] 0
#> 
#> $attempts[[3]]$message
#> [1] "CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"
iw$diagnostics$parameters
#>   parameter        value estimated   status
#> 1    lambda 1.000000e-05      TRUE    lower
#> 2      eta0 9.964313e+07      TRUE interior
```

If no initialization converges, IW warns and returns the highest-ELBO
finite core fit with `converged = FALSE`. Consider increasing `max_iter`
for incomplete fits. For parameter stationarity failures, inspect the
optimizer diagnostics and parameter statuses. Also check variant
ordering and effect-allele orientation in the summary statistics and LD.

The single-start `iw100` fit uses only `eta0_init = 100`; eta0 remains
estimated. Its diagnostics have the same structure as the default
multiple-start fit.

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
`knitr` and `rmarkdown`. Runtime fitting uses only base and recommended
R packages. IW fitting and its SER fallback are implemented internally
and do not require `susieR`. The getting-started vignette uses the
suggested `susieR` package for its RSS comparison.

For complete argument definitions, use
[`?susie_iw`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md).
The [development
guide](https://github.com/stephenslab/susieRobust/blob/main/DEVELOPMENT.md)
describes the algorithms, source organization, and local development
workflow. The [validation
records](https://github.com/stephenslab/susieRobust/tree/main/validation)
document numerical and compatibility checks.
