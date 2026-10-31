# susieRobust

Genetic fine-mapping with uncertainty in reference linkage
disequilibrium (LD).

- **SuSiE-IW** fits a SuSiE model with an inverse-Wishart model for
  study LD.
- **SuSiE-PIW** compares candidate SuSiE-RSS fits using an approximate
  inverse-Wishart likelihood.

## Installation

Install the development version from GitHub:

``` r

install.packages("remotes") # If needed.
remotes::install_github("stephenslab/susieRobust")
```

## Quick start

A small simulated example:

``` r

library(susieRobust)

set.seed(1)
N <- 2000
R0 <- toeplitz(0.7^(0:19))
v <- 0.15 * R0[, 4] - 0.10 * R0[, 16] +
  drop(t(chol(R0)) %*% rnorm(20)) / sqrt(N)

iw <- susie_iw(v = v, R0 = R0, N = N, L = 3, max_iter = 500)
piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:3, max_iter = 500)

summary(iw)
summary(piw)
plot_comparison(list("SuSiE-IW" = iw, "SuSiE-PIW" = piw), ncol = 2)
```

Supply reference LD `R0`, GWAS sample size `N`, and marginal
associations `v = X'y/N` for standardized genotypes and phenotype
variance one. Wald z-scores can alternatively be supplied through `z`.

## IW restarts

[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
starts at `eta0_init = 10000` and allows `max_iter = 200` iterations per
attempt. By default, `restart_on_nonconvergence = TRUE` permits up to
`max_restarts = 5` fresh attempts with smaller initial concentrations.
The next start is half the smaller of the previous starting and fitted
eta0, bounded below by `eta0_bounds[1]` (1 by default). The first
converged core fit is accepted, then the usual credible-set reporting
and SER fallback are applied. If all attempts fail, the last fit retains
`converged = FALSE`. Fixed eta0 values are never changed.

``` r

iw <- susie_iw(v = v, R0 = R0, N = N, L = 3)
iw$diagnostics$restart$history
iw_single <- susie_iw(v = v, R0 = R0, N = N, L = 3,
                      restart_on_nonconvergence = FALSE)
```

## Candidate selection

[`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md)
defaults to `selection = "converged"`, choosing among RSS-converged
candidates. Use `selection = "all"` to include nonconverged final
iterates, as in the previous
[`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
implementation:

``` r

piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:5,
                 max_iter = 100, selection = "converged")
piw_all <- susie_piw(v = v, R0 = R0, N = N, L = 1:5,
                     max_iter = 100, selection = "all")
piw$scores[, c("L", "objective", "rss_converged", "eligible", "selected")]
```

The default RSS iteration limit is 100. For `L = 1`, PIW verifies the
single-effect posterior’s finite output and closed-form conditional
moments, then marks it RSS-converged even after one iteration. Inspect
`scores$rss_converged_upstream` for the original flag and
`scores$rss_convergence_reason` for `"single_effect_exact"`.

Both rules retain all candidate scores. Parameter convergence is
reported separately and does not determine eligibility. If no RSS
candidate converges, the default rule errors; increase the iteration
budget or explicitly use `"all"`. The former
[`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
name and `$aiw` result field remain compatibility aliases, with the same
new default as
[`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md).

## Documentation

- [Getting
  started](https://stephenslab.github.io/susieRobust/articles/getting-started.html):
  simulation, fitting, and plots.
- [Convergence and
  diagnostics](https://stephenslab.github.io/susieRobust/articles/convergence-diagnostics.html):
  purity matrices, parameter options, convergence checks, and
  interpretation.
- [Function
  reference](https://stephenslab.github.io/susieRobust/reference/index.html)
- [Development
  guide](https://stephenslab.github.io/susieRobust/DEVELOPMENT.md)

## Authors and license

Dat Do, Peter Carbonetto, and Matthew Stephens. Licensed under the [MIT
license](https://stephenslab.github.io/susieRobust/LICENSE.md).
