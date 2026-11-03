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

## Multiple IW initializations

[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
independently fits starts `eta0_init = c(100, 1000, 5000, 10000)` with
relative ELBO tolerance `tol = 1e-4` and up to `max_iter = 200`
iterations each. All starts run. The highest-ELBO converged core fit is
selected, requiring both posterior and parameter-optimizer convergence.
Exact ties choose the first supplied start. If none converges, the
function warns and returns the finite fit with the highest ELBO and
`converged = FALSE`. Candidate errors are recorded and excluded; no
finite candidate is an error. Credible-set reporting and SER fallback
are applied after selection.

The LD eigendecomposition and projected summary statistics are computed
once and shared across starts. Per-start times exclude this shared
setup; `diagnostics$multistart$spectrum_elapsed_seconds` records it
separately, and `diagnostics$multistart$elapsed_seconds` includes setup
and all core fits.

A scalar `eta0_init` runs once and returns its usual convergence flag.
Fixed eta0 also runs once. The candidate history is always retained; use
`track_fit = TRUE` to retain every initialization’s trajectory.

``` r

iw <- susie_iw(v = v, R0 = R0, N = N, L = 3)
iw$diagnostics$multistart$history
iw_single <- susie_iw(v = v, R0 = R0, N = N, L = 3,
                      eta0_init = 1000)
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
