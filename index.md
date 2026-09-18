# susieRobust

Genetic fine-mapping with uncertainty in reference linkage
disequilibrium (LD).

- **SuSiE-IW** fits a SuSiE model with an inverse-Wishart model for
  study LD.
- **SuSiE-AIW** compares candidate SuSiE-RSS fits using an approximate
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
aiw <- susie_aiw(v = v, R0 = R0, N = N, L = 1:3, max_iter = 500)

summary(iw)
summary(aiw)
plot_comparison(list("SuSiE-IW" = iw, "SuSiE-AIW" = aiw), ncol = 2)
```

Supply reference LD `R0`, GWAS sample size `N`, and marginal
associations `v = X'y/N` for standardized genotypes and phenotype
variance one. Wald z-scores can alternatively be supplied through `z`.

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
