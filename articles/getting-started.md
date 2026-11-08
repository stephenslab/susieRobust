# Getting started with susieRobust

**susieRobust** fine-maps genetic associations when reference LD differs
from study LD. **IW** fits a model with an uncertain LD matrix. We
compare its default multiple initializations with a single
initialization at eta0 = 100.

## Load an example

This simulated locus has 1,000 variants and three causal effects. The
study and reference populations split 20 generations ago. The data are
bundled with the package; no simulation or Python installation is
needed.

``` r

library(susieRobust)
data("coalescent_example")
v <- coalescent_example$v       # Marginal associations
R0 <- coalescent_example$R0     # Reference LD (5,000 individuals)
N <- coalescent_example$N       # GWAS sample size (200,000)
```

``` r

plot(v, pch = 16, cex = 0.5, xlab = "Variant index",
     ylab = "Marginal association (v)")
points(coalescent_example$causal, v[coalescent_example$causal],
       pch = 16, col = "firebrick")
```

![](getting-started_files/figure-html/marginal-associations-1.png)

## Fit RSS and IW

These examples run entirely within **susieRobust**. All fits use 10
components and the same reference LD. `susie_iw` uses the default
initial concentrations `c(100, 1000, 5000, 10000)`; `susie_iw100` uses
only `eta0_init = 100`. This is an initialization, not a fixed
concentration: eta0 is still estimated. The RSS benchmarks use the
package’s internal fixed-residual-variance fitter, `piw_susie_ss()`,
which also supplies PIW candidates. It is shown here for comparison and
is not an exported general-purpose RSS interface.

``` r

rss <- susieRobust:::piw_susie_ss(
  XtX = N * R0, Xty = N * v, yty = N, n = N,
  L = 10, residual_variance = 1, estimate_residual_variance = FALSE,
  standardize = FALSE, coverage = 0.95, max_iter = 1000
)
susie_iw <- susieRobust::susie_iw(
  v = v, R0 = R0, N = N, L = 10, max_iter = 1000, tol = 1e-6
)
susie_iw100 <- susieRobust::susie_iw(
  v = v, R0 = R0, N = N, L = 10, eta0_init = 100,
  max_iter = 1000, tol = 1e-6
)
```

The sufficient statistics `XtX = N * R0`, `Xty = N * v`, and `yty = N`
use the vignette’s standardized working scale. We pass the GWAS sample
size as `n = N` and fix residual variance at one to match the simulated
Gaussian summary statistics and the IW fits.

## Compare posterior inclusion probabilities

For a benchmark, also fit RSS using the study LD `R`, which would
usually be unavailable in a summary-statistic analysis.

``` r

rss_study <- susieRobust:::piw_susie_ss(
  XtX = N * coalescent_example$R, Xty = N * v, yty = N, n = N,
  L = 10, residual_variance = 1, estimate_residual_variance = FALSE,
  standardize = FALSE, coverage = 0.95, max_iter = 1000
)
```

Red points mark the true causal variants; colored circles show credible
sets.

``` r

plot_comparison(
  list("RSS: reference LD" = rss, "IW: default starts" = susie_iw,
       "IW: eta0 init = 100" = susie_iw100,
       "RSS: study LD (benchmark)" = rss_study),
  causal = coalescent_example$causal, ncol = 2
)
```

![](getting-started_files/figure-html/compare-pips-1.png)

## Inspect convergence

Inspect both IW initialization histories and aggregate convergence
flags. The default fit selects the highest-ELBO converged core
initialization.

``` r

susie_iw$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0      lambda     elbo
#> 1              1            100          100   425.7260 0.007574868 5814.025
#> 2              2           1000         1000   425.8980 0.007576961 5814.077
#> 3              3           5000         5000   425.7385 0.007575018 5814.029
#> 4              4          10000        10000   425.7474 0.007575127 5814.026
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1        122           5.228      TRUE                TRUE                TRUE
#> 2         75           3.179      TRUE                TRUE                TRUE
#> 3         27           0.774      TRUE                TRUE                TRUE
#> 4         26           2.878      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE    FALSE               
#> 2     TRUE     TRUE               
#> 3     TRUE    FALSE               
#> 4     TRUE    FALSE
susie_iw100$diagnostics$multistart$history
#>   initialization requested_eta0 initial_eta0 final_eta0      lambda     elbo
#> 1              1            100          100    425.726 0.007574868 5814.025
#>   iterations elapsed_seconds converged posterior_converged optimizer_converged
#> 1        122           5.127      TRUE                TRUE                TRUE
#>   eligible selected error warnings
#> 1     TRUE     TRUE
c(susie_iw = susie_iw$converged, susie_iw100 = susie_iw100$converged)
#>    susie_iw susie_iw100 
#>        TRUE        TRUE
```

RSS and IW ELBO values are on different scales and should be read
separately. The IW traces are from the selected core fits, before any
single-effect fallback.

``` r

par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
plot(rss$elbo, type = "l", xlab = "Iteration", ylab = "ELBO",
     main = "RSS: reference LD")
plot(susie_iw$raw_fit$elbo, type = "l", xlab = "Iteration", ylab = "ELBO",
     main = "IW: default starts")
plot(susie_iw100$raw_fit$elbo, type = "l", xlab = "Iteration", ylab = "ELBO",
     main = "IW: eta0 init = 100")
```

![](getting-started_files/figure-html/traces-1.png)

``` r

par(mfrow = c(1, 1))
```

See
[`?coalescent_example`](https://stephenslab.github.io/susieRobust/reference/coalescent_example.md)
for the data description and [Convergence
diagnostics](https://stephenslab.github.io/susieRobust/articles/convergence-diagnostics.md)
for checking fits.
