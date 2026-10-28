# Getting started with susieRobust

**susieRobust** fine-maps genetic associations when reference LD differs
from study LD. **PIW** selects the number of SuSiE-RSS components using
an approximate evidence score. **IW** fits a model with an uncertain LD
matrix.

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

## Fit PIW, RSS, and IW

PIW compares component counts from 1 to 10. RSS and IW use 10
components. All three fits below use the same reference LD.

``` r

piw <- susie_piw(v = v, R0 = R0, N = N, L = 1:10, max_iter = 1000)
rss <- susieR::susie_rss(z = sqrt(N) * v, R = R0, L = 10, max_iter = 1000)
iw <- susie_iw(v = v, R0 = R0, N = N, L = 10,
               max_iter = 1000, tol = 1e-6)
```

Here `sqrt(N) * v` contains Gaussian working z-scores. We omit `n` in
`susie_rss()` to keep the same Gaussian summary-statistic convention as
the `v` interface in PIW and IW.

## Compare posterior inclusion probabilities

For a benchmark, also fit RSS using the study LD `R`, which would
usually be unavailable in a summary-statistic analysis.

``` r

rss_study <- susieR::susie_rss(
  z = sqrt(N) * v, R = coalescent_example$R, L = 10, max_iter = 1000
)
```

Red points mark the true causal variants; colored circles show credible
sets.

``` r

plot_comparison(
  list("PIW: reference LD" = piw, "RSS: reference LD" = rss,
       "IW: reference LD" = iw, "RSS: study LD (benchmark)" = rss_study),
  causal = coalescent_example$causal, ncol = 2
)
```

![](getting-started_files/figure-html/compare-pips-1.png)

## Inspect scores and convergence

PIW selects among RSS-converged fits by default, choosing the component
count with the highest eligible score (within its numerical tolerance).
Use `selection = "all"` to also allow nonconverged final iterates. The
RSS and IW traces show their optimization progress; their ELBO values
are on different scales and should be read separately.

``` r

par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
plot(piw$scores$L, piw$scores$objective, type = "b", pch = 16,
     xlab = "Component count L", ylab = "PIW score", main = "PIW model selection")
abline(v = piw$selected_L, col = "firebrick", lty = 2)
plot(rss$elbo, type = "l", xlab = "Iteration", ylab = "ELBO",
     main = "RSS: reference LD")
plot(iw$raw_fit$elbo, type = "l", xlab = "Iteration", ylab = "ELBO",
     main = "IW")
```

![](getting-started_files/figure-html/scores-and-traces-1.png)

``` r

par(mfrow = c(1, 1))
```

The IW trace is from the core IW fit, before any single-effect fallback.
See
[`?coalescent_example`](https://stephenslab.github.io/susieRobust/reference/coalescent_example.md)
for the data description and [Convergence
diagnostics](https://stephenslab.github.io/susieRobust/articles/convergence-diagnostics.md)
for checking fits.
