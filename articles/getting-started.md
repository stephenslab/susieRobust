# Getting started with susieRobust

This is the dataset used in manuscript Figure 1: a 1 Mb example with
**1,000 SNPs, three causal variants, and 1% heritability**. The study
and reference populations share a growth history and split 200
generations ago; their sample sizes are 200,000 and 5,000.

``` r

library(susieRobust)
data(coalescent_example)
v <- coalescent_example$v
R <- coalescent_example$R       # Study LD
R0 <- coalescent_example$R0     # Reference LD
N <- coalescent_example$N
causal <- coalescent_example$causal
```

## LD and marginal associations

![Study LD, reference LD, and their
difference.](getting-started_files/figure-html/ld-1.png)

Study LD, reference LD, and their difference.

![Marginal Gaussian z-scores; red points mark the causal
variants.](getting-started_files/figure-html/marginal-associations-1.png)

Marginal Gaussian z-scores; red points mark the causal variants.

## Fine-map with IW

Fit the same summary statistics with study LD and reference LD.

``` r

iw_study <- susie_iw(v = v, R0 = R, N = N, L = 10,
                     max_iter = 1000, tol = 1e-6)
iw_reference <- susie_iw(v = v, R0 = R0, N = N, L = 10,
                         max_iter = 1000, tol = 1e-6)
```

Compare with RSS using the optional `susieR` package (version 0.16.6 or
later).

``` r

fit_benchmark <- function(ld) {
  susieR::susie_ss(XtX = N * ld, Xty = N * v, yty = N, n = N,
                   L = 10, standardize = FALSE, residual_variance = 1,
                   estimate_residual_variance = FALSE,
                   estimate_prior_variance = TRUE,
                   max_iter = 1000, tol = 1e-4)
}
rss_study <- fit_benchmark(R)
rss_reference <- fit_benchmark(R0)
```

Red points mark causal variants; colored circles show 95% credible sets.

``` r

old_par <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3.1, 0.8))
plot_pip(rss_study, causal = causal, main = "RSS: study LD",
         legend_position = "topleft")
plot_pip(rss_reference, causal = causal, main = "RSS: reference LD",
         legend_position = "topleft")
plot_pip(iw_study, causal = causal, main = "IW: study LD",
         legend_position = "topleft")
plot_pip(iw_reference, causal = causal, main = "IW: reference LD",
         legend_position = "topleft")
```

![](getting-started_files/figure-html/compare-pips-1.png)

``` r

par(old_par)
```

In this illustrative example, RSS with reference LD reports 9 credible
sets, 6 containing no causal variant. IW reports 3 sets covering 3 of
the three causal variants.

These fits use the same data as Figure 1; numerical settings and package
versions can differ from the manuscript fits.

See
[`?coalescent_example`](https://stephenslab.github.io/susieRobust/reference/coalescent_example.md)
for simulation details and [Convergence
diagnostics](https://stephenslab.github.io/susieRobust/articles/convergence-diagnostics.md)
for fit diagnostics.
