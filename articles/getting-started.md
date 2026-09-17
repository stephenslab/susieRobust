# Getting started with susieRobust

This tutorial simulates a locus whose study linkage disequilibrium (LD)
differs from the reference LD. We compare ordinary SuSiE-RSS using study
and reference LD, then fit SuSiE-IW and SuSiE-AIW using the reference
alone. The example uses simulated summary statistics, so no genotype
files are needed.

## Choose the simulation settings

``` r

library(susieRobust)

set.seed(2026)
J <- 1000                  # Number of variants.
N <- 20000                # GWAS sample size.
rho <- 0.95                # Correlation between neighboring reference variants.
nu_0 <- 200               # Concentration of the inverse-Wishart generator.
L_true <- 2               # Number of nonzero effects.
h2 <- 0.02                # Genetic variance; total phenotype variance is one.
L_max <- 5                # Fitted component count / largest AIW candidate.
coverage <- 0.95
min_abs_corr <- 0.5
rss_ridge <- 1e-6

stopifnot(J > L_max, L_max >= L_true, L_true >= 1,
          N > J, abs(rho) < 1, nu_0 > 0, h2 > 0, h2 < 1)
```

## Generate reference and study LD

The reference is the Toeplitz correlation matrix
\\R\_{0,jk}=\rho^{\|j-k\|}\\. First draw a covariance matrix \\
R\_{\mathrm{IW}}\sim\operatorname{IW} (\nu_0 R_0,\\\nu_0+J+1), \\ where
the arguments are the scale matrix and degrees of freedom. Its mean is
\\R_0\\. Then set \\R=\operatorname{cov2cor}(R\_{\mathrm{IW}})\\ to
obtain the study correlation matrix. The correlation-normalized matrix
is no longer inverse-Wishart distributed; its mean need not equal
\\R_0\\.

We generate the inverse-Wishart draw by inverting a Wishart draw, using
[R’s
`rWishart()`](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/rWishart.html).
Larger \\\nu_0\\ concentrates the covariance draws more tightly around
\\R_0\\. The fitted mismatch concentration is called `eta0` in the
package.

``` r

R0 <- toeplitz(rho^(0:(J - 1)))
precision <- rWishart(
  n = 1,
  df = nu_0 + J + 1,
  Sigma = chol2inv(chol(nu_0 * R0))
)[, , 1]
R_IW <- chol2inv(chol(precision))
R <- cov2cor(R_IW)

stopifnot(max(abs(diag(R) - 1)) < 1e-12)
```

Both heatmaps use the same color scale and preserve the variant order.

``` r

plot_ld_pair <- function(R0, R) {
  old <- par(no.readonly = TRUE)
  on.exit({layout(1); par(old)})
  layout(matrix(1:3, nrow = 1), widths = c(1, 1, 0.18))
  colors <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
  for (i in 1:2) {
    par(mar = c(4, 4, 3, 0.5))
    image(seq_len(nrow(R0)), seq_len(nrow(R0)), list(R0, R)[[i]],
          col = colors, zlim = c(-1, 1), asp = 1,
          xlab = "Variant index", ylab = "Variant index",
          main = c("Reference LD: R0", "Study LD: R")[i], useRaster = TRUE)
  }
  par(mar = c(4, 0.5, 3, 3))
  image(1, seq(-1, 1, length.out = 101),
        matrix(seq(-1, 1, length.out = 101), nrow = 1),
        col = colors, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
  axis(4, at = c(-1, -0.5, 0, 0.5, 1), las = 1, cex.axis = 0.8)
}
plot_ld_pair(R0, R)
```

![Reference and study LD. The shared color scale shows signed
correlation.](getting-started_files/figure-html/ld-heatmaps-1.png)

Reference and study LD. The shared color scale shows signed correlation.

## Generate causal effects and summary statistics

Choose `L_true` distinct causal coordinates uniformly without screening
on their LD. Assign randomly signed relative effect magnitudes
\\1,\ldots,L\_{\mathrm{true}}\\, giving a 1:2 ratio when `L_true = 2`.
Rescale these effects so that \\ \beta^\top R\beta=h^2. \\ The residual
variance is \\1-h^2\\, so the underlying linear model has total
phenotype variance one. Conditional on study LD, simulate \\ v\mid
R,\beta\sim\mathcal N \left(R\beta,\frac{1-h^2}{N}R\right). \\ This is
the distribution of \\X^\top y/N\\ for a fixed standardized design with
\\X^\top X/N=R\\ and independent Gaussian phenotype noise.

``` r

causal <- sample.int(J, L_true, replace = FALSE)
beta <- numeric(J)
beta[causal] <- seq_len(L_true) * sample(c(-1, 1), L_true, replace = TRUE)
beta <- beta * sqrt(h2 / drop(crossprod(beta, R %*% beta)))

v <- drop(R %*% beta) +
  sqrt((1 - h2) / N) * drop(t(chol(R)) %*% rnorm(J))

stopifnot(sum(beta != 0) == L_true,
          abs(drop(crossprod(beta, R %*% beta)) - h2) < 1e-12)
knitr::kable(data.frame(variant = sort(causal), effect = beta[sort(causal)]),
             digits = 4, caption = "Simulated causal variants and effects")
```

| variant |  effect |
|--------:|--------:|
|     351 | -0.0629 |
|     667 |  0.1257 |

Simulated causal variants and effects {.table}

All fits below use the working residual variance one, as in the current
SuSiE-IW and SuSiE-AIW interfaces. This approximates the generating
residual variance \\1-h^2=0.99\\ in this example. We use the supplied
`N` directly through the `v` interface, rather than applying a Wald
z-score conversion. The variants in `v`, `R`, and `R0` must have
identical ordering and allele orientation in a real analysis.

## Fit SuSiE-RSS with study and reference LD

Use the sufficient-statistics interface for the ordinary RSS working
likelihood: `XtX = N * LD`, `Xty = N * v`, and `yty = N`. This interface
is called `susie_ss()` in newer susieR versions and `susie_suff_stat()`
in older versions. The helper below supports both exported interfaces.

The study-LD fit uses `R` directly. The reference-LD fit uses a fixed
numerical ridge of `1e-6`, matching the ridge used by AIW’s candidate
RSS fits. This fixed ridge is separate from the shrinkage parameter
estimated by IW and AIW. For reporting, purity is always computed from
the corresponding unmodified LD matrix, using every variant in each set.

``` r

fit_rss <- function(v, LD, N, L, ridge = 0) {
  rss <- getExportedValue(
    "susieR",
    if ("susie_ss" %in% getNamespaceExports("susieR"))
      "susie_ss" else "susie_suff_stat"
  )
  fit <- rss(
    XtX = N * ((1 - ridge) * LD + ridge * diag(nrow(LD))),
    Xty = N * v, yty = N, n = N, L = L,
    standardize = FALSE, residual_variance = 1,
    estimate_residual_variance = FALSE, estimate_prior_variance = TRUE,
    scaled_prior_variance = 0.2, check_prior = FALSE,
    coverage = NULL, max_iter = 500, tol = 1e-3
  )
  fit$pip <- susieR::susie_get_pip(fit)
  fit$sets <- susieR::susie_get_cs(
    fit, Xcorr = LD, coverage = coverage,
    min_abs_corr = min_abs_corr, n_purity = nrow(LD)
  )
  fit$purity_R <- LD
  fit
}

rss_study <- fit_rss(v, R, N, L = L_max)
rss_reference <- fit_rss(v, R0, N, L = L_max, ridge = rss_ridge)

knitr::kable(data.frame(
  method = c("RSS: study LD", "RSS: reference LD"),
  converged = c(rss_study$converged, rss_reference$converged),
  reported_L = c(length(credible_sets(rss_study)),
                 length(credible_sets(rss_reference)))
))
```

| method            | converged | reported_L |
|:------------------|:----------|-----------:|
| RSS: study LD     | TRUE      |          2 |
| RSS: reference LD | TRUE      |          3 |

Red points and red ticks mark the true causal variants. Colored circles
identify variants in the final 95% credible sets, after requiring
minimum absolute within-set correlation of 0.5. These plotting
conventions apply throughout the tutorial.

``` r

plot_comparison(
  list("SuSiE-RSS: study LD" = rss_study,
       "SuSiE-RSS: reference LD" = rss_reference),
  causal = causal, ncol = 2
)
```

![](getting-started_files/figure-html/rss-pips-1.png)

## Fit SuSiE-IW and inspect convergence

IW fits `L_max` components and estimates the mismatch parameters. We
allow \\\lambda\in\[0,0.2\]\\: zero is admissible because the Toeplitz
reference is positive definite, and the simulation above uses the
unshrunk scale \\\nu_0R_0\\. `track_fit = TRUE` retains the optimization
history.

``` r

iw <- susie_iw(
  v = v, R0 = R0, N = N,
  L = L_max, max_iter = 500, track_fit = TRUE,
  lambda_min = 0, lambda_max = 0.2,
  coverage = coverage, min_abs_corr = min_abs_corr,
  purity_matrix = "R0"
)
summary(iw)
#>                   method      lambda     eta0 model_L reported_L converged
#> 1 SuSiE-IW (collapsed-R) 0.001953908 208.4648       5          1      TRUE
#>   purity_matrix fallback partitioned_SER
#> 1            R0     TRUE           FALSE
iw$diagnostics$posterior
#> $converged
#> [1] TRUE
#> 
#> $criterion
#> [1] "relative_elbo"
#> 
#> $iterations
#> [1] 10
#> 
#> $max_iter
#> [1] 500
#> 
#> $tolerance
#> [1] 1e-04
#> 
#> $relative_change
#> [1] 7.831322e-05
#> 
#> $elbo_decreases
#> [1] 0
iw$diagnostics$parameters
#>   parameter        value estimated   status
#> 1    lambda 1.953908e-03      TRUE interior
#> 2      eta0 2.084648e+02      TRUE interior
iw$diagnostics$fallback
#> $used
#> [1] TRUE
#> 
#> $converged
#> [1] TRUE
#> 
#> $status
#> [1] "converged"
#> 
#> $iterations
#> [1] 2
```

Plot the **core IW ELBO** from `iw$raw_fit$elbo`. This remains the IW
trace even if the default single-effect fallback supplies the final
reported posterior. The second panel shows the relative change used by
IW’s posterior stopping rule, with the configured tolerance as a dashed
line.

``` r

plot_iw_convergence <- function(fit) {
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3, 1))
  elbo <- fit$raw_fit$elbo
  plot(seq_along(elbo), elbo, type = "b", pch = 16, cex = 0.65,
       xlab = "Iteration", ylab = "IW ELBO", main = "Core variational fit")
  change <- abs(diff(elbo)) / (1 + abs(head(elbo, -1)))
  plot(seq_along(change) + 1, pmax(change, .Machine$double.eps),
       type = "b", log = "y", pch = 16, cex = 0.65,
       xlab = "Iteration", ylab = "Relative ELBO change",
       main = "Posterior convergence")
  abline(h = fit$diagnostics$posterior$tolerance,
         lty = 2, col = "#B2182B")
}
plot_iw_convergence(iw)
```

![](getting-started_files/figure-html/iw-elbo-1.png)

A flat ELBO alone does not establish full convergence. `iw$converged`
also requires final parameter stationarity and convergence of any
fallback. The full iteration table is available in
`iw$iw$optimization_trace`.

``` r

plot_pip(iw, causal = causal, main = "SuSiE-IW: reference LD")
```

![](getting-started_files/figure-html/iw-pips-1.png)

## Fit SuSiE-AIW and compare candidate evidence

AIW fits RSS candidates for \\L=1,\ldots,L\_{\max}\\ using reference LD.
We use the default normal-profile approximation to estimate mismatch
parameters. The final score still evaluates the inactive Student-t
likelihood at those parameter estimates: \\ \text{score}(L)=\text{active
log-likelihood} +\text{inactive log-likelihood}-\mathrm{KL}. \\ This is
the approximate log-evidence score used for selection. Unlike the core
IW ELBO, it is not guaranteed to be a variational lower bound.

``` r

aiw <- susie_aiw(
  v = v, R0 = R0, N = N,
  L = seq_len(L_max), max_iter = 500,
  rss_ridge = rss_ridge, parameter_method = "normal",
  lambda_min = 0, lambda_max = 0.2,
  coverage = coverage, min_abs_corr = min_abs_corr,
  purity_matrix = "R0"
)
summary(aiw)
#>      method      lambda     eta0 model_L reported_L converged purity_matrix
#> 1 SuSiE-AIW 0.004750489 291.3169       2          2      TRUE            R0
#>   fallback partitioned_SER
#> 1    FALSE           FALSE
knitr::kable(aiw$scores[, c("L", "objective", "eta0", "lambda",
                           "rss_converged", "parameter_converged")],
             digits = 4)
```

|   L | objective |     eta0 | lambda | rss_converged | parameter_converged |
|----:|----------:|---------:|-------:|:--------------|:--------------------|
|   1 |  4217.141 | 197.1695 | 0.0013 | TRUE          | TRUE                |
|   2 |  4225.029 | 291.3169 | 0.0048 | TRUE          | TRUE                |
|   3 |  4224.255 | 322.1091 | 0.0058 | TRUE          | TRUE                |
|   4 |  4222.786 | 355.7975 | 0.0069 | TRUE          | TRUE                |
|   5 |  4222.703 | 378.4050 | 0.0076 | TRUE          | TRUE                |

The plot subtracts the largest score, so the best score is zero and
larger values are better. The selected candidate is highlighted. By
default, AIW selects the smallest candidate within `1e-3` of the maximum
score, so numerical ties need not select the literal maximizer.

``` r

scores <- aiw$scores
relative_score <- scores$objective - max(scores$objective)
plot(scores$L, relative_score, type = "b", pch = 16, xaxt = "n",
     xlab = "Candidate component count L",
     ylab = expression(Delta * " approximate log-evidence"),
     main = "SuSiE-AIW model comparison")
axis(1, at = seq_len(L_max))
abline(h = 0, lty = 2, col = "grey65")
selected <- match(aiw$selected_L, scores$L)
points(scores$L[selected], relative_score[selected],
       pch = 21, cex = 1.8, lwd = 2, col = "#B2182B")
legend("topright", legend = paste("Selected L =", aiw$selected_L),
       pch = 21, col = "#B2182B", pt.cex = 1.4, bty = "n")
```

![](getting-started_files/figure-html/aiw-evidence-1.png)

`selected_L` is the candidate component count used for selection.
**`reported_L` is the final number of credible sets after purity
filtering**, and can be smaller, including zero. Filtering also applies
when only one set is available. The next plot shows the selected
posterior and final sets.

``` r

plot_pip(aiw, causal = causal, main = "SuSiE-AIW: reference LD")
```

![](getting-started_files/figure-html/aiw-pips-1.png)

``` r

credible_sets(aiw)
#> [[1]]
#> [1] 667
#> 
#> [[2]]
#> [1] 350 351
```

If an RSS candidate fails to converge, AIW stops with an
`aiw_rss_convergence_error`; it does not silently omit that candidate.
Inspect `aiw$converged` and `aiw$diagnostics` for the posterior and
parameter checks for every candidate.

## Compare the four fits

``` r

plot_comparison(
  list("SuSiE-RSS: study LD" = rss_study,
       "SuSiE-RSS: reference LD" = rss_reference,
       "SuSiE-IW" = iw, "SuSiE-AIW" = aiw),
  causal = causal, ncol = 2
)
```

![](getting-started_files/figure-html/compare-pips-1.png)

The study-LD RSS fit is a benchmark with access to the true study
matrix; the other three fits use only `R0`. Their credible-set purity is
evaluated using `R0`; the study-LD benchmark uses `R`. This single
simulated locus illustrates the workflow and does not establish
comparative performance.

``` r

fits <- list("RSS: study LD" = rss_study, "RSS: reference LD" = rss_reference,
             "SuSiE-IW" = iw, "SuSiE-AIW" = aiw)
comparison <- do.call(rbind, lapply(fits, summarize_fit, causal = causal))
comparison$method <- names(fits)
knitr::kable(comparison[, c("method", "reported_L", "converged",
                            "causal_coverage", "false_sets", "fallback")],
             row.names = FALSE, digits = 3)
```

| method            | reported_L | converged | causal_coverage | false_sets | fallback |
|:------------------|-----------:|:----------|----------------:|-----------:|:---------|
| RSS: study LD     |          2 | TRUE      |             1.0 |          0 | FALSE    |
| RSS: reference LD |          3 | TRUE      |             1.0 |          1 | FALSE    |
| SuSiE-IW          |          1 | TRUE      |             0.5 |          0 | TRUE     |
| SuSiE-AIW         |          2 | TRUE      |             1.0 |          0 | FALSE    |

## Session information

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] susieRobust_0.0.0.9000
#> 
#> loaded via a namespace (and not attached):
#>  [1] Matrix_1.7-5       gtable_0.3.6       jsonlite_2.0.0     compiler_4.6.1    
#>  [5] crayon_1.5.3       Rcpp_1.1.2         jquerylib_0.1.4    susieR_0.14.2     
#>  [9] systemfonts_1.3.2  scales_1.4.0       textshaping_1.0.5  yaml_2.3.12       
#> [13] fastmap_1.2.0      lattice_0.22-9     plyr_1.8.9         ggplot2_4.0.3     
#> [17] R6_2.6.1           mixsqp_0.3-54      knitr_1.52         desc_1.4.3        
#> [21] bslib_0.12.0       RColorBrewer_1.1-3 rlang_1.3.0        reshape_0.8.10    
#> [25] cachem_1.1.0       xfun_0.61          fs_2.1.0           sass_0.4.10       
#> [29] S7_0.2.2           otel_0.2.0         cli_3.6.6          pkgdown_2.2.1     
#> [33] digest_0.6.39      grid_4.6.1         irlba_2.3.7        lifecycle_1.0.5   
#> [37] vctrs_0.7.3        evaluate_1.0.5     glue_1.8.1         farver_2.1.2      
#> [41] ragg_1.5.2         rmarkdown_2.32     matrixStats_1.5.0  tools_4.6.1       
#> [45] htmltools_0.5.9
```
