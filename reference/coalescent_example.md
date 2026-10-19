# Simulated fine-mapping locus with reference LD mismatch

A coalescent simulation of a GWAS cohort and a reference population that
split 20 generations ago, with 1,000 shared variants and three causal
effects. All vectors and both LD matrices use the same variant order.

## Usage

``` r
coalescent_example
```

## Format

A list with eight elements:

- R:

  1,000-by-1,000 study LD correlation matrix.

- R0:

  1,000-by-1,000 reference LD correlation matrix.

- v:

  Numeric vector of 1,000 marginal associations, simulated as \\v \sim
  N(R\beta, R/N)\\. The residual variance is one.

- N:

  GWAS sample size: 200,000 diploid individuals.

- causal:

  Indices of the three causal variants.

- beta:

  True effects, zero at noncausal variants.

- position:

  Variant positions in base pairs within the simulated region.

- simulation:

  Simulation settings: reference size `N0 = 5000`, split time `T = 20`,
  population size `Ne = 10000`, variant count `J = 1000`, causal count
  `L_true = 3`, local heritability `h2 = 0.01`, seed 1, region length
  500,000 bp, recombination rate `2e-9`, and mutation rate `2.36e-8` per
  base per generation.

## Source

The workflowr analysis `01-get-started.Rmd`, seed 1.

## Details

The genealogy is generated with stdpopsim and msprime, using an
isolation-with-migration model with zero migration. Variants have study
minor allele frequency at least 1% and are polymorphic in both cohorts.
Effects are scaled so that \\\beta^T R\beta = h^2/(1-h^2)\\.
`sqrt(N) * v` gives Gaussian working z-scores, rather than separately
simulated marginal Wald statistics. Use the `v` interface in
[`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
and
[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md),
or omit `n` when passing these working z-scores to
[`susieR::susie_rss()`](https://rdrr.io/pkg/susieR/man/susie_rss.html).

The reference LD `R0` is the input for practical comparisons; `R` is
included as a study-LD benchmark. The simulation recipe is in
`data-raw/coalescent_example.R` in the source repository. Python is
required only to regenerate the data.

## Examples

``` r
data("coalescent_example")
names(coalescent_example)
#> [1] "R"          "R0"         "v"          "N"          "causal"    
#> [6] "beta"       "position"   "simulation"
coalescent_example$causal
#> [1] 129 679 836
```
