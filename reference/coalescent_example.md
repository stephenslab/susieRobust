# Simulated fine-mapping locus with reference LD mismatch

A 1 Mb shared-growth coalescent simulation with 500 SNPs, two causal
variants, and 0.5% local heritability. The study and reference
populations split 200 generations ago. All vectors and LD matrices use
the same variant order.

## Format

A list with eight elements:

- R:

  500-by-500 study LD correlation matrix.

- R0:

  500-by-500 reference LD correlation matrix.

- v:

  Vector of 500 marginal associations, simulated as \\v \sim N(R\beta,
  R/N)\\ with residual variance one.

- N:

  GWAS sample size: 200,000 diploid individuals.

- causal:

  Indices of the two causal variants: 363 and 472.

- beta:

  True effects, zero at noncausal variants.

- position:

  Variant positions in base pairs within the region.

- simulation:

  Demographic model `OutOfAfrica_2T12`, `shared_growth` reference
  branch, split time `T = 200`, reference size `N0 = 5000`, `J = 500`,
  `L_true = 2`, `h2 = 0.005`, region length 1,000,000 bp, recombination
  rate `1e-8`, mutation rate `2.36e-8`, and named random seeds.

## Details

The genealogy uses the EUR lineage of the stdpopsim `OutOfAfrica_2T12`
model. Migration is removed; the reference branch copies the study
population's size and growth history until their split. msprime
simulates 100 generations of discrete-time Wright-Fisher ancestry
followed by the standard coalescent, with JC69 mutations.

The example randomly retains 500 of 2,170 eligible shared SNPs. Eligible
sites have one non-silent mutation, study minor allele frequency at
least 1%, and are polymorphic in both cohorts. Causal variants are
sampled without replacement, and independent normal effects are rescaled
so that \\\beta^T R\beta = h^2/(1-h^2)\\. Only rounding-level negative
study-LD eigenvalues are clipped when generating the Gaussian summary
statistics.

Seeds are 1 for ancestry, 2 for mutations, 3 for SNP thinning, 4 for the
causal architecture, 5 for association noise, and 6 for sample ordering.
This draw is used as an illustrative example of extra RSS credible sets
under reference-LD mismatch; it is not a performance benchmark. The
generation environment used NumPy 2.2.6, msprime 1.3.4 and stdpopsim
0.3.0. `sqrt(N) * v` gives Gaussian working z-scores, not marginal Wald
statistics. Supply `v` directly to
[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md).

`R0` is the reference input; `R` provides a study-LD benchmark. The
regeneration recipe is `data-raw/coalescent_example.R` in the source
repository. Python is needed only to regenerate the data.

## Examples

``` r
data(coalescent_example)
names(coalescent_example)
#> [1] "R"          "R0"         "v"          "N"          "causal"    
#> [6] "beta"       "position"   "simulation"
coalescent_example$causal
#> [1] 363 472
```
