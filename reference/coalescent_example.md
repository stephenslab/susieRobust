# Simulated fine-mapping locus with reference LD mismatch

A 1 Mb shared-growth coalescent simulation with 1,000 SNPs, three causal
variants, and 1% local heritability. The study and reference populations
split 200 generations ago. All vectors and LD matrices use the same
variant order.

## Format

A list with eight elements:

- R:

  1,000-by-1,000 study LD correlation matrix.

- R0:

  1,000-by-1,000 reference LD correlation matrix.

- v:

  Vector of 1,000 marginal associations, simulated as \\v \sim N(R\beta,
  R/N)\\ with residual variance one.

- N:

  GWAS sample size: 200,000 diploid individuals.

- causal:

  Indices of the three causal variants: 178, 518 and 835.

- beta:

  True effects, zero at noncausal variants.

- position:

  Variant positions in base pairs within the region.

- simulation:

  Demographic model `OutOfAfrica_2T12`, `shared_growth` reference
  branch, split time `T = 200`, reference size `N0 = 5000`, `J = 1000`,
  `L_true = 3`, `h2 = 0.01`, region length 1,000,000 bp, recombination
  rate `5e-9`, mutation rate `2.36e-8`, and named random seeds.

## Details

The genealogy uses the EUR lineage of the stdpopsim `OutOfAfrica_2T12`
model. Migration is removed; the reference branch copies the study
population's size and growth history until their split. msprime
simulates 100 generations of discrete-time Wright-Fisher ancestry
followed by the standard coalescent, with JC69 mutations.

This is the dataset used for manuscript Figure 1 (LD pair 4, draw 3). It
retains 1,000 variants from 1,998 shared candidates after study minor
allele frequency filtering at 1% and checking polymorphism in both
cohorts. Causal variants are sampled without replacement. Their effect
magnitudes are a random permutation of \\\sqrt{1}, \sqrt{2}, \sqrt{3}\\,
with random signs, rescaled so that \\\beta^T R\beta = h^2/(1-h^2)\\.
Negative study-LD eigenvalues are clipped at zero only when generating
Gaussian noise; the stored LD matrices are not regularized.

Seeds are 4 for ancestry, 5 for mutations, 6 for SNP selection, and 5003
for the R causal architecture and association noise. The R RNG uses
Mersenne-Twister, Inversion and Rejection. The stored arrays are
imported directly from the Figure 1 cache, including the actual study
and reference LD used in fitting, rather than the figure's illustrative
LD thumbnails. This is an illustrative example, not a performance
benchmark. `sqrt(N) * v` gives Gaussian working z-scores, not marginal
Wald statistics. Supply `v` directly to
[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md).

`R0` is the reference input; `R` provides a study-LD benchmark. The
regeneration recipe is `data-raw/coalescent_example.R` in the source
repository. It can import the exact Figure 1 cache, or regenerate LD
with Python and effects and associations with R. Regeneration may differ
at floating-point precision across numerical libraries.

## Examples

``` r
data(coalescent_example)
names(coalescent_example)
#> [1] "R"          "R0"         "v"          "N"          "causal"    
#> [6] "beta"       "position"   "simulation"
coalescent_example$causal
#> [1] 178 518 835
```
