# susieRobust

SuSiE-IW for genetic fine-mapping with uncertain reference linkage disequilibrium (LD).

## Installation

```r
install.packages("remotes") # If needed.
remotes::install_github("stephenslab/susieRobust")
```

## Example

```r
library(susieRobust)
data(coalescent_example)
d <- coalescent_example

fit <- susie_iw(v = d$v, R0 = d$R0, N = d$N)
summary(fit)
plot_pip(fit, legend_position = "topleft")
```

Supply marginal associations `v`, reference LD `R0`, and GWAS sample size `N`.
You can also supply Wald z-scores through `z`.

### Optional spectral shrinkage

The default `eigen_bins = 1` estimates a single shrinkage weight. IW-bins learns
different weights across the reference LD spectrum using the same inverse-Wishart
model and single-effect updates.

```r
binned <- susie_iw(v = d$v, R0 = d$R0, N = d$N, eigen_bins = 10)
binned$diagnostics$parameters
binned$iw$bins$size
```

The first weight applies to the numerical null space. The remaining weights
correspond to quantile bins of positive eigenvalues in increasing order. The fitted LD mean
can have a non-unit diagonal. A bin count of ten is an experimental choice.
Check sensitivity to the bin count and reference population.

[Getting started](https://stephenslab.github.io/susieRobust/articles/getting-started.html) ·
[Function reference](https://stephenslab.github.io/susieRobust/reference/index.html)

Dat Do, Peter Carbonetto, and Matthew Stephens. [MIT license](LICENSE.md).
