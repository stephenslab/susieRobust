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

### Double shrinkage

Use the reference panel size `N0` to estimate the Ledoit-Wolf eigenvalues.
Then use the association data to learn a second weight toward the identity.

```r
R0 <- d$R0
N0 <- d$simulation$N0
R_LW <- ledoit_wolf(R0, N0)
fit <- susie_iw(v = d$v, R0 = R_LW, N = d$N,
                lambda_min = 0, purity_matrix = R0)
fit$selected_lambda
```

Pass `R_LW` directly to keep its estimated diagonal. The fitted mean is
`(1 - lambda) * R_LW + lambda * I`. Setting `lambda_min = 0` allows the fit
to choose the Ledoit-Wolf estimate alone. The original `R0` determines
credible-set purity and the single-effect fallback decision.

### Mixture

Supply the original reference correlation matrix and the reference sample
size before centering. The fit estimates the weight on linear IW together
with lambda and the concentration.

```r
mix <- susie_iw(v = d$v, R0 = d$R0, N = d$N,
                mixture = TRUE, N0 = d$simulation$N0)
mix$w_mix
mix$selected_lambda
mix$iw$mixture
```

The fitted mean is
`(1 - w) * R_LW + w * ((1 - lambda) * R0 + lambda * I)`.
At `w = 1` this is linear IW. At `w = 0` it is the unnormalized Ledoit-Wolf
estimate and lambda has no effect. The bounds on lambda apply to the linear
component. For rank-deficient panels, `mix$iw$mixture$g0` gives the fitted
null-space variance. By default the raw panel determines purity and fallback.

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
