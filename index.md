# susieRobust

SuSiE-IW for genetic fine-mapping with uncertain reference linkage
disequilibrium (LD).

## Installation

``` r

install.packages("remotes") # If needed.
remotes::install_github("stephenslab/susieRobust")
```

## Example

``` r

library(susieRobust)
data(coalescent_example)
d <- coalescent_example

fit <- susie_iw(v = d$v, R0 = d$R0, N = d$N)
summary(fit)
plot_pip(fit, legend_position = "topleft")
```

Supply marginal associations `v`, reference LD `R0`, and GWAS sample
size `N`. You can also supply Wald z-scores through `z`.

[Getting
started](https://stephenslab.github.io/susieRobust/articles/getting-started.html)
· [Function
reference](https://stephenslab.github.io/susieRobust/reference/index.html)

Dat Do, Peter Carbonetto, and Matthew Stephens. [MIT
license](https://stephenslab.github.io/susieRobust/LICENSE.md).
