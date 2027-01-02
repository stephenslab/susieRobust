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

[Getting started](https://stephenslab.github.io/susieRobust/articles/getting-started.html) ·
[Function reference](https://stephenslab.github.io/susieRobust/reference/index.html)

## Saved SuSiE-PIW fits

If you saved the full object returned by `susie_piw()`, you can inspect its
stored credible sets and basic summary without refitting.

```r
fit <- readRDS("piw-fit.rds")
susieRobust::credible_sets(fit)
susieRobust::summarize_fit(fit)
```

Pass the full object to these helpers. The internal `fit$piw` object has a
different structure and can give incomplete summaries.

Version 0.0.0.9018 removed `susie_piw()` and the PIW methods for `print()`,
`summary()` and `plot()`. To refit the model or use those methods, install
the [last version with PIW](https://github.com/stephenslab/susieRobust/tree/pre-piw-removal)
in a separate project library and start a fresh R session.

```r
remotes::install_github("stephenslab/susieRobust@pre-piw-removal")
```

Dat Do, Peter Carbonetto, and Matthew Stephens. [MIT license](LICENSE.md).
