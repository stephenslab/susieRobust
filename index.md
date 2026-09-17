# susieRobust

Genetic fine-mapping with uncertainty in reference linkage
disequilibrium (LD). The package implements **SuSiE-IW** and
**SuSiE-AIW**, with continuous bounded estimation of shrinkage and
mismatch concentration, optional fixed parameters, and explicit
convergence diagnostics.

This is a development version. Its first release has not been tagged.
The numerical methods and their tests have been migrated from the
research implementation; the manuscript and experiment outputs remain in
that project.

## Installation

Install the development version from GitHub:

``` r

install.packages("remotes") # Run once if remotes is not installed.
remotes::install_github("stephenslab/susieRobust")
library(susieRobust)
```

This installs the package from the repository’s default branch and
installs its required dependencies. Vignettes are not built by default.
To include the getting-started vignette locally, install with:

``` r

remotes::install_github(
  "stephenslab/susieRobust",
  build_vignettes = TRUE,
  dependencies = TRUE
)
vignette("getting-started", package = "susieRobust")
```

Building the vignette also requires Pandoc. The `dependencies = TRUE`
option installs the suggested R packages, including `knitr` and
`rmarkdown`.

Runtime dependencies are `susieR` (\>= 0.14.2) and the R standard
packages `stats`, `graphics`, and `utils`. The CRAN release of susieR is
sufficient; a GitHub installation of susieR is not required. No compiled
code or Python runtime is required by susieRobust.

## Local development

From the package directory in R:

``` r

# Install the local package and load it.
devtools::install(upgrade = FALSE)
library(susieRobust)

# When editing the source, load changes without reinstalling:
devtools::load_all(".")
```

## Fit and inspect a locus

``` r

set.seed(1)
R0 <- toeplitz(0.7^(0:19))
v <- 0.15 * R0[, 4] - 0.10 * R0[, 16] + rnorm(20) / sqrt(2000)

iw <- susie_iw(v = v, R0 = R0, N = 2000, L = 3, max_iter = 500)
aiw <- susie_aiw(v = v, R0 = R0, N = 2000, L = 1:3, max_iter = 500)

summary(iw)
summary(aiw)
credible_sets(aiw)
aiw$sets                         # also includes purity and coverage metadata
aiw$scores                       # candidate-specific evidence and diagnostics
iw$diagnostics
aiw$diagnostics
plot_comparison(list("SuSiE-IW" = iw, "SuSiE-AIW" = aiw), ncol = 2)
```

`v` denotes `X'y/N` with standardized genotypes and phenotype variance
one. `R0` is a reference correlation matrix. The variants must already
be in the same order and have consistent effect-allele orientation.
Alternatively, supply `z` instead of `v`; the package converts it to
`z / sqrt(z^2 + N - 2)` and uses effective sample size `N - 1`.
Supplying `v` uses `N` directly.

`L` has different roles: IW takes one fitted component count; AIW takes
candidate counts to compare. **Use `reported_L` for the final number of
credible sets.** AIW’s `selected_L` is a model-selection diagnostic
before purity filtering. Either method can report zero sets.

## Fix or estimate mismatch parameters

`NULL` estimates a parameter. Supplying a scalar fixes it exactly:

``` r

fixed_lambda <- susie_iw(
  v = v, R0 = R0, N = 2000, L = 3,
  lambda_fixed = 0.001
)

fixed_eta <- susie_aiw(
  v = v, R0 = R0, N = 2000, L = 1:3,
  eta0_fixed = 200, lambda_min = 1e-5, lambda_max = 0.2
)

fixed_both <- susie_aiw(
  v = v, R0 = R0, N = 2000, L = 1:3,
  lambda_fixed = 0.001, eta0_fixed = 200
)
fixed_both$diagnostics$parameters
```

Fixed values override initialization and estimation bounds. Lambda can
be fixed anywhere in `[0, 1]`, subject to positive definiteness of
required matrices. IW requires eta0 to be positive and finite and
estimates it within `eta0_bounds`, default `c(1, 1e8)`. For the
infinite-concentration IW limit, fit SuSiE-RSS directly with the desired
regularized reference. AIW can still fix eta0 at `Inf`. By default, AIW
uses `parameter_method = "normal"`: it profiles eta0 analytically and
optimizes lambda under a normal working likelihood. It then scores each
candidate with the **Student-t likelihood at those estimates**,
preserving the active expectation and full RSS KL penalty. Equal lambda
bounds also fix lambda.

Use `parameter_method = "joint_t"` to jointly optimize the inactive
Student-t likelihood instead:

``` r

aiw_joint <- susie_aiw(
  v = v, R0 = R0, N = 2000, L = 1:3,
  parameter_method = "joint_t", max_iter = 500
)
aiw_joint$parameter_method
```

`eta0_min` (default `1e-6`) applies only to free concentration under
`"joint_t"`; that search includes `Inf` explicitly. The normal profile
has no imposed positive lower bound. When the active quadratic is zero,
the normal working likelihood does not identify eta0: the fit uses `Inf`
and reports `eta0_status = "unidentifiable"`. This is recorded
separately from convergence. The chosen method is stored in
`parameter_method`, `scores`, and optimizer diagnostics. Both methods
respect fixed parameters and the lambda bounds.

AIW takes componentwise posterior modes and aggregates repeated
locations. Exactly zero prior variances are excluded from its active
support; small positive variances remain. `selected_gamma` lists the
unique active variants, `selected_component_gamma` retains all component
modes, and `selected_active_L` counts the unique active variants. The
full RSS KL penalty and the selected RSS posterior remain intact.

## Credible-set purity and IW fallback

Both methods default to `purity_matrix = "R0"`. Every set is evaluated
using all its variants; purity calculations do not subsample variants.

| Choice   | IW  | AIW | Matrix used for purity               |
|----------|-----|-----|--------------------------------------|
| `"R0"`   | Yes | Yes | Reference LD                         |
| `"Rbar"` | Yes | Yes | `(1 - lambda) * R0 + lambda * I`     |
| `"Rhat"` | Yes | No  | Correlation-normalized IW surrogate  |
| `"Rrss"` | No  | Yes | Fixed reference used for RSS fitting |

The default minimum absolute within-set correlation is 0.5. Singleton
sets have purity one. A sole multi-variant set still undergoes
filtering.

IW defaults to `ser_fallback = TRUE`: if the core solution has at most
one pure set, a single-effect RSS posterior supplies the reported
results. The chosen purity matrix controls both the trigger and final
filtering; therefore this option can change the reported PIPs. The core
solution is always retained in `raw_fit`, `raw_alpha`, and `raw_pip`.
Set `ser_fallback = FALSE` to report the core posterior directly. AIW
has no such replacement and retains the selected RSS posterior.

Optional SER partitioning is experimental and off by default. Its child
groups do not individually inherit the parent set’s requested coverage;
inspect their actual probabilities in `sets$coverage`.

## Convergence

Always inspect `fit$converged` and `fit$diagnostics`:

- IW requires convergence of the core posterior, final constrained
  parameter stationarity, and any SER fallback.
- AIW requires RSS and parameter convergence for every candidate L.
- If an AIW RSS candidate fails, selection aborts with a structured
  `aiw_rss_convergence_error`. Failed candidates are never silently
  skipped.
- If a lambda search fails its stationarity check, AIW warns and returns
  `converged = FALSE`. Boundary and fixed solutions can converge
  successfully.

For batch work, record an RSS failure separately from a zero-set result:

``` r

result <- tryCatch(
  susie_aiw(v = v, R0 = R0, N = 2000, L = 1:3),
  aiw_rss_convergence_error = function(error) {
    list(failed = TRUE, message = conditionMessage(error),
         diagnostics = error$diagnostics)
  }
)
```

AIW uses `rss_ridge = 1e-6` for all RSS candidates and the active
likelihood. This is separate from estimated lambda, which acts on the
inactive reference. The ridge does not guarantee IBSS convergence under
LD mismatch. If more iterations are appropriate, rerun the whole
comparison with a larger `max_iter`. There is no automatic ridge change
or candidate retry.

## Review and validation

See
[DEVELOPMENT.md](https://stephenslab.github.io/susieRobust/DEVELOPMENT.md)
for the code architecture, module responsibilities, inference
algorithms, data contracts, and development workflow. The main loops are
at the beginning of `R/iw-fit.R` and `R/aiw-fit.R`. The `susie-iw.R` and
`susie-aiw.R` files contain the documented public interfaces. Other
modules start with `iw-`, `aiw-`, or `iw-aiw-` for shared functionality.
Public functions have R help pages, for example
[`?susie_iw`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
and
[`?susie_aiw`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md).

``` r

devtools::document()
devtools::test()
```

The package tests include independent likelihood and derivative
calculations, assignment checks against exhaustive enumeration,
constrained optimization benchmarks, numerical limits, purity and
failure behavior, and saved reference values. They do not load files
from the research repository. A separate [validation
record](https://stephenslab.github.io/susieRobust/validation/README.md)
records the migration comparisons and installed-package checks performed
during development.

## Authors and license

[Dat Do](https://github.com/dodat-stats) (author and maintainer;
`dodat.stats@gmail.com`), Peter Carbonetto, and Matthew Stephens.
Licensed under the [MIT
license](https://stephenslab.github.io/susieRobust/LICENSE.md).
