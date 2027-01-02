# Code architecture and development

The package fits SuSiE-IW with `susie_iw()`. The public interface handles
input conventions, defaults, and reporting. The fitting core alternates
variational updates with estimation of mismatch parameters.

## Architecture

```mermaid
flowchart TD
    API["susie_iw"] --> Inputs["Summary conversion and input validation"]
    Inputs --> Starts["iw_fit_multistart: share the reference spectrum"]
    Starts --> IW["iw_fit: coordinate ascent for each start"]
    IW -.-> Math["Likelihood and constrained optimization"]
    IW --> Select["Select a fit by convergence and ELBO"]
    Select --> Report["Credible sets, optional SER fallback, and purity filtering"]
    Report --> Result["Posterior, diagnostics, accessors, and plots"]
```

### Public API

| Export | Contract |
|---|---|
| `susie_iw()` | Fit IW and apply its reporting policy; return a `susie_iw`/`susie` object |
| `credible_sets()` | Extract the stored credible-set membership vectors |
| `summarize_fit()` | Summarize parameters, reported sets, and convergence |
| `plot_pip()` | Plot a fitted posterior and its stored credible sets |
| `plot_comparison()` | Compare fitted posteriors in a common display |

The package registers `print`, `summary`, and `plot` methods for public fits.
The internal `iw_fit()` returns a `collapsed_r_fit` object. Internal helper
names may change between versions.

### IW modules

| File | Responsibility |
|---|---|
| [susie-iw.R](R/susie-iw.R) | Public interface, documentation, and orchestration of fitting and reporting |
| [iw-multistart.R](R/iw-multistart.R) | Independent concentration initializations, convergence-aware ELBO selection, and candidate diagnostics |
| [iw-fit.R](R/iw-fit.R) | Coordinate-ascent loop, single-effect update, initialization, and effect KL |
| [iw-inputs.R](R/iw-inputs.R) | IW input normalization, fixed-parameter precedence, and parameter domains |
| [iw-likelihood.R](R/iw-likelihood.R) | Profiled objective in eta0/lambda, null t density, spectral summaries, and posterior moments |
| [iw-optimization.R](R/iw-optimization.R) | Bounded parameter search and feasible stationarity checks |
| [iw-gig.R](R/iw-gig.R) | Centered GIG quadrature and moments |
| [iw-results.R](R/iw-results.R) | Internal result assembly and iteration diagnostics |
| [iw-reporting.R](R/iw-reporting.R) | Public-result assembly, purity reference, and set construction |
| [iw-ser-fallback.R](R/iw-ser-fallback.R) | Optional single-effect replacement and experimental set partitioning |
| [iw-summary-inputs.R](R/iw-summary-inputs.R) | Summary conversion and basic validators |
| [internal-ser.R](R/internal-ser.R) | Gaussian single-effect regression for fallback |
| [internal-reporting.R](R/internal-reporting.R) | PIPs, set membership, and exact purity |
| [iw-convert.R](R/iw-convert.R) | Conversion to a SuSiE-compatible posterior |
| [iw-accessors.R](R/iw-accessors.R) | Credible-set and summary accessors |
| [iw-methods.R](R/iw-methods.R) | Registered S3 print, summary, and plot methods |
| [iw-plots.R](R/iw-plots.R) | PIP plots and comparisons |
| [susieRobust-package.R](R/susieRobust-package.R) | Package-level help |

### Organization conventions

Internal functions use the `iw_` prefix. Public and S3 method names follow
their R interfaces.

Each implementation module places its main operation first, followed by its
supporting functions. Small helpers remain with the operation they support.
A separate module represents a separate responsibility, such as evaluating
an objective versus choosing optimizer coordinates. Roxygen documentation
stays with public functions and generates the corresponding `man/` pages.

## Data and parameter contracts

The model uses the marginal association vector `v = X'y/N`, with standardized
genotypes and phenotype variance one. By default, `R0` must be a symmetric
positive semidefinite correlation matrix. In `susie_iw()`, setting
`non_unit_diag_R = TRUE` permits any strictly positive diagonal. IW preserves
the supplied scale during fitting and uses correlations for purity.
Variant order and effect-allele orientation
must already agree with the summary statistics. The package validates matrix
structure; it does not align variants or infer allele flips.

The optional z-score interface assumes marginal Wald statistics and uses

\[
v_j = \frac{z_j}{\sqrt{z_j^2 + N - 2}}
\]

and effective sample size `N - 1`. The direct-v interface uses the supplied
sample size. The helper `iw_prepare_summary_inputs()` retains
the IW arithmetic for ordinary statistics and scales extreme finite values
before squaring them to avoid overflow. This agrees with the known-sample-size
Wald adjustment in `susieR::susie_rss()`: its adjusted statistic is
`z * sqrt((N - 1) / (z^2 + N - 2))`, and its working cross-products are
`XtX = (N - 1) * R`, `Xty = (N - 1) * v`, and `yty = N - 1`.
The package does not currently expose susieR's separate score-statistic mode.

The regularized reference is

\[
\bar R(\lambda) = (1-\lambda)R_0 + \lambda I.
\]

For either parameter, `NULL` means estimate and a scalar means fix exactly.
Fixed values take precedence over estimation bounds and starting values.
Lambda is always in `[0, 1]`; free lambda is constrained to the supplied
subinterval. IW requires positive finite eta0; its infinite-concentration
limit can be fitted directly with SuSiE-RSS using the same regularized LD.
Equal lambda bounds also represent a fixed parameter. Fixing parameters does
not freeze the posterior updates.

## IW inference

The public wrapper defaults to concentrations `c(100, 1000, 5000, 10000)`
and calls `iw_fit_multistart()` before reporting. Each independent core uses
the supplied priors and lambda initialization, up to 200 iterations and a
relative ELBO tolerance of `1e-4`. All starts run. Select the highest finite
core ELBO among candidates passing both convergence checks; if none converges,
warn and select the highest finite ELBO while retaining `converged = FALSE`.
Exact ties choose the first supplied start. A scalar or fixed eta0 runs once.
Common invalid inputs fail before fitting; individual numerical errors are
recorded and excluded in a multi-start run. No finite candidate is an error.
Only the best finite and best converged posteriors need to be retained while
fitting; summaries and optional traces do not duplicate dense LD matrices.

### 1. Initialize the variational factors

The multi-start driver computes the spectrum of the symmetrized R0 and the
squared projections of v once, then passes this call-local cache to every
`iw_fit()` invocation. It is never reused for another locus or association
vector. A direct internal core call without the cache computes its own
spectrum. Shared setup time is recorded in `spectrum_elapsed_seconds` and
included in the multi-start `elapsed_seconds`; individual candidate timings
exclude the shared setup. No posterior or optimizer state is shared.

`iw_fit()` validates the core inputs and initializes L single-effect
factors from their priors. Each effect stores its
assignment probabilities `alpha`, conditional means `mu`, variances, second
moments, and the unconditional mean `alpha * mu`.

The initial inverse-omega mean is `1 / (eta0 + 1)`, matching the chi-square
prior initialization. This is consequential: profiling omega before fitting
the broad effect priors can produce an artificially small inverse moment
and a poor starting point.

### 2. Update the effects sequentially

At finite eta0, the effective quadratic matrix for the effect updates is

\[
\widehat R = E_q(1/\omega)\{\eta_0\bar R + Nvv^\top\}.
\]

For each effect, remove its mean from the total posterior mean. Conditional
posterior variance and mean for variant j are

\[
s_{\ell j}^2 = \left(V_\ell^{-1}+N\widehat R_{jj}\right)^{-1},
\qquad
\mu_{\ell j}=Ns_{\ell j}^2
\left\{v_j-(\widehat R E_q[b_{-\ell}])_j\right\}.
\]

`iw_update_effect()` then updates assignment probabilities using
prior weights and single-effect log Bayes factors. The total mean is updated
immediately after each effect, so this is a sequential coordinate sweep.

### 3. Update effect prior variances

When enabled, each prior variance becomes its posterior expected squared
effect size, with a numerical floor of `1e-12`:

\[
V_\ell \leftarrow
\max\left\{\sum_j\alpha_{\ell j}
  (\mu_{\ell j}^2+s_{\ell j}^2),\ 10^{-12}\right\}.
\]

### 4. Optimize the free mismatch parameters

`iw_optimize_parameters()` holds the effect posterior fixed and
maximizes the q(omega)-profiled ELBO contribution.
`iw_profiled_objective()` in `iw-likelihood.R` evaluates this contribution
from ordinary eta0/lambda and cached posterior moments; coordinate transforms,
bounds, initial points, and stationarity belong to the optimizer. The objective
is the null Student-t log likelihood plus the log integral of the omega factor.
Posterior quadratic moments involving R0, the identity, and vv' are computed
once for each parameter update, rather than repeatedly forming E(bb').

The reference eigendecomposition gives determinants and inverse quadratic
forms through the regularized eigenvalues `(1 - lambda) * d + lambda`.
Parameter evaluations therefore avoid repeatedly factorizing the full matrix.

The optimizer uses bounded L-BFGS-B on `log(eta0)` and `log(lambda)`. If the
lambda lower bound is zero, the numerical coordinate is
`log(lambda + 1e-6)` while the original parameter bounds remain exact.
Finite-difference steps default to `1e-4` in log coordinates. The current
iterate and additional starts protect against a poor single initialization;
this remains a local numerical search, not a global-optimality certificate.

Only free coordinates are passed to the optimizer. Both fixed parameters
bypass numerical optimization entirely. A feasible directional-derivative
check tests the final parameter pair, allowing valid constrained boundary
solutions to pass even when their ordinary gradient is nonzero.

### 5. Update omega and the next surrogate matrix

The GIG factor has shape `(eta0 + 3) / 2` and quadratic parameter

\[
\chi = N E_q\left[b^\top\{\eta_0\bar R+Nvv^\top\}b\right].
\]

`iw_gig_centered()` computes the log normalizer and inverse moment on the
same quadrature grid. It centers `log(omega / 2)` at the mode and measures
distance in units of the peak width `(shape^2 + chi)^(-1/4)`. This avoids
overflow in high-order Bessel functions and resolves narrow peaks at large
`eta0`. At zero tilt it returns the exact chi-square values.

IW accepts only finite concentrations, so its loop needs no separate
infinite-concentration branch. Large finite concentrations retain the stable
null-likelihood calculation using `lbeta()`.

### 6. Evaluate the ELBO and assemble the result

The full ELBO adds the linear association term and negative effect KL to the
profiled objective. A relative ELBO change determines whether the posterior
loop stops. The returned convergence status additionally requires final
parameter stationarity. ELBO decreases are counted in diagnostics.

`susie_iw()` then applies the reporting policy, optional fallback, and public
object conversion. The model's posterior is available under `raw_fit` even
when the final reported posterior uses SER.

## Reporting and diagnostics

The field `reported_L` counts the final credible sets. The full `sets`
object retains actual component indices, posterior coverage, and purity.
`credible_sets()` returns only the variant-index vectors already stored
there. Neither the accessor nor plotting functions silently recomputes sets.

For IW, Rhat purity is computed from
`cov2cor(eta0 * Rbar + N * tcrossprod(v))`, with scaling to prevent excessively
large entries. The positive scalar E(1/omega) cancels on conversion to
correlation. The chosen matrix determines both the fallback trigger
and the final filter. By default the fit constructs only the required
correlation blocks. Set `return_R = TRUE` to retain `purity_R`.

The Gaussian single-effect fallback uses marginal associations. It needs
no off-diagonal LD entries for fitting. Purity filtering still uses the
selected correlation matrix. If the fallback set is impure, the posterior
remains available and the final set count is zero unless optional partitioning
finds qualifying groups. Each group reports its actual SER probability.

### Diagnostics

| Field | Meaning |
|---|---|
| `multistart` | Initialization history, selected start, runtimes, and optional trajectories |
| `posterior` | ELBO stopping behavior and iteration count |
| `optimizer` | Stationarity, search status, and attempts/candidate diagnostics |
| `parameters` | Value, estimated/fixed flag, and boundary/status for lambda and eta0 |
| `fallback` | Whether SER was used and whether it converged |
| `purity` | Matrix choice, coverage, threshold, exact filtering, and reported count |

The aggregate `converged` flag requires posterior convergence, final parameter
stationarity and convergence of any SER fallback.

## Dependency boundary

Fitting, reporting and unit tests use the package's own routines. The
getting-started vignette uses susieR for comparison fits. The developer
script `validation/compare-iw.R` uses susieR 0.16.6 as a numerical reference.

PIPs and credible sets exclude components with V <= 1e-9. The SER fallback
uses Gaussian Bayes factors with `log(prior_weights + sqrt(.Machine$double.eps))`.
It optimizes log(V) by Brent search on [-30, 15] and compares with the
initial value and the null V = 0.

## Tests and reproducibility

| Test file | What it verifies |
|---|---|
| `test-iw-fit.R`, `test-iw-gig.R` | First-sweep initialization and objectives against saved reference values; spectral moments; continuous optimization against saved dense benchmarks; independent GIG quadrature |
| `test-iw-multistart.R` | Independent starts against explicit core calls, converged selection, best nonconverged return, candidate errors, scalar/fixed behavior, and fallback ordering |
| `test-iw-spectrum-cache.R` | One decomposition per public call; fresh caches for changed LD or associations; exact cached/uncached posterior, trace and reporting comparisons; singular and invalid reference handling |
| `test-iw-options.R` | Fixed and free parameters, large finite concentration, purity, and failure diagnostics |
| `test-iw-internal.R` | Frozen public IW fits, exact SER moments, and reporting thresholds |
| `test-iw-reporting.R` | SER fallback, retained raw fits, zero final sets, plotting, and credible-set conversion |
| `test-iw-interface.R`, `test-iw-inputs.R` | Validation, lambda endpoints, Wald conversion, and S3 dispatch |
| `test-iw-non-unit-diag.R` | Opt-in reference scaling and correlation-based purity |
| `test-iw-eigendecomposition.R`, `test-iw-structured.R` | Supplied spectra and structured matrix operations |
| `test-iw-lbf.R`, `test-iw-null-likelihood.R` | Per-effect log Bayes factors and null likelihood |
| `test-iw-return-R.R` | Matrix retention and reporting consistency |

The compact IW fixture was generated from the earlier independent engine.
It stores its input data, first-sweep posterior and ELBO, objective values,
and dense benchmark maxima. Historical source checksums remain in Git history
at commit `698be091de49547c50eb552a0c8e022f84433d68`. No old implementation
is shipped as a testing dependency.

Dense grids and explicit matrix inverses appear in validation calculations;
they are not the production parameter-estimation strategy.

## Development workflow

From the package root:

```r
devtools::load_all(".")
devtools::document()
devtools::test()
```

`devtools::document()` regenerates `NAMESPACE` and `man/` from roxygen comments.
Generated documentation belongs in version control. Mathematical changes need
independent numerical checks, and public-interface changes need integration
checks for fitting, reporting, and diagnostics. Saved reference fixtures are
updated only for an intentional change with an explained numerical effect.

A source-tarball check exercises the installed namespace, dependencies,
examples, documentation, and tests:

```sh
R CMD build .
R CMD check susieRobust_0.0.0.9018.tar.gz
```

The filename follows `Version` in `DESCRIPTION`. `--no-manual` can be passed
to `R CMD check` for checks that omit PDF manual generation; the validation
record must identify that omission. Audits record the dependency versions and
source checksums used for each result. Cross-platform checks remain part of
release preparation; rerun the reference comparisons when changing the
internal SER or reporting algorithms.

## Repository contents and provenance

| Path | Role |
|---|---|
| `R/` | Package implementation and roxygen source |
| `man/` | Generated function and package help |
| `tests/testthat/` | Automated checks and compact independent reference fixtures |
| `DESCRIPTION` | Package metadata, version, and dependency declarations |
| `NAMESPACE` | Generated exports and S3 registrations |
| `README.md` | Installation, public usage, and interpretation of outputs |
| `DEVELOPMENT.md` | Architecture, numerical implementation, and maintenance conventions |
| `NEWS.md` | User-visible changes |
| `LICENSE`, `LICENSE.md` | MIT license metadata and full text |
| `validation/` | Current validation scripts, selected dated audits, and check summaries |
| `.Rbuildignore` | Files excluded from the distributable R source package |
| `.gitignore` | Local and generated files excluded from version control |

The source package contains the implementation, generated help, and tests.
`validation/` and `DEVELOPMENT.md` remain repository documentation and are
excluded from package builds. Build exclusions do not exclude files from Git.
Tarballs, check directories, and R session files are ignored by Git.

The research manuscript and full simulation outputs live outside this package.
Development audits may refer to those external inputs, but package fitting and
ordinary tests have no dependency on the research repository. Historical
source snapshots and function-name maps remain in Git history; the architecture
above describes the current implementation. The [validation index](validation/README.md)
identifies the latest checks and distinguishes them from earlier audits.
