# Code architecture and development

susieRobust implements SuSiE-IW and SuSiE-PIW through two public fitting
functions, method-specific inference modules, and shared input and
reporting infrastructure. Mathematical likelihoods, numerical
optimizers, and result assembly have separate responsibilities. R loads
the package namespace as a unit; alphabetical file order does not
determine execution order.

## Architecture

The public interfaces define the user-facing contract: argument
defaults, input conventions, return values, and documentation. The
fitting cores control inference. Likelihood modules evaluate
mathematical quantities, optimizer modules select parameter values, and
result modules assemble diagnostics and stored output without performing
posterior updates.

``` mermaid
flowchart TD
    API["Public interfaces: susie_iw and susie_piw"] --> Inputs["Summary conversion and input validation"]
    Inputs --> IW["iw_fit: coordinate ascent"]
    Inputs --> PIW["aiw_fit: RSS candidates and model selection"]
    IW -.-> Math["Likelihood calculations and constrained optimization"]
    PIW -.-> Math
    IW --> IWOutput["IW result assembly, optional SER fallback, and purity filtering"]
    PIW --> AIWOutput["Selected RSS posterior, purity filtering, and PIW result assembly"]
    IWOutput --> Result["Returned posterior, credible sets, and diagnostics"]
    AIWOutput --> Result
```

Shared summary conversion normalizes either `v` or `z` and records the
input convention. Method-specific validators enforce parameter domains
and controls. IW alternates posterior and parameter updates. PIW freezes
one RSS posterior per candidate L, estimates mismatch parameters, and
compares candidate scores. The reported number of effects is the final
credible-set count after filtering. The plotting and summary layers
consume the returned objects without rerunning inference or silently
recomputing credible sets.

### Public API

| Export | Contract |
|----|----|
| [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md) | Fit IW and apply its reporting policy; return a `susie_iw`/`susie` object |
| [`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md) | Compare PIW candidates and retain the selected RSS posterior; return a `susie_piw`/`susie` object |
| [`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md) | Extract the stored credible-set membership vectors |
| [`summarize_fit()`](https://stephenslab.github.io/susieRobust/reference/summarize_fit.md) | Summarize parameters, reported sets, and convergence |
| [`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md) | Plot a fitted posterior and its stored credible sets |
| [`plot_comparison()`](https://stephenslab.github.io/susieRobust/reference/plot_comparison.md) | Compare fitted posteriors in a common display |

The package also registers `print`, `summary`, and `plot` methods for
public fits. `iw_fit()`, `aiw_fit()`, and mathematical helpers are
internal functions. Internal helper names can change without changing
the public interface. The internal `collapsed_r_fit` class and existing
result aliases are retained for compatibility with earlier development
objects.

### IW modules

| File | Responsibility |
|----|----|
| [susie-iw.R](https://stephenslab.github.io/susieRobust/R/susie-iw.R) | Public interface, documentation, and orchestration of fitting and reporting |
| [iw-multistart.R](https://stephenslab.github.io/susieRobust/R/iw-multistart.R) | Independent concentration initializations, convergence-aware ELBO selection, and candidate diagnostics |
| [iw-fit.R](https://stephenslab.github.io/susieRobust/R/iw-fit.R) | Coordinate-ascent loop, single-effect update, initialization, and effect KL |
| [iw-inputs.R](https://stephenslab.github.io/susieRobust/R/iw-inputs.R) | IW input normalization, fixed-parameter precedence, and parameter domains |
| [iw-likelihood.R](https://stephenslab.github.io/susieRobust/R/iw-likelihood.R) | Profiled objective in eta0/lambda, null t density, spectral summaries, and posterior moments |
| [iw-optimization.R](https://stephenslab.github.io/susieRobust/R/iw-optimization.R) | Bounded parameter search and feasible stationarity checks |
| [iw-gig.R](https://stephenslab.github.io/susieRobust/R/iw-gig.R) | GIG integrals, inverse moments, and numerical fallbacks |
| [iw-results.R](https://stephenslab.github.io/susieRobust/R/iw-results.R) | Internal result assembly and iteration diagnostics |
| [iw-reporting.R](https://stephenslab.github.io/susieRobust/R/iw-reporting.R) | Public-result assembly, purity reference, and set construction |
| [iw-ser-fallback.R](https://stephenslab.github.io/susieRobust/R/iw-ser-fallback.R) | Optional single-effect replacement and experimental set partitioning |

### PIW modules

| File | Responsibility |
|----|----|
| [susie-piw.R](https://stephenslab.github.io/susieRobust/R/susie-piw.R) | Public interface, documentation, PIW-specific option validation, and public-result projection |
| [aiw-fit.R](https://stephenslab.github.io/susieRobust/R/aiw-fit.R) | Candidate loop, selection, purity filtering, result assembly, and diagnostics |
| [aiw-likelihood.R](https://stephenslab.github.io/susieRobust/R/aiw-likelihood.R) | Component modes, duplicate aggregation, active score, inactive t density, normal profile, and cached spectra |
| [aiw-optimization.R](https://stephenslab.github.io/susieRobust/R/aiw-optimization.R) | Method dispatch, normal-profile search, and optional joint t search |

Read these in that order. The public function calls shared data
validation once, normalizes PIW options with `aiw_validate_options()`,
then passes one named `inputs` list to `aiw_fit(inputs, supplied_call)`.
Defaults live in the public signature. No internal fitting or validation
function repeats that signature. The nested `piw$call` (also available
as `aiw$call`) records the original public invocation.

### Shared infrastructure

| File | Responsibility |
|----|----|
| [iw-aiw-inputs.R](https://stephenslab.github.io/susieRobust/R/iw-aiw-inputs.R) | Shared v/z conversion and basic validators |
| [iw-aiw-susier.R](https://stephenslab.github.io/susieRobust/R/iw-aiw-susier.R) | One shared `fit_rss()` adapter and object conversion, using exported susieR interfaces |
| [iw-aiw-reporting.R](https://stephenslab.github.io/susieRobust/R/iw-aiw-reporting.R) | Credible-set and summary accessors and object helpers |
| [iw-aiw-methods.R](https://stephenslab.github.io/susieRobust/R/iw-aiw-methods.R) | Registered S3 print, summary, and plot methods |
| [iw-aiw-plots.R](https://stephenslab.github.io/susieRobust/R/iw-aiw-plots.R) | PIP plots and comparisons |
| [susieRobust-package.R](https://stephenslab.github.io/susieRobust/R/susieRobust-package.R) | Package-level help |

### Organization conventions

Apart from public interface files and package-level help, R filenames
start with `iw-` or `aiw-`. The `iw-aiw-` prefix identifies shared
functionality. Internal method-specific functions use `iw_`, `aiw_`, or
`iw_aiw_`; the shared RSS adapter is `fit_rss()`. Public and S3 method
names follow their R interfaces.

Each implementation module places its main operation first, followed by
its supporting functions. Small helpers remain with the operation they
support. A separate module represents a separate responsibility, such as
evaluating an objective versus choosing optimizer coordinates. Roxygen
documentation stays with public functions and generates the
corresponding `man/` pages.

## Data and parameter contracts

The model uses the marginal association vector `v = X'y/N`, with
standardized genotypes and phenotype variance one. `R0` must be a
symmetric positive semidefinite correlation matrix. Variant order and
effect-allele orientation must already agree with the summary
statistics. The package validates matrix structure; it does not align
variants or infer allele flips.

The optional z-score interface assumes marginal Wald statistics and uses

\[ v_j = \]

and effective sample size `N - 1`. The direct-v interface uses the
supplied sample size. Both methods use
`iw_aiw_prepare_summary_inputs()`, which retains the IW arithmetic for
ordinary statistics and scales extreme finite values before squaring
them to avoid overflow. This agrees with the known-sample-size Wald
adjustment in
[`susieR::susie_rss()`](https://rdrr.io/pkg/susieR/man/susie_rss.html):
its adjusted statistic is `z * sqrt((N - 1) / (z^2 + N - 2))`, and its
working cross-products are `XtX = (N - 1) * R`, `Xty = (N - 1) * v`, and
`yty = N - 1`. The package does not currently expose susieR’s separate
score-statistic mode.

The package adapters pass the working size `N - 1` as `n`; upstream RSS
retains the supplied sample size `N`. The cross-product conversion
agrees, while the fitting settings also include each method’s model,
prior, and LD conventions.

The regularized reference is

\[ R() = (1-)R_0 + I. \]

For either parameter, `NULL` means estimate and a scalar means fix
exactly. Fixed values take precedence over estimation bounds and
starting values. Lambda is always in `[0, 1]`; free lambda is
constrained to the supplied subinterval. IW requires positive finite
eta0; its infinite-concentration limit can be fitted directly with
SuSiE-RSS using the same regularized LD. PIW retains an explicit
calculation for fixed or estimated infinite eta0. Equal lambda bounds
also represent a fixed parameter. Fixing parameters does not freeze the
posterior updates.

## IW inference

The public wrapper defaults to concentrations
`c(100, 1000, 5000, 10000)` and calls `iw_fit_multistart()` before
reporting. Each independent core uses the supplied priors and lambda
initialization, up to 200 iterations and a relative ELBO tolerance of
`1e-4`. All starts run. Select the highest finite core ELBO among
candidates passing both convergence checks; if none converges, warn and
select the highest finite ELBO while retaining `converged = FALSE`.
Exact ties choose the first supplied start. A scalar or fixed eta0 runs
once. Common invalid inputs fail before fitting; individual numerical
errors are recorded and excluded in a multi-start run. No finite
candidate is an error. Only the best finite and best converged
posteriors need to be retained while fitting; summaries and optional
traces do not duplicate dense LD matrices.

### 1. Initialize the variational factors

The multi-start driver computes the spectrum of the normalized R0 and
the squared projections of v once, then passes this call-local cache to
every `iw_fit()` invocation. It is never reused for another locus or
association vector. A direct internal core call without the cache
computes its own spectrum. Shared setup time is recorded in
`spectrum_elapsed_seconds` and included in the multi-start
`elapsed_seconds`; individual candidate timings exclude the shared
setup. No posterior or optimizer state is shared.

`iw_fit()` validates the core inputs and initializes L single-effect
factors from their priors. Each effect stores its assignment
probabilities `alpha`, conditional means `mu`, variances, second
moments, and the unconditional mean `alpha * mu`.

The initial inverse-omega mean is `1 / (eta0 + 1)`, matching the
chi-square prior initialization. This is consequential: profiling omega
before fitting the broad effect priors can produce an artificially small
inverse moment and a poor starting point.

### 2. Update the effects sequentially

At finite eta0, the effective quadratic matrix for the effect updates is

\[ R = E_q(1/){\_0R + Nvv^}. \]

For each effect, remove its mean from the total posterior mean.
Conditional posterior variance and mean for variant j are

\[ s\_{j}^2 = (V\_^{-1}+NR\_{jj})^{-1}, *{j}=Ns*{j}^2 {v_j-(R
E_q\[b\_{-}\])\_j}. \]

`iw_update_effect()` then updates assignment probabilities using prior
weights and single-effect log Bayes factors. The total mean is updated
immediately after each effect, so this is a sequential coordinate sweep.

### 3. Update effect prior variances

When enabled, each prior variance becomes its posterior expected squared
effect size, with a numerical floor of `1e-12`:

\[ V\_ {*j*{j} (*{j}^2+s*{j}^(2), 10){-12}}. \]

### 4. Optimize the free mismatch parameters

`iw_optimize_parameters()` holds the effect posterior fixed and
maximizes the q(omega)-profiled ELBO contribution.
`iw_profiled_objective()` in `iw-likelihood.R` evaluates this
contribution from ordinary eta0/lambda and cached posterior moments;
coordinate transforms, bounds, initial points, and stationarity belong
to the optimizer. The objective is the null Student-t log likelihood
plus the log integral of the omega factor. Posterior quadratic moments
involving R0, the identity, and vv’ are computed once for each parameter
update, rather than repeatedly forming E(bb’).

The reference eigendecomposition gives determinants and inverse
quadratic forms through the regularized eigenvalues
`(1 - lambda) * d + lambda`. Parameter evaluations therefore avoid
repeatedly factorizing the full matrix.

The optimizer uses bounded L-BFGS-B on `log(eta0)` and `log(lambda)`. If
the lambda lower bound is zero, the numerical coordinate is
`log(lambda + 1e-6)` while the original parameter bounds remain exact.
Finite-difference steps default to `1e-4` in log coordinates. The
current iterate and additional starts protect against a poor single
initialization; this remains a local numerical search, not a
global-optimality certificate.

Only free coordinates are passed to the optimizer. Both fixed parameters
bypass numerical optimization entirely. A feasible
directional-derivative check tests the final parameter pair, allowing
valid constrained boundary solutions to pass even when their ordinary
gradient is nonzero.

### 5. Update omega and the next surrogate matrix

The GIG factor has shape `(eta0 + 3) / 2` and quadratic parameter

\[ = N E_q. \]

`R/iw-gig.R` evaluates its log integral and inverse-omega mean with
scaled Bessel functions. A small-chi branch uses a second-order
expansion for the log integral and the prior inverse moment. Those are
numerical approximations, and the quadrature tests account explicitly
for their small-chi truncation error. Numerical integration is available
when the direct Bessel calculation is unstable.

IW accepts only finite concentrations, so its loop needs no separate
infinite-concentration branch. Large finite concentrations retain the
stable null-likelihood calculation using
[`lbeta()`](https://rdrr.io/r/base/Special.html).

### 6. Evaluate the ELBO and assemble the result

The full ELBO adds the linear association term and negative effect KL to
the profiled objective. A relative ELBO change determines whether the
posterior loop stops. The returned convergence status additionally
requires final parameter stationarity. ELBO decreases are counted in
diagnostics.

[`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
then applies the reporting policy, optional fallback, and public object
conversion. The model’s posterior is available under `raw_fit` even when
the final reported posterior uses SER.

## PIW inference

### 1. Fit RSS once for each candidate L

`aiw_fit()` forms the fixed RSS reference

\[ R\_{}=(1-)R_0+ ,I. \]

The default ridge is `1e-4`. RSS uses residual variance one and does not
estimate it. After each candidate fit, its final posterior, prior
variances, and KL terms stay fixed during mismatch-parameter estimation.
The active likelihood uses the same Rrss. The estimated lambda never
changes these RSS fits.

An RSS iteration-limit failure produces a warning; its final iterate is
scored and retained. The candidate table records RSS convergence,
iteration count and final ELBO change. Invalid fits and non-finite
scores remain errors. The code retains all candidates for diagnostics
and does not automatically adjust the ridge. By default, only
RSS-converged fits are eligible for selection; `selection = "all"` also
admits nonconverged final iterates. If no candidate is eligible,
selection errors. Parameter stationarity does not filter the pool.

For `L = 1`, `aiw_validate_ser()` checks finite output, normalized
probabilities, and exact Gaussian conditional moments at the upstream
fitted prior variance. It marks the posterior converged, preserving
`rss_converged_upstream` and recording
`rss_convergence_reason = "single_effect_exact"`. This does not certify
a global prior-variance optimum or override PIW parameter convergence.
The public RSS iteration default is 100; the shared RSS adapter and IW
are unchanged.

### 2. Select component modes and aggregate positive-variance effects

`aiw_dominant_configuration()` takes each row’s first maximum. The
ordered mode may contain repeated indices. Exactly zero fitted prior
variances are excluded from the active support; no
small-positive-variance threshold is used in the likelihood calculation.
`selected_component_gamma` retains all component modes, while
`selected_gamma` lists the unique positive-variance locations and
`selected_active_L` records their count.

At each unique variant, the conditional posterior means and variances
sum. They are conditional on the chosen configuration, so there are no
alpha multipliers. The active likelihood expectation uses these moments,
but `sum(fit$KL)` retains the original L-component variational KL.
Aggregating this penalty as well would define a different approximation.

An empty active set has active log likelihood zero and a J-dimensional
inactive Student-t density. Unlike the normal working likelihood, that
Student-t likelihood still depends on eta0. The candidate count L
remains the label of the original RSS fit throughout comparison and
tie-breaking.

### 3. Cache the conditional likelihood calculations

R0 is decomposed once across candidates; each unique active block is
decomposed once. `aiw_reference_summary()` obtains the active quadratic,
conditional residual, conditional log determinant, and their lambda
derivatives from these spectra. Each subsequent evaluation costs O(J +
selected_active_L), with no repeated matrix factorization or RSS fit.
The normal-profile and joint t methods share these calculations.

### 4. Estimate lambda and eta0

`aiw_optimize_parameters()` dispatches on `parameter_method` and returns
a common optimization record. The public and internal default is
`"normal"`. Both methods evaluate the final inactive Student-t density
at their fitted parameters; changing the estimation criterion does not
change the definition of the candidate score.

With `"normal"`, `aiw_optimize_normal()` runs a bounded one-dimensional
search in lambda. `aiw_normal_profile()` gives the analytic eta0
maximizer at each lambda, including the infinite-concentration
sampling-variance boundary. The profile has no imposed positive eta0
lower bound: `eta0_min` is ignored and recorded as `NA` for this method.
Fixing eta0 uses the fixed-eta normal likelihood; fixing lambda bypasses
its numerical search. Fixed values remain exact.

If the active quadratic is zero, the normal likelihood is independent of
eta0. The convention is `Inf`, with `eta0_identifiable = FALSE` and
status `unidentifiable` unless eta0 was fixed. This is distinct from
convergence: the flat normal objective is maximized, so it does not by
itself trigger a failure. Normal convergence checks the feasible lambda
derivative; eta0 is maximized analytically (`eta0_converged = TRUE`,
stationarity error zero). These diagnostics do not claim stationarity of
the t likelihood.

With `"joint_t"`, `aiw_optimize_joint_t()` maximizes the normalized
inactive Student-t log likelihood. Since the active expectation and full
RSS KL are frozen, this also maximizes the candidate’s approximate
evidence over the free mismatch parameters. The normal profile supplies
the initial point. The rest of this subsection describes that joint
search.

Lambda stays within its requested interval. Estimated eta0 ranges from
`eta0_min` (default `1e-6`) to infinity. The optimizer uses a scaled
inverse concentration,

\[ =, \]

so infinity is represented by rho = 0. The scaling is selected from the
normal initialization and recorded with the optimization result. Both
coordinates are then scaled to unit intervals. This is a numerical
reparameterization; it adds no prior or penalty.

The search runs L-BFGS-B from several initial points, searches each
boundary face independently, includes Brent searches on one-dimensional
faces, and scores the corners. The normal initialization itself is
retained among the candidates, so the t score cannot be decreased merely
by the numerical search. Fixed parameters remove coordinates from the
search and retain the supplied value exactly; a fixed eta0 may be below
the estimation bound.

`aiw_t_value()` evaluates the Student-t objective and analytic lambda
and inverse-eta gradients. At large eta0, subtracting nearly equal
gamma, digamma, and likelihood terms can lose precision. A fourth-order
expansion in inverse eta avoids this cancellation when eta0 is more than
1000 times both J and the scaled full quadratic. The expansion includes
the exact normal value and the one-sided inverse-concentration
derivative at infinity. Bernoulli polynomials give the gamma-ratio
coefficients. Independent density, finite-difference, and boundary
checks cover both evaluation branches.

The returned stationarity checks use feasible directions at boundaries
and both derivatives in the interior. They are separate for lambda and
eta0; selected-fit convergence requires the selected candidate’s RSS and
parameter checks. A separate `all_candidates_converged` flag checks
every candidate. A numerical optimum is not certified to be global.
Lower-eta boundary solutions explicitly report status `lower`; infinite
solutions report `infinite`. This avoids mistaking a finite numerical
cap for infinity.

### 5. Score and select the candidate

The full comparison remains

``` text
objective = active_loglik + inactive_loglik - KL
```

The inactive density has dimension J - selected_active_L and degrees of
freedom eta0 + selected_active_L + 2. The selected RSS posterior is
retained. `selection_tolerance` defaults to `1e-3`; the smallest
original candidate L within that distance of the highest eligible score
wins. Its credible sets are filtered using the requested purity matrix,
including when only one set is formed. The reported count can be zero.

The frozen-RSS posterior and dominant-configuration approximations
remain; the score is not guaranteed to be a variational lower bound. The
normal working log likelihood remains available as a diagnostic at the
fitted parameters. The joint search additionally retains its normal
initialization. `aiw$parameter_optimizations` contains the full
searches; the earlier `aiw$lambda_optimizations` name is retained as an
alias.

## Reporting and diagnostics

Both methods count final credible sets in `reported_L`. The full `sets`
object retains actual component indices, posterior coverage, and purity.
[`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md)
returns only the variant-index vectors already stored there. Neither the
accessor nor plotting functions silently recomputes sets.

For IW, Rhat purity is computed from
`cov2cor(eta0 * Rbar + N * tcrossprod(v))`, with scaling to prevent
excessively large entries. The positive scalar E(1/omega) cancels on
conversion to correlation. The chosen matrix is always stored as
`purity_R` and determines both the fallback trigger and final filter.

The single-effect fallback uses an identity reference for the RSS fit:
under a one-effect model, its marginal posterior does not require the
off-diagonal LD entries. Credible-set purity still uses the selected LD
matrix. If the fallback set is impure, the posterior remains available
but the final set count is zero. Optional partitioning is off by
default; any child groups have their actual SER probability reported,
not the nominal parent coverage.

`diagnostics` contains these sections:

| Field | Meaning |
|----|----|
| `selection` (PIW) | Selected L, selected convergence, and nonconverged RSS/parameter candidate lists |
| `multistart` (IW) | Per-start history, selected initialization and pool, total iterations/runtime, and optional trajectories |
| `posterior` | IW ELBO stopping behavior; for PIW, selected/all-candidate RSS convergence and the candidate table |
| `optimizer` | Stationarity, search status, and attempts/candidate diagnostics |
| `parameters` | Value, estimated/fixed flag, and boundary/status for lambda and eta0 |
| `fallback` | Whether SER was used and whether it converged |
| `purity` | Matrix choice, coverage, threshold, exact filtering, and reported count |

The aggregate `converged` field is deliberately stricter than the
underlying RSS flag or ELBO stopping flag alone. For PIW it combines the
selected RSS and parameter convergence;
`diagnostics$all_candidates_converged` checks the whole comparison. An
unconverged winner is returned with `converged = FALSE`. For IW a
successful fallback cannot hide an unconverged core approximation.

## Dependency boundary

All production calls into susieR are centralized in `iw-aiw-susier.R`,
apart from exported posterior/credible-set accessors used by reporting.
The fitter adapter resolves the exported `susie_ss()` interface when
available and falls back to `susie_suff_stat()` for earlier
installations. Both inference methods use fixed residual variance in
their RSS calls. Production code does not call private susieR functions.

The shared adapter defers credible-set calculation to final reporting,
where the chosen purity matrix is used without subsampling. This avoids
redundant filtering and random-number consumption by the preliminary
purity calculation in older susieR releases. PIPs are explicitly
populated using `susie_get_pip()` on both upstream interfaces. Retained
candidate RSS fits contain posteriors and PIPs; final credible sets
belong to the selected/public fit.

The integration depends on the upstream posterior fields `alpha`, `mu`,
`mu2`, `V`, `KL`, `converged`, and `niter`, as well as credible-set and
PIP accessors. Compatibility checks therefore cover returned-object
behavior in addition to function availability. The minimum supported
version is CRAN susieR 0.14.2. The [compatibility
audit](https://stephenslab.github.io/susieRobust/validation/cran-compatibility/README.md)
tests this release and GitHub susieR 0.16.6 at commit
`ef213feed2cb82419677661a8c986e1504df2c73`. A GitHub dependency is not
required. These two versions were tested directly; intermediate and
future releases still require routine compatibility checks.

### Upstream prior-weight behavior

Variant weights are passed to susieR. In susieR 0.16.6, its Bayes-factor
stabilization adds `sqrt(.Machine$double.eps)` to weights before taking
logs. Consequently a supplied zero weight is not a hard exclusion in
that upstream implementation. The package forwards weights without
changing this upstream behavior. This version-specific behavior must be
checked when changing supported susieR versions.

## Tests and reproducibility

| Test file | What it verifies |
|----|----|
| `test-aiw-fit.R` | Ordered modes against enumeration; Schur complements; normal initialization; Student-t scores; exact RSS call counts; selection and failures |
| `test-aiw-parameter-method.R` | Default and explicit method selection, analytic profiling end to end, fixed parameters, unidentified concentration, and failure diagnostics |
| `test-aiw-optimization.R` | Aggregated moments versus original effects; null components; joint gradients and infinity; independent dense optimizer benchmarks |
| `test-iw-fit.R`, `test-iw-gig.R` | First-sweep initialization and objectives against saved reference values; spectral moments; continuous optimization against saved dense benchmarks; independent GIG quadrature |
| `test-iw-multistart.R` | Independent starts against explicit core calls, converged selection, best nonconverged return, candidate errors, scalar/fixed behavior, and fallback ordering |
| `test-iw-spectrum-cache.R` | One decomposition per public call; fresh caches for changed LD or associations; exact cached/uncached posterior, trace and reporting comparisons; singular and invalid reference handling |
| `test-iw-aiw-options.R` | Free/fixed modes, independent fixed-eta likelihoods, PIW’s normal limit, large finite IW concentration, purity choices, deterministic filtering, and failure diagnostics |
| `test-iw-aiw-susier.R` | The shared upstream adapter retains posterior fields and PIPs, and avoid preliminary purity subsampling on large diffuse sets |
| `test-iw-aiw-reporting.R` | Public wrappers, fallback, retained raw fits, zero final sets, plotting, and credible-set conversion |
| `test-iw-aiw-interface.R`, `test-iw-aiw-inputs.R` | Invalid-input handling, finite IW concentration domain, lambda endpoints, stable extreme-z conversion, and S3 dispatch |

The compact IW fixture was generated from the earlier independent
engine. It stores its input data, first-sweep posterior and ELBO,
objective values, and dense benchmark maxima. The source checksums are
recorded under `validation/`. No old implementation is shipped as a
testing dependency.

Dense grids and explicit matrix inverses appear in validation
calculations; they are not the production parameter-estimation strategy.

## Development workflow

From the package root:

``` r

devtools::load_all(".")
devtools::document()
devtools::test()
```

`devtools::document()` regenerates `NAMESPACE` and `man/` from roxygen
comments. Generated documentation belongs in version control.
Mathematical changes need independent numerical checks, and
public-interface changes need integration checks for fitting, reporting,
and diagnostics. Saved reference fixtures are updated only for an
intentional change with an explained numerical effect.

A source-tarball check exercises the installed namespace, dependencies,
examples, documentation, and tests:

``` sh
R CMD build .
R CMD check susieRobust_0.0.0.9000.tar.gz
```

The filename follows `Version` in `DESCRIPTION`. `--no-manual` can be
passed to `R CMD check` for checks that omit PDF manual generation; the
validation record must identify that omission. Audits record the
dependency versions and source checksums used for each result.
Cross-platform checks remain part of release preparation; rerun the
compatibility audit when updating the upstream dependency.

## Repository contents and provenance

| Path | Role |
|----|----|
| `R/` | Package implementation and roxygen source |
| `man/` | Generated function and package help |
| `tests/testthat/` | Automated checks and compact independent reference fixtures |
| `DESCRIPTION` | Package metadata, version, and dependency declarations |
| `NAMESPACE` | Generated exports and S3 registrations |
| `README.md` | Installation, public usage, and interpretation of outputs |
| `DEVELOPMENT.md` | Architecture, numerical implementation, and maintenance conventions |
| `NEWS.md` | User-visible changes |
| `LICENSE`, `LICENSE.md` | MIT license metadata and full text |
| `validation/` | Dated audits, historical source snapshots, checksums, and check logs |
| `.Rbuildignore` | Files excluded from the distributable R source package |
| `.gitignore` | Local and generated files excluded from version control |

The source package contains the implementation, generated help, and
tests. `validation/` and `DEVELOPMENT.md` remain repository
documentation and are excluded from package builds. Build exclusions do
not exclude files from Git. Tarballs, check directories, and R session
files are ignored by Git.

The research manuscript and full simulation outputs live outside this
package. Development audits may refer to those external inputs, but
package fitting and ordinary tests have no dependency on the research
repository. Historical snapshots and function-name maps belong under
`validation/`; the architecture above describes the current
implementation. The [validation
index](https://stephenslab.github.io/susieRobust/validation/README.md)
identifies the latest checks and distinguishes them from earlier audits.
