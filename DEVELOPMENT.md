# Code architecture and development

susieRobust implements SuSiE-IW and SuSiE-PIW through two public fitting
functions, method-specific inference modules, and shared input and reporting
infrastructure. Mathematical likelihoods, numerical optimizers, and result
assembly have separate responsibilities. R loads the package namespace as a
unit; alphabetical file order does not determine execution order.

## Architecture

The public interfaces define the user-facing contract: argument defaults,
input conventions, return values, and documentation. The fitting cores control
inference. Likelihood modules evaluate mathematical quantities, optimizer
modules select parameter values, and result modules assemble diagnostics and
stored output without performing posterior updates.

```mermaid
flowchart TD
    API["Public interfaces: susie_iw and susie_piw"] --> Inputs["Summary conversion and input validation"]
    Inputs --> IW["iw_fit: coordinate ascent"]
    Inputs --> PIW["piw_fit: RSS candidates and model selection"]
    IW -.-> Math["Likelihood calculations and constrained optimization"]
    PIW -.-> Math
    IW --> IWOutput["IW result assembly, optional SER fallback, and purity filtering"]
    PIW --> PIWOutput["Selected RSS posterior, purity filtering, and PIW result assembly"]
    IWOutput --> Result["Returned posterior, credible sets, and diagnostics"]
    PIWOutput --> Result
```

Shared summary conversion normalizes either `v` or `z` and records the input
convention. Method-specific validators enforce parameter domains and controls.
IW alternates posterior and parameter updates. PIW freezes one RSS posterior
per candidate L, estimates mismatch parameters, and compares candidate scores.
The reported number of effects is the final credible-set count after filtering.
The plotting and summary layers consume the returned objects without rerunning
inference or silently recomputing credible sets.

### Public API

| Export | Contract |
|---|---|
| `ledoit_wolf()` | Estimate unnormalized LD from a centered reference panel for IW |
| `susie_iw()` | Fit IW and apply its reporting policy; return a `susie_iw`/`susie` object |
| `susie_piw()` | Compare PIW candidates and retain the selected RSS posterior; return a `susie_piw`/`susie` object |
| `credible_sets()` | Extract the stored credible-set membership vectors |
| `summarize_fit()` | Summarize parameters, reported sets, and convergence |
| `plot_pip()` | Plot a fitted posterior and its stored credible sets |
| `plot_comparison()` | Compare fitted posteriors in a common display |

The package also registers `print`, `summary`, and `plot` methods for public
fits. `iw_fit()`, `piw_fit()`, and mathematical helpers are internal functions.
Internal helper names can change without changing the public interface.
The core result classes are `collapsed_r_fit` and `piw_fit`; public PIW
objects use `susie_piw` and store candidate details only under `$piw`.

### IW modules

| File | Responsibility |
|---|---|
| [iw-mixture.R](R/iw-mixture.R) | Shared LW eigensystem, spectral products, moments and profiled score for Mixture |
| [iw-mixture-optimization.R](R/iw-mixture-optimization.R) | Bounded joint search and endpoint stationarity for Mixture |
| [susie-iw.R](R/susie-iw.R) | Public interface, documentation, and orchestration of fitting and reporting |
| [iw-ledoit-wolf.R](R/iw-ledoit-wolf.R) | Analytical nonlinear shrinkage of reference eigenvalues |
| [iw-multistart.R](R/iw-multistart.R) | Independent concentration initializations, convergence-aware ELBO selection, and candidate diagnostics |
| [iw-fit.R](R/iw-fit.R) | Coordinate-ascent loop, single-effect update, initialization, and effect KL |
| [iw-inputs.R](R/iw-inputs.R) | IW input normalization, fixed-parameter precedence, and parameter domains |
| [iw-likelihood.R](R/iw-likelihood.R) | Profiled objective in eta0/lambda, null t density, spectral summaries, and posterior moments |
| [iw-optimization.R](R/iw-optimization.R) | Bounded parameter search and feasible stationarity checks |
| [iw-gig.R](R/iw-gig.R) | Centered GIG quadrature and moments |
| [iw-bins.R](R/iw-bins.R) | Spectral bins, conditional moments and analytic scores |
| [iw-bin-optimization.R](R/iw-bin-optimization.R) | Bounded joint optimization of binned weights and concentration |
| [iw-results.R](R/iw-results.R) | Internal result assembly and iteration diagnostics |
| [iw-reporting.R](R/iw-reporting.R) | Public-result assembly, purity reference, and set construction |
| [iw-ser-fallback.R](R/iw-ser-fallback.R) | Optional single-effect replacement and experimental set partitioning |

### PIW modules

| File | Responsibility |
|---|---|
| [susie-piw.R](R/susie-piw.R) | Public interface, documentation, PIW-specific option validation, and public-result projection |
| [piw-fit.R](R/piw-fit.R) | Candidate loop, selection, purity filtering, result assembly, and diagnostics |
| [piw-likelihood.R](R/piw-likelihood.R) | Component modes, duplicate aggregation, active score, inactive t density, normal profile, and cached spectra |
| [piw-optimization.R](R/piw-optimization.R) | Method dispatch, normal-profile search, and optional joint t search |

Read these in that order. The public function calls shared data validation once,
normalizes PIW options with `piw_validate_options()`, then passes one named
`inputs` list to `piw_fit(inputs, supplied_call)`. Defaults live in the public
signature. No internal fitting or validation function repeats that signature.
The nested `piw$call` records the original public invocation.

### Shared infrastructure

| File | Responsibility |
|---|---|
| [iw-piw-inputs.R](R/iw-piw-inputs.R) | Shared v/z conversion and basic validators |
| [iw-piw-rss.R](R/iw-piw-rss.R) | Shared `fit_rss()` adapter and object conversion using the internal RSS engine |
| [iw-piw-reporting.R](R/iw-piw-reporting.R) | Credible-set and summary accessors and object helpers |
| [iw-piw-methods.R](R/iw-piw-methods.R) | Registered S3 print, summary, and plot methods |
| [iw-piw-plots.R](R/iw-piw-plots.R) | PIP plots and comparisons |
| [susieRobust-package.R](R/susieRobust-package.R) | Package-level help |

### Organization conventions

Apart from public interface files and package-level help, R filenames start
with `iw-` or `piw-`. The `iw-piw-` prefix identifies shared functionality.
Internal method-specific functions use `iw_`, `piw_`, or `iw_piw_`; the shared
RSS adapter is `fit_rss()`. Public and S3 method names follow their R interfaces.

Each implementation module places its main operation first, followed by its
supporting functions. Small helpers remain with the operation they support.
A separate module represents a separate responsibility, such as evaluating
an objective versus choosing optimizer coordinates. Roxygen documentation
stays with public functions and generates the corresponding `man/` pages.

## Data and parameter contracts

The model uses the marginal association vector `v = X'y/N`, with standardized
genotypes and phenotype variance one. `R0` must be a symmetric positive
semidefinite correlation matrix for ordinary LD inputs. IW also accepts
the matrix returned by `ledoit_wolf()`. The public interface recognizes
its `iw_ledoit_wolf` class and passes the numeric matrix to the core,
preserving its positive diagonal. A separate correlation matrix supplied
as `purity_matrix` controls reporting and SER fallback. Variant order and effect-allele orientation
must already agree with the summary statistics. The package validates matrix
structure; it does not align variants or infer allele flips.

The optional z-score interface assumes marginal Wald statistics and uses

\[
v_j = \frac{z_j}{\sqrt{z_j^2 + N - 2}}
\]

and effective sample size `N - 1`. The direct-v interface uses the supplied
sample size. Both methods use `iw_piw_prepare_summary_inputs()`, which retains
the IW arithmetic for ordinary statistics and scales extreme finite values
before squaring them to avoid overflow. This agrees with the known-sample-size
Wald adjustment in `susieR::susie_rss()`: its adjusted statistic is
`z * sqrt((N - 1) / (z^2 + N - 2))`, and its working cross-products are
`XtX = (N - 1) * R`, `Xty = (N - 1) * v`, and `yty = N - 1`.
The package does not currently expose susieR's separate score-statistic mode.

The package adapters pass the working size `N - 1` as `n`; internal RSS
retains the supplied sample size `N`. The cross-product conversion agrees,
while the fitting settings also include each method's model, prior, and LD
conventions.

The default regularized reference is

\[
\bar R(\lambda) = (1-\lambda)R_0 + \lambda I.
\]

For either parameter, `NULL` means estimate and a scalar means fix exactly.
Fixed values take precedence over estimation bounds and starting values.
Lambda is always in `[0, 1]`; free lambda is constrained to the supplied
subinterval. IW requires positive finite eta0; its infinite-concentration
limit can be fitted directly with SuSiE-RSS using the same regularized LD.
PIW retains an explicit calculation for fixed or estimated infinite eta0.
Equal lambda bounds also represent a fixed parameter. Fixing parameters does
not freeze the posterior updates.

### Optional binned IW mean

Use `susie_iw(..., eigen_bins = 10)` for one null bin (eigenvalues below
`1e-9`, set to zero) and nine quantile bins of positive eigenvalues, keeping ties together.
For fixed, equal weights we retain the original positive eigenvalues even
below this threshold to preserve the scalar model.
No reference sample size enters this parameterization. A scalar start or fixed
weight applies to all bins. A vector supplies one value per bin. The mean
shares its eigenvectors with R0 and has eigenvalues
`r[j] = d[j] + (1 - d[j]) * lambda[bin[j]]`. Empty bins have no likelihood
contribution. The fitted matrix need not have unit diagonal. Treating it
as a correlation matrix during inference would change the model.

The driver shares a spectral design across starts. Each effect caches its
mean projected onto positive eigenvectors. Matrix products use the common
null weight times the identity plus a correction on the positive spectrum.
The diagonal and posterior quadratic moment are affine in lambda. Optimization
uses analytic derivatives of the profiled objective and shifted log parameters.
Only free, identifiable coordinates enter the search. The per-bin status and
weights are in `diagnostics$parameters`. With multiple bins, the lambda
column in each start or iteration record is a list containing a vector.
The stored fit contains no eigenvectors. PIW continues to use a scalar weight.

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

The driver validates the core inputs once and sets the initial concentration
for each start. Direct calls to `iw_fit()` validate their own inputs.
Every start initializes L single-effect factors from their priors. Each effect stores its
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

Scalar IW caches each product `R0 %*% m`. For numerical rank r below
half the number of variants p, it caches U and the weighted transpose
`diag(d) %*% t(U)` once across starts and applies two rectangular products.
The multiplication cutoff is `min(1e-9, p * .Machine$double.eps * max(1, max(abs(d))))`.
The likelihood retains all positive eigenvalues. Fixed zero shrinkage
and negative eigenvalues beyond the multiplication cutoff use dense products.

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

The scalar optimizer uses bounded L-BFGS-B on `log(eta0)` and `log(lambda)`. If the
lambda lower bound is zero, the numerical coordinate is
`log(lambda + 1e-6)` while the original parameter bounds remain exact.
The optimizer reuses the objective and analytic score at each point and
applies the chain rule to the shifted lambda coordinate. It retains an
independent finite-difference stationarity check after selection. Multiple
starting points reduce sensitivity to the initial values.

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

Both optimizers use the inverse moment and shape derivative for their
analytic gradients. The selected inverse moment is reused in the next sweep.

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

## PIW inference

### 1. Fit RSS once for each candidate L

`piw_fit()` forms the fixed RSS reference

\[
R_{\mathrm{rss}}=(1-\texttt{rss\_ridge})R_0+
\texttt{rss\_ridge}\,I.
\]

The default ridge is `1e-4`. RSS uses residual variance one and does not
estimate it. After each candidate fit, its final posterior, prior variances,
and KL terms stay fixed during mismatch-parameter estimation. The active
likelihood uses the same Rrss. The estimated lambda never changes these
RSS fits.

An RSS iteration-limit failure produces a warning; its final iterate is scored
and retained. The candidate table records RSS convergence, iteration count and
final ELBO change. Invalid fits and non-finite scores remain errors. The code
retains all candidates for diagnostics and does not automatically adjust the ridge.
By default, only RSS-converged fits are eligible for selection;
`selection = "all"` also admits nonconverged final iterates. If no candidate
is eligible, selection errors. Parameter stationarity does not filter the pool.

For `L = 1`, `piw_validate_ser()` checks finite output, normalized probabilities,
and exact Gaussian conditional moments at the internal RSS fitted prior variance.
It marks the posterior converged, preserving `rss_converged_upstream` and
recording `rss_convergence_reason = "single_effect_exact"`. This does not
certify a global prior-variance optimum or override PIW parameter convergence.
The public RSS iteration default is 100; the shared RSS adapter and IW are unchanged.

### 2. Select component modes and aggregate positive-variance effects

`piw_dominant_configuration()` takes each row's first maximum. The ordered
mode may contain repeated indices. Exactly zero fitted prior variances are
excluded from the active support; no small-positive-variance threshold is
used in the likelihood calculation. `selected_component_gamma` retains all
component modes, while `selected_gamma` lists the unique positive-variance
locations and `selected_active_L` records their count.

At each unique variant, the conditional posterior means and variances sum.
They are conditional on the chosen configuration, so there are no alpha
multipliers. The active likelihood expectation uses these moments, but
`sum(fit$KL)` retains the original L-component variational KL. Aggregating
this penalty as well would define a different approximation.

An empty active set has active log likelihood zero and a J-dimensional
inactive Student-t density. Unlike the normal working likelihood, that
Student-t likelihood still depends on eta0. The candidate count L remains
the label of the original RSS fit throughout comparison and tie-breaking.

### 3. Cache the conditional likelihood calculations

R0 is decomposed once across candidates; each unique active block is
decomposed once. `piw_reference_summary()` obtains the active quadratic,
conditional residual, conditional log determinant, and their lambda
derivatives from these spectra. Each subsequent evaluation costs
O(J + selected_active_L), with no repeated matrix factorization or RSS fit.
The normal-profile and joint t methods share these calculations.

### 4. Estimate lambda and eta0

`piw_optimize_parameters()` dispatches on `parameter_method` and returns a
common optimization record. The public and internal default is `"normal"`.
Both methods evaluate the final inactive Student-t density at their fitted
parameters; changing the estimation criterion does not change the definition
of the candidate score.

With `"normal"`, `piw_optimize_normal()` runs a bounded one-dimensional search
in lambda. `piw_normal_profile()` gives the analytic eta0 maximizer at each
lambda, including the infinite-concentration sampling-variance boundary.
The profile has no imposed positive eta0 lower bound: `eta0_min` is ignored and recorded
as `NA` for this method. Fixing eta0 uses the fixed-eta normal likelihood;
fixing lambda bypasses its numerical search. Fixed values remain exact.

If the active quadratic is zero, the normal likelihood is independent of
eta0. The convention is `Inf`, with `eta0_identifiable = FALSE` and status
`unidentifiable` unless eta0 was fixed. This is distinct from convergence:
the flat normal objective is maximized, so it does not by itself trigger a
failure. Normal convergence checks the feasible lambda derivative; eta0 is
maximized analytically (`eta0_converged = TRUE`, stationarity error zero).
These diagnostics do not claim stationarity of the t likelihood.

With `"joint_t"`, `piw_optimize_joint_t()` maximizes the normalized inactive
Student-t log likelihood. Since the active expectation and full RSS KL are
frozen, this also maximizes the candidate's approximate evidence over the
free mismatch parameters. The normal profile supplies the initial point.
The rest of this subsection describes that joint search.

Lambda stays within its requested interval. Estimated eta0 ranges from
`eta0_min` (default `1e-6`) to infinity. The optimizer uses a scaled inverse
concentration,

\[
\rho=\frac{\texttt{eta\_scale}}{\eta_0+\texttt{eta\_scale}},
\]

so infinity is represented by rho = 0. The scaling is selected from the
normal initialization and recorded with the optimization result. Both
coordinates are then scaled to unit intervals. This is a numerical
reparameterization; it adds no prior or penalty.

The search runs L-BFGS-B from several initial points, searches each boundary
face independently, includes Brent searches on one-dimensional faces, and
scores the corners. The normal initialization itself is retained among the
candidates, so the t score cannot be decreased merely by the numerical
search. Fixed parameters remove coordinates from the search and retain the
supplied value exactly; a fixed eta0 may be below the estimation bound.

`piw_t_value()` evaluates the Student-t objective and analytic lambda and
inverse-eta gradients. At large eta0, subtracting nearly equal gamma,
digamma, and likelihood terms can lose precision. A fourth-order expansion
in inverse eta avoids this cancellation when eta0 is more than 1000 times
both J and the scaled full quadratic. The expansion includes the exact
normal value and the one-sided inverse-concentration derivative at infinity.
Bernoulli polynomials give the gamma-ratio coefficients. Independent density,
finite-difference, and boundary checks cover both evaluation branches.

The returned stationarity checks use feasible directions at boundaries and
both derivatives in the interior. They are separate for lambda and eta0;
selected-fit convergence requires the selected candidate's RSS and parameter checks.
A separate `all_candidates_converged` flag checks every candidate.
A numerical optimum is not certified to be global. Lower-eta boundary
solutions explicitly report status `lower`; infinite solutions report
`infinite`. This avoids mistaking a finite numerical cap for infinity.

### 5. Score and select the candidate

The full comparison remains

```text
objective = active_loglik + inactive_loglik - KL
```

The inactive density has dimension J - selected_active_L and degrees of
freedom eta0 + selected_active_L + 2. The selected RSS posterior is retained.
`selection_tolerance` defaults to `1e-3`; the smallest original candidate L
within that distance of the highest eligible score wins. Its credible sets are
filtered using the requested purity matrix, including when only one set
is formed. The reported count can be zero.

The frozen-RSS posterior and dominant-configuration approximations remain;
the score is not guaranteed to be a variational lower bound. The normal
working log likelihood remains available as a diagnostic at the fitted
parameters. The joint search additionally retains its normal initialization.
`piw$parameter_optimizations` contains the full searches; the earlier
`piw$lambda_optimizations` name is retained as an alias.

## Reporting and diagnostics

Both methods count final credible sets in `reported_L`. The full `sets`
object retains actual component indices, posterior coverage, and purity.
`credible_sets()` returns only the variant-index vectors already stored
there. Neither the accessor nor plotting functions silently recomputes sets.

For IW, Rhat purity is computed from
`cov2cor(eta0 * Rbar + N * tcrossprod(v))`, with scaling to prevent excessively
large entries. The positive scalar E(1/omega) cancels on conversion to
correlation. The chosen matrix determines both the fallback trigger
and final filter. The field `purity_R` is stored only with `return_R = TRUE`.
In lean fits the operator computes requested blocks as needed. One failing
pair suffices to reject a diffuse set before constructing a full block.

The single-effect fallback uses an identity reference for the RSS fit:
under a one-effect model, its marginal posterior does not require the
off-diagonal LD entries. Credible-set purity still uses the selected LD matrix.
If the fallback set is impure, the posterior remains available but the final
set count is zero. Optional partitioning is off by default; any child groups
have their actual SER probability reported, not the nominal parent coverage.

`diagnostics` contains these sections:

| Field | Meaning |
|---|---|
| `selection` (PIW) | Selected L, selected convergence, and nonconverged RSS/parameter candidate lists |
| `multistart` (IW) | Per-start history, selected initialization and pool, total iterations/runtime, and optional trajectories |
| `posterior` | IW ELBO stopping behavior; for PIW, selected/all-candidate RSS convergence and the candidate table |
| `optimizer` | Stationarity, search status, and attempts/candidate diagnostics |
| `parameters` | Value, estimated/fixed flag, and boundary/status for lambda and eta0 |
| `fallback` | Whether SER was used and whether it converged |
| `purity` | Matrix choice, coverage, threshold, exact filtering, and reported count |

The aggregate `converged` field is deliberately stricter than the underlying
RSS flag or ELBO stopping flag alone. For PIW it combines the selected RSS
and parameter convergence; `diagnostics$all_candidates_converged` checks the
whole comparison. An unconverged winner is returned with `converged = FALSE`.
For IW a successful fallback cannot hide an unconverged core approximation.

## Dependency boundary

Runtime fitting, reporting, tests and vignette builds do not require susieR.
`piw-susie-ss.R` implements the fixed-residual-variance, unstandardized Gaussian
IBSS subset used by PIW. `internal-ser.R` supplies closed-form SER moments and
one-dimensional marginal-likelihood estimation of V; the IW fallback needs no
LD matrix. `internal-reporting.R` calculates PIPs and exact credible-set purity.
The package retains susie-compatible posterior fields and its own S3 methods.

The compatibility target is the previously used susieR 0.16.6 implementation.
It is a numerical reference, not a runtime dependency. Frozen reference fixtures
cover posteriors, KL penalties, ELBO trajectories, convergence, PIW scores and
selection, and all three IW purity modes. The internal fitter does not expose
upstream options such as residual-variance estimation, refinement or mixtures.

PIPs and sets exclude components with V <= 1e-9. RSS fitting trims V < 1e-9
after convergence, preserving the former distinction at the exact threshold.
Single-iteration RSS fits remain marked unconverged; PIW's existing exact-SER
validation may subsequently certify its L = 1 candidate. IW preserves its
existing fallback convergence diagnostics.

### Prior weights

To preserve existing results, Gaussian Bayes factors use
`log(prior_weights + sqrt(.Machine$double.eps))`, matching the prior numerical
stabilization. Thus zero weights in PIW are not hard exclusions. Prior variance
optimization uses Brent search over log(V) in [-30, 15], compares against the
initial value and the null V = 0. This rule is explicit and no longer changes
with an installed upstream package version.

## Tests and reproducibility

| Test file | What it verifies |
|---|---|
| `test-piw-fit.R` | Ordered modes against enumeration; Schur complements; normal initialization; Student-t scores; exact RSS call counts; selection and failures |
| `test-piw-parameter-method.R` | Default and explicit method selection, analytic profiling end to end, fixed parameters, unidentified concentration, and failure diagnostics |
| `test-piw-optimization.R` | Aggregated moments versus original effects; null components; joint gradients and infinity; independent dense optimizer benchmarks |
| `test-iw-bins.R` | Scalar equivalence, analytic gradients, posterior moments, null rotations, fixed and estimated weights, diagnostics and purity |
| `test-iw-fit.R`, `test-iw-gig.R` | First-sweep initialization and objectives against saved reference values; spectral moments; continuous optimization against saved dense benchmarks; independent GIG quadrature |
| `test-iw-multistart.R` | Independent starts against explicit core calls, converged selection, best nonconverged return, candidate errors, scalar/fixed behavior, and fallback ordering |
| `test-iw-spectrum-cache.R` | One decomposition per public call; fresh caches for changed LD or associations; exact cached/uncached posterior, trace and reporting comparisons; singular and invalid reference handling |
| `test-iw-piw-options.R` | Free/fixed modes, independent fixed-eta likelihoods, PIW's normal limit, large finite IW concentration, purity choices, deterministic filtering, and failure diagnostics |
| `test-internal-rss.R` | Frozen pre-removal IW/RSS/PIW references, exact SER moments, reporting thresholds, and deterministic internal fitting |
| `test-iw-piw-reporting.R` | Public wrappers, fallback, retained raw fits, zero final sets, plotting, and credible-set conversion |
| `test-iw-piw-interface.R`, `test-iw-piw-inputs.R` | Invalid-input handling, finite IW concentration domain, lambda endpoints, stable extreme-z conversion, and S3 dispatch |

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
R CMD check susieRobust_0.0.0.9000.tar.gz
```

The filename follows `Version` in `DESCRIPTION`. `--no-manual` can be passed
to `R CMD check` for checks that omit PDF manual generation; the validation
record must identify that omission. Audits record the dependency versions and
source checksums used for each result. Cross-platform checks remain part of
release preparation; rerun the reference comparisons when changing the
internal RSS, SER or reporting algorithms.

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
