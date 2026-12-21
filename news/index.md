# Changelog

## susieRobust (development version)

- Return one log Bayes factor per single effect in `susie_iw()$lbf`. The
  full IW vector remains in `raw_fit$lbf` after SER fallback
  ([\#1](https://github.com/stephenslab/susieRobust/issues/1)).
- Fix inaccurate
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
  objective values at large `eta0`. Centering and rescaling the integral
  avoids Bessel overflow and resolves narrow peaks.

## susieRobust 0.0.0.9015

- Replace `coalescent_example` with the exact manuscript Figure 1
  dataset: 1,000 SNPs, three causal variants, and 1% local heritability.
  Update the generation recipe, data help, and getting-started vignette;
  compute the vignette CS counts from its fitted results.

- Evaluate the IW null-likelihood Gamma ratio with
  [`lbeta()`](https://rdrr.io/r/base/Special.html) throughout the
  parameter range to avoid cancellation in large-eta0 optimizer
  gradients. Keep the default eta0 upper bound at 1e8 and the
  convergence criteria unchanged.

- Restore the full 1e8 range in the IW convergence regression test and
  check likelihood values and finite-difference gradients against an
  independent finite-product reference.

## susieRobust 0.0.0.9014

- Accept a full precomputed `R0_eigen` in
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md),
  including zero eigenvalues. Recompute the association-vector
  projection for every call. Optional `check_R0_eigen` probes check
  consistency without a dense matrix reconstruction or another
  eigendecomposition.
- Add `diagnostics$timing` with complete call time, eigendecomposition
  time, projection time, and total time excluding eigendecomposition.
  Keep the existing multistart timing fields and their meanings
  unchanged.
- Increase the default IW iteration limit to 200 per initialization.

## susieRobust 0.0.0.9013

- Replace `coalescent_example` with a 500-SNP shared-growth simulation:
  T = 200 generations, two causal variants, and 0.5% local heritability.
  Use the original seed-4 architecture to illustrate extra RSS credible
  sets under reference-LD mismatch, with legends placed on the left.
- Simplify the getting-started vignette to LD, marginal associations,
  and four RSS/IW PIP panels using
  [`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)
  and base R `mfrow`.
- Use
  [`susieR::susie_ss()`](https://rdrr.io/pkg/susieR/man/susie_ss.html)
  with `XtX = N * R` and `Xty = N * v` for the vignette RSS benchmark,
  with susieR listed only in `Suggests`; fitting with susieRobust still
  does not require susieR.
- Allow PIP legends to be repositioned with `legend_position`.
- Show the RSS benchmark fitting code and simplify the front page to IW.

## susieRobust 0.0.0.9012

- Remove the susieR dependency. Compute PIPs and exact credible-set
  purity internally, estimate the SER fallback prior variance without a
  dense identity matrix, and fit PIW RSS candidates with the internal
  `piw_susie_ss()` engine. Preserve the fixed-residual-variance behavior
  of susieR 0.16.6, including prior-weight stabilization and
  null-component handling.
- Build the getting-started RSS comparisons using the internal fitter;
  no external susieR version is required for documentation builds.

## susieRobust 0.0.0.9008

- Use structured reference/identity/rank-one products in IW updates.
  Cache reference products across the effect sweep and reuse them in
  posterior quadratic moments. Construct fitted dense matrices only for
  the selected fit with `return_R = TRUE`; purity checks otherwise
  evaluate set blocks. The model, optimization settings, and convergence
  criteria are unchanged.

- Remove former PIW function, result-field, and S3-class aliases. Use
  [`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md),
  `fit$piw`, and the `susie_piw` / `piw_fit` classes. Rename internal
  functions, source files, and tests to PIW consistently. This is a
  breaking interface cleanup; numerical fitting and model selection are
  unchanged. Historical validation snapshots remain in Git history.

- Reduce the default SuSiE-IW limit from 200 to 100 outer iterations per
  initialization. Keep the public interface, fitting core, and input
  helper defaults consistent. Explicit `max_iter` values remain
  supported; tolerance, initializations, selection, and convergence
  reporting are unchanged.

## susieRobust 0.0.0.9005

- Use the 23-color palette from
  [`susieR::susie_plot()`](https://rdrr.io/pkg/susieR/man/susie_plots.html)
  as the default for
  [`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md)
  and plots that call it. Colors are assigned in reported CS order and
  repeat only after 23 sets. Custom palettes retain their behavior.

## susieRobust 0.0.0.9004

- Compute the reference LD eigendecomposition and projected summary
  statistics once per
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
  call and reuse them across independent initializations. Candidate
  optimization and selection are unchanged for explicit starts. Record
  shared setup time in
  `diagnostics$multistart$spectrum_elapsed_seconds`; total core runtime
  includes this setup, while per-start times exclude it.
- Change the default initial concentrations to
  `c(100, 1000, 5000, 10000)`. Keep the relative ELBO tolerance at
  `1e-4` and the limit at 200 iterations per start. Explicit scalar
  initializations and fixed parameters still run once.

## susieRobust 0.0.0.9003

- Default SuSiE-IW to independent initial concentrations
  `c(50, 1000, 5000, 10000)`, relative ELBO tolerance `1e-4`, and 200
  iterations per initialization. Select the highest finite core ELBO
  among fits passing both convergence checks. If none converges, warn
  and return the highest-ELBO finite fit with `converged = FALSE`.
- A scalar initialization or fixed eta0 runs once. Reporting and SER
  fallback occur after selection and cannot conceal core nonconvergence.
  Record every candidate’s parameters, ELBO, convergence, runtime, and
  selection in `diagnostics$multistart`, with per-start traces when
  `track_fit = TRUE`.
- Remove the restart policy, `restart_on_nonconvergence`,
  `max_restarts`, and `diagnostics$restart`. Calls using the removed
  arguments must be updated.

## susieRobust 0.0.0.9002

- Initialize SuSiE-IW at `eta0_init = 10000` and tighten its relative
  ELBO tolerance to `tol = 1e-6`. Keep the public interface, fitting
  core, and input helper defaults consistent. Explicit parameter
  settings remain supported.

- Default PIW RSS candidates to 100 iterations. Validate exact
  single-effect posterior moments for L = 1 and recognize RSS
  convergence even after one iteration, retaining the upstream
  convergence flag and verification reason. PIW parameter-convergence
  checks remain separate.

- Adopt the public name
  [`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md)
  (SuSiE-PIW), with print, summary, and plot methods for `susie_piw`
  objects and candidate details under `$piw`.

- Add `selection = "converged"` (the new default) and
  `selection = "all"` (the previous rule). Eligibility depends on RSS
  convergence only; parameter convergence remains a separate diagnostic.
  Retain every candidate score and fit, expose eligibility in the score
  table and selection diagnostics, and error if the eligible pool is
  empty. Apply the existing score tolerance within the eligible pool.

## susieRobust 0.0.0.9001

- Change the default
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
  initialization from `eta0_init = 100` to `eta0_init = 1000`. Explicit
  starting values and fixed eta0 values are unchanged.

## susieRobust 0.0.0.9000

- Consolidate PIW into four modules and use one shared RSS adapter for
  PIW candidates and IW single-effect fallback. Validate summary data
  once and pass normalized settings to the internal PIW loop. Preserve
  fitting, scoring, purity, and diagnostic behavior; internal PIW call
  metadata now records the original public invocation.

- Continue PIW scoring and selection when an RSS candidate fails to
  converge, retaining its final iterate and warning instead of aborting.
  Invalid fits and non-finite scores remain errors. PIW `converged` now
  describes the selected candidate;
  `diagnostics$all_candidates_converged` preserves the all-candidate
  check. Record failed candidate indices and final RSS ELBO changes.
  Unconverged winners are returned with `converged = FALSE`.

- Support CRAN susieR 0.14.2 and declare it as the minimum dependency
  version. Defer preliminary RSS credible-set calculation to final exact
  reporting, avoiding random purity subsampling in older upstream
  versions. Explicitly retain PIPs on candidate fits. The fitted
  posterior and final purity rule are unchanged.

- Make normal-profile parameter estimation the default for the PIW
  method. Set `parameter_method = "joint_t"` to retain joint Student-t
  optimization. Both options use the inactive Student-t density for
  candidate scoring and preserve duplicate aggregation, zero-variance
  exclusion, fixed parameters, and lambda bounds. Record the method and
  criterion-specific convergence.

- Restrict `eta0_min` to joint t estimation; the normal profile keeps
  its analytic concentration estimate and reports unidentifiable cases
  explicitly.

- Separate public interfaces, fitting loops, mathematical likelihoods,
  optimizers, and result assembly. Group implementation modules under
  `iw-` and `piw-`, with `iw-piw-` for shared code. Standardize internal
  names; preserve exported functions, defaults, and result schemas.

- Use one Wald z-score conversion for both methods and document
  agreement with the known-sample-size susieR adjustment. Extreme finite
  inputs retain overflow protection. Ordinary PIW z conversion may
  differ at roundoff level.

- Estimate PIW lambda and eta0 jointly from the inactive Student-t
  likelihood. Include the exact infinite-concentration boundary, a
  configurable positive `eta0_min`, and separate diagnostics for both
  parameters.

- Allow repeated component modes, aggregate their conditional moments,
  and exclude exactly zero prior variances from the active block.
  Preserve the full original RSS KL and report both component and
  unique-active counts.

- Handle empty active sets with their full inactive t likelihood and add
  independent gradient, density, aggregation, and optimizer checks.

- Require positive finite `eta0_fixed` in
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
  and remove its infinite-concentration inference branches. Use
  SuSiE-RSS for that limit. PIW retains its infinite-concentration
  parameter option. Finite IW inference is unchanged.

- Introduce the two fitting methods with a package namespace and focused
  files for algorithms, parameters, inputs, numerics, and reporting.

- Preserve continuous bounded parameter estimation, fixed lambda/eta0
  options, exact purity filtering, and structured convergence
  diagnostics.

- Add documented
  [`credible_sets()`](https://stephenslab.github.io/susieRobust/reference/credible_sets.md),
  [`summarize_fit()`](https://stephenslab.github.io/susieRobust/reference/summarize_fit.md),
  [`plot_pip()`](https://stephenslab.github.io/susieRobust/reference/plot_pip.md),
  and
  [`plot_comparison()`](https://stephenslab.github.io/susieRobust/reference/plot_comparison.md)
  functions, plus registered `print`, `summary`, and `plot` methods for
  public fits.

- Remove research-version identifiers and unused historical calibration
  aliases from the package interface. The canonical concentration is
  `eta0`; summaries use the column names `eta0` and `lambda`.

- Validate reference symmetry and unit diagonal consistently, reject
  invalid summary-vector types and iteration controls, and protect IW’s
  z conversion against overflow for extreme finite inputs.

- Move tests into `testthat`, replace external source dependencies with
  reference fixtures, and add independent GIG quadrature checks and
  package interface tests.
