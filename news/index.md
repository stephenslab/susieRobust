# Changelog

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

- Rename the public fitting function to
  [`susie_piw()`](https://stephenslab.github.io/susieRobust/reference/susie_piw.md)
  (SuSiE-PIW), with print, summary, and plot methods for `susie_piw`
  objects. Retain
  [`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
  and the `$aiw` field as compatibility aliases; `$piw` is the new
  candidate-detail field.

- Add `selection = "converged"` (the new default for both names) and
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

- Consolidate AIW into four modules and use one shared RSS adapter for
  AIW candidates and IW single-effect fallback. Validate summary data
  once and pass normalized settings to the internal AIW loop. Preserve
  fitting, scoring, purity, and diagnostic behavior; internal AIW call
  metadata now records the original public invocation.

- Continue AIW scoring and selection when an RSS candidate fails to
  converge, retaining its final iterate and warning instead of aborting.
  Invalid fits and non-finite scores remain errors. AIW `converged` now
  describes the selected candidate;
  `diagnostics$all_candidates_converged` preserves the all-candidate
  check. Record failed candidate indices and final RSS ELBO changes.
  Unconverged winners are returned with `converged = FALSE`.

- Support CRAN susieR 0.14.2 and declare it as the minimum dependency
  version. Defer preliminary RSS credible-set calculation to final exact
  reporting, avoiding random purity subsampling in older upstream
  versions. Explicitly retain PIPs on candidate fits. The fitted
  posterior and final purity rule are unchanged.

- Make normal-profile parameter estimation the default for
  [`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md).
  Set `parameter_method = "joint_t"` to retain joint Student-t
  optimization. Both options use the inactive Student-t density for
  candidate scoring and preserve duplicate aggregation, zero-variance
  exclusion, fixed parameters, and lambda bounds. Record the method and
  criterion-specific convergence.

- Restrict `eta0_min` to joint t estimation; the normal profile keeps
  its analytic concentration estimate and reports unidentifiable cases
  explicitly.

- Separate public interfaces, fitting loops, mathematical likelihoods,
  optimizers, and result assembly. Group implementation modules under
  `iw-` and `aiw-`, with `iw-aiw-` for shared code. Standardize internal
  names; preserve exported functions, defaults, and result schemas.

- Use one Wald z-score conversion for both methods and document
  agreement with the known-sample-size susieR adjustment. Extreme finite
  inputs retain overflow protection. Ordinary AIW z conversion may
  differ at roundoff level.

- Estimate AIW lambda and eta0 jointly from the inactive Student-t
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
  SuSiE-RSS for that limit. AIW retains its infinite-concentration
  parameter option. Finite IW inference is unchanged.

- Introduce
  [`susie_iw()`](https://stephenslab.github.io/susieRobust/reference/susie_iw.md)
  and
  [`susie_aiw()`](https://stephenslab.github.io/susieRobust/reference/susie_aiw.md)
  with a package namespace and focused files for algorithms, parameters,
  inputs, numerics, and reporting.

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
