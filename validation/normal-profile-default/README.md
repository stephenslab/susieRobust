# Normal-profile default and optional joint t estimation

Validated on 2026-09-15 with R 4.5.2 and susieR 0.16.6.

## Behavior

`susie_aiw()` and the internal fitter now default to `parameter_method = "normal"`.
At each lambda, eta0 is profiled analytically under the normal working model;
the constrained lambda search maximizes that normal profile. The final candidate
score uses the inactive Student-t density at the fitted pair, the same active
expectation, and the full original RSS KL. Duplicate aggregation and exact-zero
exclusion are shared by both methods.

`parameter_method = "joint_t"` retains the previous joint t search. The chosen
method is recorded in the public fit, candidate scores, and optimizer diagnostics.
Convergence is checked against the chosen estimation criterion. The `eta0_min`
bound belongs only to free joint t estimation; it is unused for normal profiling
or fixed eta0. Normal profiling records an unidentifiable eta0 when its active
quadratic is zero, uses Inf by convention, and distinguishes this from optimizer
failure. Both methods retain fixed-parameter precedence and lambda bounds.

## Validation

- **1,885 assertions passed**, zero failures, warnings, or skips. New checks
  verify that the default never calls the joint optimizer, parameters satisfy
  the normal profile equations while scores use t densities, fixed parameters
  remain exact under both methods, null support is diagnosed, and convergence
  failures propagate to public results.
- **R CMD check --no-manual: OK**, with zero errors, warnings, or notes.
  Examples and installed tests passed. This run did not build the PDF manual.
- **13 installed-package comparisons passed**: five small free/fixed joint
  cases and four saved Section 5.1 datasets evaluated with both strategies.
  The four datasets use J = 1000, panel seed 8101, true eta0 = 200 or 1000,
  and both correlation and covariance generators. All five candidate scores
  and parameter pairs, selected/reported counts, and selected PIPs were checked.
- The new default reproduces the saved aggregated normal scores within
  **4.55e-12**. Joint results match the previous public implementation exactly
  in all nine direct comparisons, including candidate parameters and scores.
- Relative to the older cached experiment, one joint candidate has eta0 differing
  by 0.001184 at eta0 about 986.875 (relative difference 1.20e-6) and lambda by
  1.10e-9, with score difference 3.64e-11. The same discrepancy occurs in the
  previous public implementation under these inputs; it is replay precision
  near an almost-flat objective, not a change introduced by method dispatch.

See `tests.log`, `R-CMD-check.log`, `installed-comparison.csv`, and
`installed-audit.log`. `package-checksums.csv` identifies the validated source,
manual pages, documentation, and tests. The full experiment was not rerun and
its outputs were not modified. Earlier audits describe their historical defaults.

## Reproduce

From the package root, run `devtools::document()` and `devtools::test()` in R.
Build the source tarball and install it into a temporary library, then run:

```sh
R CMD check --no-manual susieRobust_0.0.0.9000.tar.gz
Rscript validation/normal-profile-default/installed-audit.R /path/to/test-library /path/to/13-aiw-joint-t
```

The audit loads the historical source snapshot in `../file-organization/baseline-R/`
for the previous public joint implementation. The experiment supplies frozen RSS
posteriors, summary data, and saved results. Neither is a runtime or ordinary-test
dependency. This validation directory is excluded from the source package.
