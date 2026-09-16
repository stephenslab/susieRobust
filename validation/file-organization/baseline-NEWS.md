# susieRobust 0.0.0.9000

* Estimate AIW lambda and eta0 jointly from the inactive Student-t likelihood.
  Include the exact infinite-concentration boundary, a configurable positive
  `eta0_min`, and separate diagnostics for both parameters.
* Allow repeated component modes, aggregate their conditional moments, and
  exclude exactly zero prior variances from the active block. Preserve the
  full original RSS KL and report both component and unique-active counts.
* Handle empty active sets with their full inactive t likelihood and add
  independent gradient, density, aggregation, and optimizer checks.

* Require positive finite `eta0_fixed` in `susie_iw()` and remove its
  infinite-concentration inference branches. Use SuSiE-RSS for that limit.
  AIW retains its infinite-concentration parameter option. Finite IW inference
  is unchanged.
* Introduce `susie_iw()` and `susie_aiw()` with a package namespace and
  focused files for algorithms, parameters, inputs, numerics, and reporting.
* Preserve continuous bounded parameter estimation, fixed lambda/eta0
  options, exact purity filtering, and structured convergence diagnostics.
* Add documented `credible_sets()`, `summarize_fit()`, `plot_pip()`, and
  `plot_comparison()` functions, plus registered `print`, `summary`, and
  `plot` methods for public fits.
* Remove research-version identifiers and unused historical calibration
  aliases from the package interface. The canonical concentration is `eta0`;
  summaries use the column names `eta0` and `lambda`.
* Validate reference symmetry and unit diagonal consistently, reject invalid
  summary-vector types and iteration controls, and protect IW's z conversion
  against overflow for extreme finite inputs.
* Move tests into `testthat`, replace external source dependencies with
  reference fixtures, and add independent GIG quadrature checks and package
  interface tests.
