# Package validation

The maintained test suite is in `tests/testthat`. It covers IW likelihoods,
optimization, convergence, reporting, and the public interface. Run
`testthat::test_local()` from the package root.

- [IW reference comparisons](compare-iw.R) check SER and IW fits against the
  historical implementation at `46973a3` and reporting against susieR 0.16.6.
  Run `Rscript validation/compare-iw.R` from a checkout with full Git history.
- [Shared IW spectrum audit](iw-spectrum-cache/README.md): historical runtime
  and equivalence checks for cached eigendecompositions.
- [IW initialization audit](iw-multistart/README.md): historical multiple-start
  selection checks.

`create-iw-reference.R` regenerates `tests/testthat/fixtures/iw-reference.rds`
from an explicitly supplied independent source. Ordinary tests only read the
fixture; they do not depend on external research scripts.

For historical PIW and internal RSS validation scripts and results, see
[the archived validation directory](https://github.com/stephenslab/susieRobust/tree/pre-piw-removal/validation).
