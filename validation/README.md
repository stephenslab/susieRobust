# Package validation

The maintained test suite is in `tests/testthat`. It covers IW and PIW
likelihoods, optimization, model selection, convergence, reporting, and the
public interface. Run it with `testthat::test_local()` from the package root.

- [PIW interface cleanup](piw-api-cleanup/README.md): numerical comparison with
  the preceding package version and checks of the canonical interface.
- [Shared IW spectrum audit](iw-spectrum-cache/README.md): historical runtime
  and equivalence checks for cached eigendecompositions.
- [IW initialization audit](iw-multistart/README.md): historical multiple-start
  selection checks.

`create-iw-reference.R` regenerates `tests/testthat/fixtures/iw-reference.rds`
from an explicitly supplied independent source. Ordinary tests only read the
fixture; they do not depend on external research scripts.

Obsolete source snapshots and test transcripts were removed from this working
tree during the PIW naming cleanup. Their original contents remain in Git
history at commit `698be091de49547c50eb552a0c8e022f84433d68`.
