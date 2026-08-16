# Contributing

Contributions that improve correctness, interoperability, tests, or reporting
are welcome.

1. Open an issue describing the failure mode or proposed behavior.
2. Add the smallest synthetic example that reproduces the problem.
3. Add or update a base R test in `tests/run-base-tests.R`.
4. Keep functions dependency-light and non-destructive.
5. Run `Rscript tests/run-base-tests.R` and `R CMD check --no-manual`.

Do not commit patient-level data, controlled-access summary statistics,
unpublished manuscripts, credentials, or personal contact information.

