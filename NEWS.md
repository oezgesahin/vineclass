# vineclass 1.1.0

* `vineclass()` gains `selcrit` to choose the criterion for pair copula family selection (default "aic").
* For mixed data, the vine structure is now selected by `GaussVineMST()` as intended; before, the structure from `rvinecopulib::vinecop()` was used.
* `GaussVineMST()` no longer fails for zero or near-zero correlations.
* `vineclass()` and `test_vineclass()` handle missing marginal densities in the same way.
* `vWcor()` no longer prints a note from `psych::polychoric()`.
* `vineclass()` estimates class priors from the learning data unless `class_priors` is given, and `test_vineclass()` uses the stored priors.

# vineclass 1.0.0

* Initial submission.
