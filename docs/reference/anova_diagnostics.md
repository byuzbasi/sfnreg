# Conditional Full-Sample ANOVA Components for Local Regression

Compute the fitted-value smoother trace, effective residual degrees of
freedom, residual sum of squares, and descriptive comparisons for OLS,
GWR, elastic-only regression, and GEWR on one sample.

## Usage

``` r
smoother_diagnostics(X, y, distances, hg, he, validation)
anova_diagnostics(X, y, distances, maps, validation)
```

## Arguments

- X:

  Complete numeric design matrix with an explicit intercept if desired.

- y:

  Finite numeric response vector in the row order of `X`.

- distances:

  List with square `geo` and `elastic` distance matrices in the same
  county order as `X`.

- hg, he:

  Positive geographic and elastic bandwidths, or `Inf`.

- validation:

  List with `min_ess`, `ess_per_parameter`, and `rank_tolerance`, as
  used by `predict_local`.

- maps:

  Saved full-sample fits and tuning records for `OLS`, `GWR`, `Elastic`,
  and `GEWR`, as returned by `full_local_maps`.

## Details

For fixed bandwidths and full-rank local fits, the fitted responses
equal \\S Y\\ for a linear smoother \\S\\. Its residual effective
degrees of freedom are
\\n-2\operatorname{tr}(S)+\operatorname{tr}(S^\top S)\\. The
implementation computes the row contributions using the same scaled SVD
as local fitting without storing the entire smoother matrix.

The bandwidths in `maps` were selected using the response. The degrees
of freedom condition on those bandwidths and do not account for
selection. Spatially correlated errors and non-idempotent smoothers also
prevent an automatic classical F reference distribution. These functions
do not report inferential F or p-values. Their RSS values are
full-sample residual sums of squares, not held-out cross-validation
errors.

Inputs must be real and finite. Distance matrices must have the sample's
dimensions, nonnegative entries, a zero diagonal, and symmetry within
the existing numerical tolerance. When observation labels are supplied
on design rows, the response, or distance axes, they must be unique and
match in order. Unlabelled inputs rely on the caller's common row order;
no observations are reordered or removed. Saved OLS fits require both
bandwidths infinite, GWR requires the elastic bandwidth infinite, and
elastic-only regression requires the geographic bandwidth infinite.
Positive infinite values are accepted.

## Value

`smoother_diagnostics` returns the local-fit diagnostics, RSS, smoother
traces, effective model and residual degrees of freedom, and mean
square. `anova_diagnostics` returns model and pairwise-comparison data
frames together with per-observation smoother diagnostics. All four
models must have successful local fits on the same sample.

## See also

[`full_local_maps`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md),
[`predict_local`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
