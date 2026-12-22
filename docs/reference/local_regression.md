# Gaussian Product Weights and Unpenalized Local Regression

Combine geographic and elastic distances into Gaussian weights, fit
local scalar regressions, and evaluate prediction errors.

## Usage

``` r
kernel_weights(dg, de, hg, he)
local_fit(X, y, w, x0, min_ess = 0, rank_tolerance = 1e-10)
predict_local(X, y, dg, de, train, test, hg, he, validation)
prediction_metrics(y, prediction)
```

## Arguments

- dg, de:

  Geographic and elastic distances: finite, nonnegative vectors for
  `kernel_weights`; square matrices indexed in the same observation
  order as `X` for `predict_local`.

- hg, he:

  Positive geographic and elastic bandwidths in their respective
  distance units, or `Inf`.

- X:

  Complete numeric design matrix. Include the intercept explicitly if
  desired.

- y:

  Finite numeric response vector in design-row order.

- w:

  Finite nonnegative weight vector with at least one positive entry.

- x0:

  Numeric design row at the prediction target, including any intercept.

- min_ess:

  Nonnegative minimum effective sample size.

- rank_tolerance:

  Relative singular-value tolerance, strictly between 0 and 1.

- train, test:

  Nonempty vectors of distinct, finite, integer-valued row indices,
  using R's one-based convention. Order is retained. The two vectors may
  overlap for descriptive fitting, but predictive holdouts must be
  disjoint.

- validation:

  List containing `min_ess`, `ess_per_parameter`, and `rank_tolerance`.
  The effective threshold is the larger of `min_ess` and
  `ess_per_parameter` times the design column count.

- prediction:

  Numeric predictions in the same order as `y`.

## Details

The product kernel exponent is minus one half of the sum of the two
squared distance-to-bandwidth ratios. Infinite bandwidth contributes
zero to this sum. Weights are divided by their maximum to prevent
exponential underflow of the entire neighbourhood; they are proportional
to the Gaussian weights, not necessarily their unscaled values. No
mixing parameter is introduced.

WLS uses full-rank SVD of a weighted, numerically column-scaled design.
Reported coefficients are returned to the original covariate units.
Weight rescaling preserves this solution and prevents overflow in weight
sums. ESS is the squared weight sum divided by the sum of squared
weights; it measures concentration, not independence-adjusted
information. Condition numbers refer to the unit-column-norm weighted
design. Rank failure does not trigger ridge or pseudoinverse fitting.

For prediction metrics, any nonfinite prediction makes all three scores
unavailable; failures are not dropped. R-squared uses pooled squared
errors and deviations of `y` from its pooled mean. It may be negative
and is undefined for a constant response.

## Value

`kernel_weights` returns a vector whose maximum is one. `local_fit`
returns `prediction`, `coefficients`, `ess`, `condition`, and `status`.
Status is `"ok"`, `"low_ess"`, `"rank_deficient"`, or
`"invalid_weights"`; failed fits have missing coefficients and
predictions. `predict_local` returns the same fields, with one row of
the coefficient matrix and one entry per target in the others.
`prediction_metrics` returns a one-row data frame with `n`, `RMSE`,
`MAE`, `R2`, and `failures`.

## See also

[`nested_cv`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md)
