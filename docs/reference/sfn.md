# Spatial-functional neighborhoods for local regression

SFN-Auto selects between direct curve distance (SFN-L2) and aligned
amplitude distance (SFN-Elastic) by blocked training error. Inputs for
prediction include covariates and curve information at the intended
targets. No outer resampling scheme is generated.

## Usage

``` r
sfn_prepare(X, coords = NULL, curves = NULL, folds, min_ess,
  method = c("auto", "l2", "elastic"), distances = NULL,
  train = seq_len(nrow(X)), targets = train, memory_mb = 512)

sfn_fit(y, X = NULL, coords = NULL, curves = NULL,
  method = c("auto", "l2", "elastic"), folds = NULL, min_ess = NULL,
  distances = NULL, train = NULL, targets = NULL, memory_mb = 512,
  prepared = NULL)

sfn_select(l2, elastic)

sfn_diagnostics(object)

# S3 method for class 'sfn_fit'
predict(object, newdata = NULL, ...)

# S3 method for class 'sfn_fit'
summary(object, ...)

# S3 method for class 'sfn_fit'
print(x, ...)

# S3 method for class 'summary.sfn_fit'
print(x, ...)

# S3 method for class 'sfn_fit'
plot(x, which = c("scores", "coefficients", "curves"),
  coords = NULL, term = 1L, curves = NULL, ...)
```

## Arguments

- X:

  Numeric matrix of site rows, including any desired intercept. No
  column is added. Keep sites in the same order across inputs.

- y:

  One numeric value per row of `X`. Training entries must be finite. All
  other entries are ignored and may be missing.

- coords:

  Longitude and latitude in degrees, one row per site. For the
  coefficient plot supply two coordinates per target, in target order.

- curves:

  Complete, regularly spaced samples, with one site per column. Raw
  input uses smoothing splines with 10 degrees of freedom on a 51-point
  evaluation grid. Provide sufficient distinct time points for that
  specification. The curve plot displays the supplied matrix.

- folds:

  Inner validation group labels in training order, at least two groups.
  Each group is held out once. Required unless using a cache.

- min_ess:

  Required positive effective sample size threshold for inner and target
  predictions. Supply the study-specific value.

- method:

  Use `"auto"` to compare both representations by inner MSE, or fix the
  representation with `"l2"` or `"elastic"`.

- distances:

  Alternative to `coords` and `curves`. A list of symmetric nonnegative
  site-by-site matrices with zero diagonals. Supply `geo` (km) and `l2`
  and/or `elastic` as needed. Auto requires both. These must be
  distances, not squared distances.

- train, targets:

  Unique one-based row indices. For prediction use disjoint sets. The
  default uses all rows for training and the same rows as targets,
  giving a descriptive full-sample map.

- memory_mb:

  Budget in MiB for native numerical storage, divided between the
  representations. Total process memory will be larger.

- prepared:

  A session-local object from `sfn_prepare`. Supply only this and `y` to
  reuse the same geometry and folds.

- l2, elastic:

  Full precision score tables with numeric geographic and functional
  bandwidths `hg`, `he`, numeric `MSE` (infinity denotes failure) and
  logical `outer_supported`. Use the same training rows, geographic
  grid, folds and targets.

- object, x:

  An SFN fit, or its summary for the summary print method.

- newdata:

  If supplied, a list with `X` and rectangular `geo` and selected
  functional distance matrices named as in `distances`, with new targets
  in rows and training sites in columns. Use identical design columns
  and distance definitions.

- which:

  Inner scores, a local coefficient map or the input curves.

- term:

  Column number or column name for the coefficient plot.

- ...:

  Graphical arguments passed to the selected plot where applicable.
  Other methods reserve these arguments for compatibility.

## Details

Each axis starts from the training distances. Eight log-spaced
bandwidths between the fifth and ninety-fifth percentiles of positive
distances are augmented by factors one quarter and one half at the low
end and two and four at the high end, plus infinity. Duplicates are
removed. An infinite bandwidth removes that source of localization. The
geographic-only boundary is evaluated once in Auto. An eligible pair
must support every target and give finite predictions for all inner
holdouts. Each training row has equal weight in the pooled mean squared
prediction error (MSE).

Within a representation exact MSE ties favor more infinite bandwidths,
then larger geographic and functional bandwidths. A common boundary has
infinite functional bandwidths, the same geographic bandwidth and
consistent scores (tolerance 1e-10). The lower unrounded MSE determines
the record used, with L2 for an exact shared tie. Exact ties elsewhere
stop selection. No held-out outcomes, coefficient errors or test losses
enter this choice. If support or numerical checks fail, the function
stops without substituting a different prediction. Prediction at
additional targets uses fixed selected bandwidths. A condition number
above 30 is reported as a diagnostic.

The prepared object contains native pointers. Recreate it in each
session. The fitted object includes training covariates and responses
for prediction.

## Value

`sfn_prepare` returns a locked cache. `sfn_select` returns a list with
`choice`, `used`, row indices and scores. `sfn_fit` returns an `sfn_fit`
object with predictions, coefficients, bandwidths, selection and score
surfaces. Diagnostics include target support, conditions and cache
information. Prediction returns a numeric vector. Summary returns a
compact summary object. Print and plot return their input invisibly.

## See also

[`prepare_gewr_cache`](https://byuzbasi.github.io/sfnreg/reference/cached_interface.md),
[`prepare_curves`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)

## Examples

``` r
L <- data.frame(hg = c(20, 20), he = c(1, Inf),
                MSE = c(0.6, 0.9), outer_supported = TRUE)
E <- transform(L, MSE = c(0.5, 0.9))
sfn_select(L, E)$choice
```
