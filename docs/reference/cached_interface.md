# Explicit Cached Bandwidth Scoring and Local Prediction

Prepare response-independent SVD factors once, score a supplied
bandwidth grid in compiled batches, and predict at specified target
rows.

## Usage

``` r
prepare_gewr_cache(X, dg, de, train, folds, grid, validation,
                   targets = train, memory_mb = 512)
tune_bandwidth_cached(cache, y, heartbeat = function() NULL)
predict_gewr_cached(cache, y, tuning)
gewr_cache_info(cache)
```

## Arguments

- X:

  Complete numeric design matrix, including the intercept if desired.

- dg, de:

  Finite nonnegative square geographic and elastic distance matrices in
  the row order of X. The helper does not compute or change distances.

- train, targets:

  Distinct positive integer row indices within each vector.
  Training/target overlap is allowed for descriptive full-data fits.

- folds:

  One nonmissing label per training row, defining at least two
  preselected inner folds. Target responses are never used in scoring.

- grid:

  Data frame of distinct positive `hg` and `he` pairs. Infinity is
  allowed. No candidates are added or expanded automatically.

- validation:

  List containing `min_ess`, `ess_per_parameter`, `rank_tolerance` and
  `buffer_km`. The effective support threshold is the larger of min_ess
  and ess_per_parameter times the number of design columns.

- memory_mb:

  Cap for native cached numeric storage, in MiB. R objects and temporary
  process overhead require additional memory.

- cache:

  Process-local object returned by `prepare_gewr_cache`.

- y:

  Finite numeric response vector in the row order of X.

- heartbeat:

  Callback invoked once per scored candidate.

- tuning:

  Result returned by `tune_bandwidth_cached`.

## Details

The existing `tune_bandwidth` and `predict_local` APIs are unchanged.
The new interface is an explicit alternative for a fixed design,
supplied grid, inner folds and support settings. Scoring uses pooled
held-out MSE. Exact ties prefer more infinite bandwidths, then larger
geographic and elastic bandwidths, matching the legacy selection rule. A
failed held-out prediction makes MSE infinite. Buffer distances have the
same units as `dg` and `hg`.

The cache does not select an outer evaluation design, standardize
covariates, normalize SRSFs, change the kernel, introduce a penalty, or
estimate uncertainty. Low-ESS or rank-deficient local systems retain
their diagnostic statuses. An inner fold with fewer remaining training
rows than design columns is rejected at preparation. Native factors for
the supplied full-training/target pairs are also prepared once. This
increases initial memory and preparation work.

Rebuild the cache in each R session and worker. Native external pointers
cannot be restored by `readRDS`. Save the input matrices, folds, grid
and settings to reconstruct it. Changing any of these inputs requires a
new cache. The scalar response may change when these
response-independent inputs stay fixed. This interface does not check a
claim of statistical independence.

## Value

Preparation returns a locked environment with process-local native
factors and input metadata. Cached tuning returns `hg`, `he`, `score`,
`valid`, `surface` and `inner_folds`, matching the legacy fields.
Prediction returns local predictions, coefficients, ESS, condition
numbers and statuses. Metadata reports native numeric bytes, prepared
groups and SVD counts; it does not report total process memory.

## See also

[`tune_bandwidth`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md),
[`predict_local`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
