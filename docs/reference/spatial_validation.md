# Spatially Blocked Bandwidth Selection and Prediction

Choose geographic and elastic bandwidths on spatial training blocks and
produce held-out predictions or descriptive coefficient fits.

## Usage

``` r
spatial_blocks(coords, k)
tune_bandwidth(X, y, dg, de, coords, train, method, validation,
               heartbeat = function() NULL)
nested_cv(X, y, distances, coords, validation, heartbeat = function() NULL,
           methods = c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF"))
full_local_maps(X, y, distances, coords, validation,
                heartbeat = function() NULL)
```

## Arguments

- coords:

  Numeric two-column planar coordinates, in consistent units, ordered
  with the design matrix. Use projected coordinates for county blocking.

- k:

  Number of blocks, at least two; at least twice this many rows are
  required.

- X, y:

  Complete numeric design matrix and finite scalar responses. Include an
  intercept explicitly in `X` if desired.

- dg, de:

  Square geographic and functional distance matrices in design order.

- train:

  Training row indices, excluding all outer test observations.

- method:

  One of `"OLS"`, `"GWR"`, `"Elastic"` or `"GEWR"`.

- methods:

  Subset of the six listed comparison methods.

- distances:

  List of matrices `geo`, `elastic`, `l2`, and `srsf`, normally returned
  by `distance_matrices`.

- validation:

  List with `outer_folds`, `inner_folds`, `grid_size`, two
  `grid_quantiles`, `grid_expansions`, `buffer_km`, `min_ess`,
  `ess_per_parameter`, and `rank_tolerance`. `outer_folds` is used by
  `nested_cv` only.

- heartbeat:

  Optional callback invoked during fitting and tuning.

## Details

Blocks are formed by deterministic recursive geographic bisection
without responses or trajectories. Bandwidths are selected by pooled
inner-block MSE. Candidate ranges use positive pair distances in the
outer training sample: log-spaced finite values between the specified
quantiles plus infinity. Boundary extensions halve or double selected
extreme finite bandwidths up to `grid_expansions` times. Exact ties
prefer less localization.

`buffer_km` excludes training observations near held-out observations
using geographic distances, so its unit must match `dg`. The default
county workflow uses kilometres; a simulation with other coordinate
units must use the corresponding distance units for buffers.

Invalid inner predictions make a candidate score infinite. Failure
counts and minimum ESS/training counts remain in the CV surface. If no
candidate is valid, outer predictions are explicitly unavailable.
Scoring never uses a favourable subset of predictions.

`GeoL2` and `GeoSRSF` use the same product weighting with unaligned
curve and SRSF distances, respectively. `full_local_maps` tunes and fits
OLS, GWR, Elastic and GEWR on all observations, including each focal
observation. These are descriptive coefficient fits, not held-out
scores.

## Value

`spatial_blocks` returns integer block labels. `tune_bandwidth` returns
`hg`, `he`, `score`, `valid`, `surface`, and `inner_folds`. `nested_cv`
returns `predictions`, `metrics`, `bandwidths`, `surfaces`,
`inner_folds`, and `outer_folds`. `full_local_maps` returns a named list
of four methods, each with `fit` and `tuning` components.

## See also

[`predict_local`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md),
[`distance_matrices`](https://byuzbasi.github.io/sfnreg/reference/distance_matrices.md)
