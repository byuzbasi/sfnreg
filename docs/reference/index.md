# Package index

## SFN-Auto and fixed representations

Start with sfn_fit(). Use sfn_select() to read saved training scores.

- [`sfn_prepare()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`sfn_fit()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`sfn_select()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`sfn_diagnostics()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`predict(`*`<sfn_fit>`*`)`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`summary(`*`<sfn_fit>`*`)`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`print(`*`<sfn_fit>`*`)`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`print(`*`<summary.sfn_fit>`*`)`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  [`plot(`*`<sfn_fit>`*`)`](https://byuzbasi.github.io/sfnreg/reference/sfn.md)
  : Spatial-functional neighborhoods for local regression
- [`sfnreg-package`](https://byuzbasi.github.io/sfnreg/reference/sfnreg-package.md)
  [`sfnreg`](https://byuzbasi.github.io/sfnreg/reference/sfnreg-package.md)
  : Spatial-Functional Neighborhoods for Local Regression

## Curves and locations

- [`prepare_curves()`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)
  [`trapz()`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)
  [`warp_action()`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)
  [`elastic_score()`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)
  [`elastic_pair()`](https://byuzbasi.github.io/sfnreg/reference/functional_geometry.md)
  : Prepare Trajectories and Evaluate Elastic SRSF Geometry
- [`geographic_distance()`](https://byuzbasi.github.io/sfnreg/reference/distance_matrices.md)
  [`distance_matrices()`](https://byuzbasi.github.io/sfnreg/reference/distance_matrices.md)
  : Geographic and Functional Pairwise Distances

## Local estimation and validation

- [`kernel_weights()`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
  [`local_fit()`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
  [`predict_local()`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
  [`prediction_metrics()`](https://byuzbasi.github.io/sfnreg/reference/local_regression.md)
  : Gaussian Product Weights and Unpenalized Local Regression
- [`spatial_blocks()`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md)
  [`tune_bandwidth()`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md)
  [`nested_cv()`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md)
  [`full_local_maps()`](https://byuzbasi.github.io/sfnreg/reference/spatial_validation.md)
  : Spatially Blocked Bandwidth Selection and Prediction
- [`prepare_gewr_cache()`](https://byuzbasi.github.io/sfnreg/reference/cached_interface.md)
  [`tune_bandwidth_cached()`](https://byuzbasi.github.io/sfnreg/reference/cached_interface.md)
  [`predict_gewr_cached()`](https://byuzbasi.github.io/sfnreg/reference/cached_interface.md)
  [`gewr_cache_info()`](https://byuzbasi.github.io/sfnreg/reference/cached_interface.md)
  : Explicit Cached Bandwidth Scoring and Local Prediction

## Historical diagnostics

- [`smoother_diagnostics()`](https://byuzbasi.github.io/sfnreg/reference/anova_diagnostics.md)
  [`anova_diagnostics()`](https://byuzbasi.github.io/sfnreg/reference/anova_diagnostics.md)
  : Conditional Full-Sample ANOVA Components for Local Regression
