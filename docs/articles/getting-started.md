# Predict at new sites

## Decide what timing means

Two sites can have similar curves whose peaks occur weeks apart. If the
date itself matters, comparing levels at the same time preserves that
difference. If the delay is incidental, aligned slopes can reveal a
closer match. SFN-Auto uses prediction errors on training blocks to
choose between those representations. Both retain a geographic
bandwidth.

## Assemble the inputs

Use one site order for the entire analysis. Include only information
available at the intended prediction date. A completed seasonal curve
cannot support a claim about a forecast made halfway through the season.

| Input | Layout |
|:---|:---|
| `X` | Numeric matrix with sites in rows. Add an intercept column if needed. |
| `y` | One number per site. Training values must be finite. Target entries may be missing. |
| `train`, `targets` | Disjoint vectors of one-based row indices for prediction. |
| `folds` | One inner spatial block label for each training row, in training order. Use at least two blocks. |
| `min_ess` | Minimum effective sample size required for the inner predictions and target sites. |
| `distances` | A list of square, symmetric distance matrices with zero diagonals. Include all sites. |

## Use distances already available

This template assumes that the objects in the input table are available.
Use distances on their original scales, with geographic distances in
kilometres. Each training observation contributes equally to the pooled
mean squared prediction error.

``` r

library(sfnreg)
D <- list(geo = km, l2 = curve_distance, elastic = amplitude_distance)
fit <- sfn_fit(y, X, distances = D, method = "auto",
               train = train, targets = targets, folds = folds,
               min_ess = min_ess)
fit$selection$choice
predict(fit)
```

For a fixed method, use `"l2"` or `"elastic"` and supply geography plus
its corresponding curve distance. Omitting both row sets creates a
descriptive map on the full sample. Its fitted values cannot measure
accuracy at unseen sites.

## Start from raw curves

Alternatively, pass `coords` and `curves` in place of `distances`.
Coordinates have longitude and latitude columns in degrees. Curves have
sites in columns and complete, equally spaced times in rows. Supply
enough distinct times for the 10-degree-of-freedom spline. SFN evaluates
each smooth on 51 points. Raw SFN-Auto inputs require pairwise
alignment.

``` r

bank <- sfn_prepare(X, coords = lonlat, curves = trajectories,
                    train = train, targets = targets, folds = folds,
                    method = "auto", min_ess = min_ess)
fit <- sfn_fit(y, prepared = bank)
summary(fit)
```

Only the response can change when reusing `bank`. Rebuild it after any
change in rows, predictors, curves, distances, folds or support
threshold.
