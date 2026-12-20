# SFN-Auto

![Two shifted curves and a network of neighboring sites](man/figures/sfn-banner.svg)

**Should a late peak make two sites less similar?** The `gewr` package uses
spatial blocks in the training data to decide. SFN-Auto compares two ways of
defining a spatial–functional neighborhood, then uses the selected weights
to predict a scalar response at each target site.

| Method | How it compares curves |
|:--|:--|
| **SFN-Auto** | Chooses the representation and bandwidths with the lowest eligible training-block prediction error. |
| **SFN-L²** | Compares levels at matching times. A shift in peak date can increase the distance. |
| **SFN-Elastic** | Compares square-root slope functions after alignment. Vertical offsets drop out and peaks can move in time. |

## Try the selector

Install from the root of the private clone with `R CMD INSTALL .` after
making the dependencies in DESCRIPTION available. You need R 4.3 or later
and a C++17 toolchain. The package name remains `gewr`.

The following example uses two illustrative score tables. It runs without
observations, downloads or model fitting.

```r
library(gewr)
direct <- data.frame(hg = c(20, 20), he = c(1, Inf),
                     MSE = c(0.6, 0.9), outer_supported = TRUE)
aligned <- transform(direct, MSE = c(0.5, 0.9))
decision <- sfn_select(direct, aligned)
decision$choice
```

Here the aligned candidate has lower mean squared error (MSE).
If both methods choose the same geographic bandwidth and an infinite
curve bandwidth, the curves no longer affect the weights. The selector
reports `"shared"` and identifies the record used in `decision$used`.

## Predict at held-out sites

For your own data, supply a numeric design matrix `X` with any intercept
included. Keep the same site order in the response vector `y` and all
distance matrices. Give each training row one spatial fold label in
training order. Set the minimum effective sample size (ESS) for your
design. The threshold of 30 below is an example.

```r
D <- list(geo = km, l2 = curve_distance, elastic = amplitude_distance)
bank <- sfn_prepare(X, distances = D, method = "auto",
                    train = train, targets = test,
                    folds = training_blocks, min_ess = 30)
fit <- sfn_fit(y, prepared = bank)
summary(fit)
predict(fit)
sfn_diagnostics(fit)$targets
```

Target outcomes may be missing. One decision applies to the entire target
set, with a separate local regression at each site. Choose `method = "l2"`
or `method = "elastic"` in `sfn_prepare()` to fix the representation.
To start from raw trajectories, replace `distances = D` with
`coords = lonlat, curves = trajectories`. See `?sfn_fit` for the input formats.

## Inspect the decision

- `summary(fit)` reports the selected representation, bandwidths and inner scores.
- `plot(fit, which = "scores")` compares training-block MSE. Evaluate predictive performance separately on held-out responses.
- `sfn_diagnostics(fit)` exposes eligible counts, support and local condition numbers. Local coefficients are descriptive.

SFN-Auto scores both grids, reuses their common boundary and caches matrix
factorizations in RcppArmadillo. Preparing the cache takes time and memory.
Reuse it only in the same R session with identical inputs apart from the
response. Fitted objects contain training observations.

## Project guide

Read the three source guides in `vignettes/articles/` for the input layout,
selection examples and checks. Build the private site from the clone with
`Rscript --vanilla scripts/preview.R` after installing `gewr`, `pkgdown`,
`rmarkdown`, `rsvg` and Pandoc. Open `docs/index.html` locally. The build
skips numerical examples and keeps the icons local.

The original functions, C++ routines and execution scripts remain available.
The historical runner in `scripts/run.R` retains its own model identifiers.
Use `sfn_fit()` for SFN-Auto. Keep input data, fitted objects, study results
and generated sites outside version control.

For the software citation use `citation("gewr")`. See NEWS.md for version
changes and CONTRIBUTING.md for issue reporting.
