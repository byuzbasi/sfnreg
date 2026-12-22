# sfnreg

![Two shifted curves and a network of neighboring
sites](reference/figures/sfn-banner.svg)

Two shifted curves and a network of neighboring sites

**Should sites with similar curves count as neighbors if their peaks
occur weeks apart?** `sfnreg` fits local regressions using geographic
distance and curve similarity. SFN-Auto holds out spatial blocks within
the training set to decide whether to preserve calendar time or align
the curves. Each target gets its own local coefficients and a
prediction.

| Method | How it compares curves |
|:---|:---|
| **SFN-Auto** | Chooses the representation and bandwidths with the lowest eligible training-block prediction error. |
| **SFN-L²** | Compares levels at matching times. A shift in peak date can increase the distance. |
| **SFN-Elastic** | Compares square-root slope functions after alignment. Vertical offsets drop out and peaks can move in time. |

[Documentation](https://byuzbasi.github.io/sfnreg/) · [Function
reference](https://byuzbasi.github.io/sfnreg/reference/) ·
[Citation](https://byuzbasi.github.io/sfnreg/authors.html)

## Install from GitHub

Use R 4.3 or later with a C++17 toolchain and the system libraries
required by `sf`. If needed, install `remotes` from CRAN first.

``` r

remotes::install_github("byuzbasi/sfnreg", upgrade = "never")
library(sfnreg)
```

## Try the selector

These illustrative scores compare the same training blocks. The first
row uses curve information. In the second row, an infinite curve
bandwidth leaves only geographic weights. The example needs no study
data.

``` r

library(sfnreg)
direct <- data.frame(hg = c(20, 20), he = c(1, Inf),
                     MSE = c(0.6, 0.9), outer_supported = TRUE)
aligned <- transform(direct, MSE = c(0.5, 0.9))
decision <- sfn_select(direct, aligned)
decision$choice
# [1] "elastic"
```

Here the aligned candidate has lower mean squared error (MSE). If both
methods choose the same geographic bandwidth and an infinite curve
bandwidth, the curves no longer affect the weights. The selector reports
`"shared"` and identifies the record used in `decision$used`.

## Predict at held-out sites

For your own data, supply a numeric design matrix `X` with any intercept
included. Keep the same site order in the response vector `y` and all
distance matrices. Give each training row one spatial fold label in
training order. Set the minimum effective sample size (ESS) for your
design. The threshold of 30 below is an example.

``` r

D <- list(geo = km, l2 = curve_distance, elastic = amplitude_distance)
bank <- sfn_prepare(X, distances = D, method = "auto",
                    train = train, targets = test,
                    folds = training_blocks, min_ess = 30)
fit <- sfn_fit(y, prepared = bank)
summary(fit)
predict(fit)
sfn_diagnostics(fit)$targets
```

Target outcomes may be missing. One decision applies to the entire
target set, with a separate local regression at each site. Choose
`method = "l2"` or `method = "elastic"` in
[`sfn_prepare()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md) to
fix the representation. To start from raw trajectories, replace
`distances = D` with `coords = lonlat, curves = trajectories`. See
[`?sfn_fit`](https://byuzbasi.github.io/sfnreg/reference/sfn.md) for the
input formats.

## Inspect the decision

- `summary(fit)` reports the selected representation, bandwidths and
  inner scores.
- `plot(fit, which = "scores")` compares training-block MSE. Evaluate
  predictive performance separately on held-out responses.
- `sfn_diagnostics(fit)` exposes eligible counts, support and local
  condition numbers. Local coefficients are descriptive.

SFN-Auto scores both grids, reuses their common boundary and caches
matrix factorizations in RcppArmadillo. Preparing the cache takes time
and memory. Reuse it only in the same R session with identical inputs
apart from the response. Fitted objects contain training observations.

## Project guide

[Get
started](https://byuzbasi.github.io/sfnreg/vignettes/articles/getting-started.Rmd)
· [Compare
scores](https://byuzbasi.github.io/sfnreg/vignettes/articles/selection.Rmd)
· [Check
support](https://byuzbasi.github.io/sfnreg/vignettes/articles/diagnostics.Rmd)

For a new study, report the spatial blocks, effective sample size
threshold and distance definitions alongside the fitted model. Keep test
responses out of selection.

Build a local copy in an unused directory with
`Rscript --vanilla scripts/preview.R ../sfnreg-preview` after installing
`sfnreg`, `pkgdown`, `rmarkdown`, `rsvg` and Pandoc. Open
`../sfnreg-preview/index.html` locally. The build skips numerical
examples and keeps the icons local.

The reference implementation in `scripts/run.R` uses the original study
configuration and historical model names. Use
[`sfn_fit()`](https://byuzbasi.github.io/sfnreg/reference/sfn.md) for
SFN-Auto. The repository includes software, test fixtures and scripts.
It excludes study data, fitted models and research outputs.

For the software citation use `citation("sfnreg")`. See NEWS.md for
version changes and CONTRIBUTING.md for issue reporting.
