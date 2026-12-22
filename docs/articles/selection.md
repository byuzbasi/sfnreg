# How SFN-Auto decides

## Three decisions without refitting

These small, illustrative tables let you explore the selection rule.
They contain no observations or fitted objects. Run the snippets in
order. Each row represents a geographic bandwidth (`hg`), a curve
bandwidth (`he`), pooled inner prediction error (`MSE`) and target
eligibility (`outer_supported`).

### Timing can shift

``` r

library(sfnreg)
direct <- data.frame(
  hg = c(20, 20), he = c(1, Inf),
  MSE = c(0.6, 0.9),
  outer_supported = TRUE
)
aligned <- transform(
  direct, MSE = c(0.5, 0.9)
)
pick <- sfn_select(direct, aligned)
stopifnot(pick$choice == "elastic")
```

The aligned representation wins on the supplied training scores. A
choice tells you which rule predicts better on the inner blocks. It
cannot establish a physical mechanism for the timing shift.

### Preserve calendar time

``` r

aligned$outer_supported[1] <- FALSE
pick <- sfn_select(direct, aligned)
stopifnot(pick$choice == "l2")
```

The smallest error now belongs to a candidate that lacks target support.
The eligible direct comparison takes its place.

### Switch off curve localization

``` r

direct$MSE[1] <- Inf
pick <- sfn_select(direct, aligned)
stopifnot(pick$choice == "shared",
          pick$used == "l2")
```

The remaining candidates use the same geographic bandwidth and an
infinite curve bandwidth. Their weights coincide. `used` identifies the
saved record, while `choice` preserves the common solution. An exact tie
away from this boundary stops selection.

## Compare like with like

For saved scores, use full precision and the same sites, responses,
training folds, geographic axis and support rule. The two curve axes can
differ because their units differ. The selector cannot reconstruct the
data split from a table. Do not pass errors from the test set.
