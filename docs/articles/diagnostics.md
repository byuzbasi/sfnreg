# Read the diagnostics

## Check local support

The effective sample size (ESS) measures how widely local weights are
distributed. It is the square of their sum divided by the sum of their
squares. Equal weights on 30 sites give ESS 30. Unequal weights on those
same sites give a smaller value. A large neighborhood can still place
most of its weight on a few sites.

``` r

z <- sfn_diagnostics(fit)
z$eligible
z$targets
z$scores
```

Each candidate needs finite inner predictions and sufficient support at
every target. A failed search stops. Inspect training counts by block,
design rank and distance order before revisiting the analysis design. A
condition number above 30 flags local sensitivity. The flag alone cannot
establish collinearity between slopes.

## Inspect what changed

``` r

plot(fit, which = "scores")
plot(fit, which = "coefficients", coords = target_xy, term = 2)
plot(fit, which = "curves", curves = trajectories)
```

Use the score plot to compare pooled training errors. The coefficient
plot requires coordinates in target order and a valid design column. The
curve plot shows the matrix you supplied. Local slopes describe
associations. Neither the score gap nor the coefficient map provides a
significance test.

## Reuse and reproducibility

The native cache stores matrix factorizations for one design. Its
initial cost matters for a single response. Reuse can save work for
additional responses on that design. The memory limit covers native
numerical storage, and the R process needs additional memory.

Keep the site order, fold labels, distance definitions, support rule and
package versions with the analysis. Prepared objects contain
session-local pointers. Keep fitted objects private because they include
training data.

``` r

packageVersion("sfnreg")
citation("sfnreg")
```
