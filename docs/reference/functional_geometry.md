# Prepare Trajectories and Evaluate Elastic SRSF Geometry

Smooth complete trajectories, form scalar square-root slope functions,
and compute numerical elastic alignment distances.

## Usage

``` r
prepare_curves(monthly, df = 10, grid_size = 101L)
trapz(t, y)
warp_action(q, t, gamma)
elastic_score(q1, q2, t, gamma)
elastic_pair(q1, q2, t, method = "DP", return_warp = FALSE)
```

## Arguments

- monthly:

  Complete numeric matrix with equally spaced monthly observations in
  rows and trajectories in columns. At least four time points are needed
  for nonconstant spline fits. Columns are not centered or
  amplitude-normalized.

- df:

  Requested effective degrees of freedom for each smoothing spline.

- grid_size:

  Number of equally spaced evaluation points on normalized time.

- t:

  Finite, strictly increasing time grid. For warping and alignment it
  starts at 0 and ends at 1.

- y:

  Numeric integrand vector with the same length as `t`.

- q, q1, q2:

  Numeric SRSF vectors evaluated on `t`.

- gamma:

  Strictly increasing numeric warp evaluated on `t`, with endpoints 0
  and 1.

- method:

  With `"DP"`, evaluate zero-penalty DP, DPo, and DP on a fourfold
  refined grid as alignment candidates. Other supported
  [`fdasrvf::optimum.reparam`](https://rdrr.io/pkg/fdasrvf/man/optimum.reparam.html)
  methods use that method alone.

- return_warp:

  Return alignment diagnostics in addition to the distance?

## Details

`prepare_curves` smooths each trajectory independently on normalized
time from 0 to 1. Its spline derivative is transformed to the scalar
SRSF: the sign of the derivative times the square root of its absolute
value. Constant curves have zero SRSF. Vertical offsets therefore do not
affect this representation.

`trapz` integrates by the trapezoidal rule. `warp_action` evaluates the
SRSF at warped times and multiplies by the square root of the numerical
warp derivative at reported grid points. `elastic_score` evaluates the
square-root integral of the unnormalized SRSF squared difference exactly
for piecewise-linear interpolants of both SRSFs and the warp. It splits
intervals where the warp crosses a source-grid knot; knot-only
`warp_action` values are not an integration rule. `elastic_pair` scores
identity and candidate warps in both directions with this same
objective, returning the smallest directional score symmetrically. The
finite candidate search still approximates the continuous infimum; no
exact triangle inequality is asserted.

The returned display warp always aligns `q2` to `q1`. Its realized
forward distance can exceed the reported symmetric pair distance when
the reverse alignment is better. A zero SRSF or identical pair uses
identity alignment.

## Value

`prepare_curves` returns `time`, smoothed matrix `f`, SRSF matrix `q`,
`df`, and the unchanged `monthly` input. `trapz` and `elastic_score`
return scalars; `warp_action` returns a numeric vector. `elastic_pair`
returns a scalar distance, or a list containing `distance`, forward
`gamma`, forward `warp_distance`, `asymmetry` (absolute difference of
directional distances), and `distance_direction` (`"identity"`,
`"forward"` or `"reverse"`).

## See also

[`distance_matrices`](https://byuzbasi.github.io/sfnreg/reference/distance_matrices.md)
