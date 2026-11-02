\name{prepare_curves}
\alias{prepare_curves}
\alias{trapz}
\alias{warp_action}
\alias{elastic_score}
\alias{elastic_pair}
\title{Prepare Trajectories and Evaluate Elastic SRSF Geometry}
\description{Smooth complete trajectories, form scalar square-root slope
functions, and compute numerical elastic alignment distances.}
\usage{
prepare_curves(monthly, df = 10, grid_size = 101L)
trapz(t, y)
warp_action(q, t, gamma)
elastic_score(q1, q2, t, gamma)
elastic_pair(q1, q2, t, method = "DP", return_warp = FALSE)
}
\arguments{
\item{monthly}{Complete numeric matrix with equally spaced monthly observations
in rows and trajectories in columns. At least four time points are needed for
nonconstant spline fits. Columns are not centered or amplitude-normalized.}
\item{df}{Requested effective degrees of freedom for each smoothing spline.}
\item{grid_size}{Number of equally spaced evaluation points on normalized time.}
\item{t}{Finite, strictly increasing time grid. For warping and alignment it
starts at 0 and ends at 1.}
\item{y}{Numeric integrand vector with the same length as \code{t}.}
\item{q, q1, q2}{Numeric SRSF vectors evaluated on \code{t}.}
\item{gamma}{Strictly increasing numeric warp evaluated on \code{t}, with
endpoints 0 and 1.}
\item{method}{With \code{"DP"}, evaluate zero-penalty DP, DPo, and DP on
a fourfold refined grid as alignment candidates. Other supported
\code{fdasrvf::optimum.reparam} methods use that method alone.}
\item{return_warp}{Return alignment diagnostics in addition to the distance?}
}
\details{
\code{prepare_curves} smooths each trajectory independently on normalized time
from 0 to 1. Its spline derivative is transformed to the scalar SRSF: the sign
of the derivative times the square root of its absolute value. Constant curves
have zero SRSF. Vertical offsets therefore do not affect this representation.

\code{trapz} integrates by the trapezoidal rule. \code{warp_action} evaluates
the SRSF at warped times and multiplies by the square root of the numerical
warp derivative at reported grid points. \code{elastic_score} evaluates the
square-root integral of the unnormalized SRSF squared difference exactly for
piecewise-linear interpolants of both SRSFs and the warp. It splits intervals
where the warp crosses a source-grid knot; knot-only \code{warp_action} values
are not an integration rule. \code{elastic_pair} scores identity and candidate
warps in both directions with this same objective, returning the smallest
directional score symmetrically. The finite candidate search still
approximates the continuous infimum; no exact triangle inequality is asserted.

The returned display warp always aligns \code{q2} to \code{q1}. Its realized
forward distance can exceed the reported symmetric pair distance when the
reverse alignment is better. A zero SRSF or identical pair uses identity alignment.
}
\value{
\code{prepare_curves} returns \code{time}, smoothed matrix \code{f}, SRSF
matrix \code{q}, \code{df}, and the unchanged \code{monthly} input.
\code{trapz} and \code{elastic_score} return scalars;
\code{warp_action} returns a numeric vector.
\code{elastic_pair} returns a scalar distance, or a list containing
\code{distance}, forward \code{gamma}, forward \code{warp_distance},
\code{asymmetry} (absolute difference of directional distances), and
\code{distance_direction} (\code{"identity"}, \code{"forward"} or \code{"reverse"}).
}
\seealso{\code{\link{distance_matrices}}}
