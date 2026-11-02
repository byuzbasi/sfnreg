\name{nested_cv}
\alias{nested_cv}
\alias{spatial_blocks}
\alias{tune_bandwidth}
\alias{full_local_maps}
\title{Spatially Blocked Bandwidth Selection and Prediction}
\description{Choose geographic and elastic bandwidths on spatial training
blocks and produce held-out predictions or descriptive coefficient fits.}
\usage{
spatial_blocks(coords, k)
tune_bandwidth(X, y, dg, de, coords, train, method, validation,
               heartbeat = function() NULL)
nested_cv(X, y, distances, coords, validation, heartbeat = function() NULL,
           methods = c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF"))
full_local_maps(X, y, distances, coords, validation,
                heartbeat = function() NULL)
}
\arguments{
\item{coords}{Numeric two-column planar coordinates, in consistent units,
ordered with the design matrix. Use projected coordinates for county blocking.}
\item{k}{Number of blocks, at least two; at least twice this many rows are required.}
\item{X, y}{Complete numeric design matrix and finite scalar responses.
Include an intercept explicitly in \code{X} if desired.}
\item{dg, de}{Square geographic and functional distance matrices in design order.}
\item{train}{Training row indices, excluding all outer test observations.}
\item{method}{One of \code{"OLS"}, \code{"GWR"}, \code{"Elastic"} or \code{"GEWR"}.}
\item{methods}{Subset of the six listed comparison methods.}
\item{distances}{List of matrices \code{geo}, \code{elastic}, \code{l2},
and \code{srsf}, normally returned by \code{distance_matrices}.}
\item{validation}{List with \code{outer_folds}, \code{inner_folds},
\code{grid_size}, two \code{grid_quantiles}, \code{grid_expansions},
\code{buffer_km}, \code{min_ess}, \code{ess_per_parameter}, and
\code{rank_tolerance}. \code{outer_folds} is used by \code{nested_cv} only.}
\item{heartbeat}{Optional callback invoked during fitting and tuning.}
}
\details{
Blocks are formed by deterministic recursive geographic bisection without
responses or trajectories. Bandwidths are selected by pooled inner-block MSE.
Candidate ranges use positive pair distances in the outer training sample:
log-spaced finite values between the specified quantiles plus infinity.
Boundary extensions halve or double selected extreme finite bandwidths up
to \code{grid_expansions} times. Exact ties prefer less localization.

\code{buffer_km} excludes training observations near held-out observations
using geographic distances, so its unit must match \code{dg}. The default
county workflow uses kilometres; a simulation with other coordinate units
must use the corresponding distance units for buffers.

Invalid inner predictions make a candidate score infinite. Failure counts
and minimum ESS/training counts remain in the CV surface. If no candidate
is valid, outer predictions are explicitly unavailable. Scoring never uses
a favourable subset of predictions.

\code{GeoL2} and \code{GeoSRSF} use the same product weighting with unaligned
curve and SRSF distances, respectively. \code{full_local_maps} tunes and
fits OLS, GWR, Elastic and GEWR on all observations, including each focal
observation. These are descriptive coefficient fits, not held-out scores.
}
\value{
\code{spatial_blocks} returns integer block labels. \code{tune_bandwidth}
returns \code{hg}, \code{he}, \code{score}, \code{valid}, \code{surface},
and \code{inner_folds}. \code{nested_cv} returns \code{predictions},
\code{metrics}, \code{bandwidths}, \code{surfaces}, \code{inner_folds},
and \code{outer_folds}. \code{full_local_maps} returns a named list of four
methods, each with \code{fit} and \code{tuning} components.
}
\seealso{\code{\link{predict_local}}, \code{\link{distance_matrices}}}
