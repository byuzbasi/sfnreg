\name{sfn_fit}
\alias{sfn_fit}
\alias{sfn_prepare}
\alias{sfn_select}
\alias{sfn_diagnostics}
\alias{predict.sfn_fit}
\alias{plot.sfn_fit}
\alias{summary.sfn_fit}
\alias{print.sfn_fit}
\alias{print.summary.sfn_fit}
\title{Spatial-functional neighborhoods for local regression}
\description{
SFN-Auto selects between direct curve distance (SFN-L2) and aligned
amplitude distance (SFN-Elastic) by blocked training error. Inputs for prediction include covariates and curve information
at the intended targets. No outer resampling scheme is generated.
}
\usage{
sfn_prepare(X, coords = NULL, curves = NULL, folds, min_ess,
  method = c("auto", "l2", "elastic"), distances = NULL,
  train = seq_len(nrow(X)), targets = train, memory_mb = 512)

sfn_fit(y, X = NULL, coords = NULL, curves = NULL,
  method = c("auto", "l2", "elastic"), folds = NULL, min_ess = NULL,
  distances = NULL, train = NULL, targets = NULL, memory_mb = 512,
  prepared = NULL)

sfn_select(l2, elastic)

sfn_diagnostics(object)

\method{predict}{sfn_fit}(object, newdata = NULL, ...)

\method{summary}{sfn_fit}(object, ...)

\method{print}{sfn_fit}(x, ...)

\method{print}{summary.sfn_fit}(x, ...)

\method{plot}{sfn_fit}(x, which = c("scores", "coefficients", "curves"),
  coords = NULL, term = 1L, curves = NULL, ...)
}
\arguments{
  \item{X}{Numeric matrix of site rows, including any desired intercept.
    No column is added. Keep sites in the same order across inputs.}
  \item{y}{One numeric value per row of \code{X}. Training entries must
    be finite. All other entries are ignored and may be missing.}
  \item{coords}{Longitude and latitude in degrees, one row per site.
    For the coefficient plot supply two coordinates per target, in target order.}
  \item{curves}{Complete, regularly spaced samples, with one site per
    column. Raw input uses smoothing splines with 10 degrees of freedom
    on a 51-point evaluation grid. Provide sufficient distinct time points
    for that specification. The curve plot displays the supplied matrix.}
  \item{folds}{Inner validation group labels in training order, at least
    two groups. Each group is held out once. Required unless using a cache.}
  \item{min_ess}{Required positive effective sample size threshold for
    inner and target predictions. Supply the study-specific value.}
  \item{method}{Use \code{"auto"} to compare both representations by
    inner MSE, or fix the representation with \code{"l2"} or \code{"elastic"}.}
  \item{distances}{Alternative to \code{coords} and \code{curves}. A list
    of symmetric nonnegative site-by-site matrices with zero diagonals.
    Supply \code{geo} (km) and \code{l2} and/or \code{elastic} as needed.
    Auto requires both. These must be distances, not squared distances.}
  \item{train, targets}{Unique one-based row indices. For prediction use
    disjoint sets. The default uses all rows for training and the same
    rows as targets, giving a descriptive full-sample map.}
  \item{memory_mb}{Budget in MiB for native numerical storage, divided
    between the representations. Total process memory will be larger.}
  \item{prepared}{A session-local object from \code{sfn_prepare}. Supply
    only this and \code{y} to reuse the same geometry and folds.}
  \item{l2, elastic}{Full precision score tables with numeric geographic
    and functional bandwidths \code{hg}, \code{he}, numeric \code{MSE}
    (infinity denotes failure) and logical \code{outer_supported}.
    Use the same training rows, geographic grid, folds and targets.}
  \item{object, x}{An SFN fit, or its summary for the summary print method.}
  \item{newdata}{If supplied, a list with \code{X} and rectangular
    \code{geo} and selected functional distance matrices named as in
    \code{distances}, with new targets in rows and training sites in
    columns. Use identical design columns and distance definitions.}
  \item{which}{Inner scores, a local coefficient map or the input curves.}
  \item{term}{Column number or column name for the coefficient plot.}
  \item{...}{Graphical arguments passed to the selected plot where applicable.
    Other methods reserve these arguments for compatibility.}
}
\details{
Each axis starts from the training distances. Eight log-spaced bandwidths
between the fifth and ninety-fifth percentiles of positive distances are
augmented by factors one quarter and one half at the low end and two and
four at the high end, plus infinity. Duplicates are removed. An infinite
bandwidth removes that source of localization. The geographic-only boundary
is evaluated once in Auto. An eligible pair must support every target and
give finite predictions for all inner holdouts. Each training row has equal
weight in the pooled mean squared prediction error (MSE).

Within a representation exact MSE ties favor more infinite bandwidths,
then larger geographic and functional bandwidths. A common boundary has
infinite functional bandwidths, the same geographic bandwidth and consistent
scores (tolerance 1e-10). The lower unrounded MSE determines the record
used, with L2 for an exact shared tie. Exact ties elsewhere stop selection.
No held-out outcomes, coefficient errors or test losses enter this choice.
If support or numerical checks fail, the function stops without substituting
a different prediction. Prediction at additional targets uses fixed selected
bandwidths. A condition number above 30 is reported as a diagnostic.

The prepared object contains native pointers. Recreate it in each session.
The fitted object includes training covariates and responses for prediction.
}
\value{
\code{sfn_prepare} returns a locked cache. \code{sfn_select} returns a list
with \code{choice}, \code{used}, row indices and scores. \code{sfn_fit}
returns an \code{sfn_fit} object with predictions, coefficients, bandwidths,
selection and score surfaces. Diagnostics include target support, conditions
and cache information. Prediction returns a numeric vector. Summary returns
a compact summary object. Print and plot return their input invisibly.
}
\examples{
L <- data.frame(hg = c(20, 20), he = c(1, Inf),
                MSE = c(0.6, 0.9), outer_supported = TRUE)
E <- transform(L, MSE = c(0.5, 0.9))
sfn_select(L, E)$choice
}
\seealso{\code{\link{prepare_gewr_cache}}, \code{\link{prepare_curves}}}
