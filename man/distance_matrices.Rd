\name{distance_matrices}
\alias{distance_matrices}
\alias{geographic_distance}
\title{Geographic and Functional Pairwise Distances}
\description{Construct geographic, elastic and unaligned functional distance
matrices with optional checksum-validated distance checkpoints.}
\usage{
geographic_distance(lonlat)
distance_matrices(curves, geo, config, checkpoint_dir = NULL,
                  signature = NULL,
                  heartbeat = function(completed, total) NULL,
                  stop_after = Inf)
}
\arguments{
\item{lonlat}{Numeric matrix with longitude and latitude columns in degrees.}
\item{curves}{Output of \code{prepare_curves}, for at least two trajectories.}
\item{geo}{Symmetric, nonnegative geographic distance matrix with zero diagonal.
Its rows and columns follow the curve order.}
\item{config}{List with \code{functional$pair_chunk_size},
\code{functional$alignment_method}, \code{runtime$progress_seconds}, and
\code{runtime$workers}. One worker uses the serial path; more workers
split each checkpoint chunk into local Unix worker batches. Only the
parent validates and writes shards.}
\item{checkpoint_dir}{Optional directory for atomic distance-chunk files.}
\item{signature}{Caller-supplied scientific signature when using checkpoints.
Reuse requires the same inputs, code, configuration and software.}
\item{heartbeat}{Callback receiving completed and total chunk counts.}
\item{stop_after}{Number of newly computed chunks before an intentional error;
used for small interruption/resume tests. Default is no interruption.}
}
\details{
Geographic distance uses the haversine formula with a fixed radius of
6378.137 kilometres. This is a spherical approximation, not an ellipsoidal
geodesic. Functional matrices use elastic SRSF distance, unaligned SRSF
distance, and smoothed-curve L2 distance on normalized time. Elastic and
unaligned SRSF scores share the exact piecewise-linear integration rule;
the latter uses identity alignment. Smoothed-curve L2 uses trapezoidal
integration on the same grid. The L2 comparisons do not perform alignment.

Checkpoint files are checksum- and signature-validated on reuse. Invalid
files are rejected; completed files are not silently replaced. Computing all
pairs has quadratic storage and pair-count growth.
}
\value{
\code{geographic_distance} returns a symmetric matrix in kilometres.
\code{distance_matrices} returns \code{geo}, \code{elastic}, \code{l2},
\code{srsf}, and \code{max_directional_discrepancy} from the elastic alignments.
}
\examples{
geographic_distance(rbind(c(-73, 42), c(-118, 34)))
}
\seealso{\code{\link{elastic_pair}}}
