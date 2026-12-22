\name{sfnreg-package}
\alias{sfnreg-package}
\alias{sfnreg}
\docType{package}
\title{Spatial-Functional Neighborhoods for Local Regression}
\description{
Use \code{\link{sfn_fit}} to predict a scalar response from nearby
sites with similar curves. SFN-Auto selects a curve representation
using inner prediction errors on user-supplied training blocks.
SFN-L2 preserves calendar time and SFN-Elastic compares aligned
amplitudes. Both use the same two-bandwidth Gaussian product kernel.
}
\details{
The numerical core uses RcppArmadillo. Scalar square-root slope functions
(SRSFs) describe trajectories, and numerical reparameterization uses
\pkg{fdasrvf}. For prediction, supply separate training and target
rows. The SFN interface does not create outer folds. Infinite bandwidths
allow geographic-only, curve-only and global fits.

The installed package exposes the numerical and validation functions.
Acquisition, production execution and reporting scripts remain in the
research repository. The bundled \file{config/study.yml} is an exact copy of
that repository's frozen study configuration, not a requirement to run its
production workload. All examples below and in the function help are small
and require no downloads.

The package is a research implementation. Discretized elastic distances are
numerical approximations, and local coefficients are descriptive rather than
causal effects or automatically significant estimates.
}
\examples{
library(sfnreg)
t <- seq(0, 1, length.out = 24)
curves <- prepare_curves(cbind(5 + sin(2*pi*t), 6 + sin(2*pi*t)),
                         grid_size = 51)
elastic_pair(curves$q[, 1], curves$q[, 2], curves$time)
x <- seq(-1, 1, length.out = 12)
X <- cbind(intercept = 1, x = x)
y <- 2 + 0.5*x + 0.1*cos(3*x)
w <- kernel_weights(abs(x), abs(x^2), hg = 1, he = 1)
local_fit(X, y, w, x0 = c(1, 0))
}
\seealso{\code{\link{prepare_curves}}, \code{\link{nested_cv}}}
