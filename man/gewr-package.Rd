\name{gewr-package}
\alias{gewr-package}
\alias{gewr}
\docType{package}
\title{Geographically and Elastically Weighted Regression}
\description{
Local scalar regression whose information borrowing depends on geographic
location and elastic functional similarity. The Gaussian product kernel uses
two bandwidths, with no additional mixing parameter.
}
\details{
The numerical core uses RcppArmadillo. Scalar square-root slope functions
(SRSFs) describe trajectories, and numerical reparameterization uses
\pkg{fdasrvf}. Bandwidth selection and predictive evaluation use nested
spatial blocks. Infinite bandwidths include geographic-only, elastic-only
and global regression as boundary models.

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
library(gewr)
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
