// GEWR numerical core. No normal-equation inverse and no ridge penalty.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>

// [[Rcpp::export]]
double gewr_trapz_cpp(const arma::vec& t, const arma::vec& y) {
  if (t.n_elem != y.n_elem || t.n_elem < 2 || !t.is_finite() || !y.is_finite())
    Rcpp::stop("Invalid integration vectors");
  arma::vec dt = arma::diff(t);
  if (arma::any(dt <= 0)) Rcpp::stop("Integration grid must increase");
  return arma::dot(dt, (y.head(y.n_elem - 1) + y.tail(y.n_elem - 1)) * 0.5);
}

// [[Rcpp::export]]
arma::vec gewr_srsf_cpp(const arma::vec& derivative) {
  if (!derivative.is_finite()) Rcpp::stop("Non-finite derivative");
  return arma::sign(derivative) % arma::sqrt(arma::abs(derivative));
}

// [[Rcpp::export]]
arma::mat gewr_geographic_cpp(const arma::mat& lonlat) {
  if (lonlat.n_cols != 2 || !lonlat.is_finite() ||
      arma::any(arma::abs(lonlat.col(0)) > 180) || arma::any(arma::abs(lonlat.col(1)) > 90))
    Rcpp::stop("Invalid longitude/latitude");
  const double radians = arma::datum::pi / 180.0;
  const double radius_km = 6378.137; // geosphere::distHaversine default, frozen.
  arma::mat d(lonlat.n_rows, lonlat.n_rows, arma::fill::zeros);
  for (arma::uword i = 0; i < lonlat.n_rows; ++i) {
    for (arma::uword j = i + 1; j < lonlat.n_rows; ++j) {
      double a = std::pow(std::sin((lonlat(j,1)-lonlat(i,1))*radians/2), 2) +
        std::cos(lonlat(i,1)*radians)*std::cos(lonlat(j,1)*radians)*
        std::pow(std::sin((lonlat(j,0)-lonlat(i,0))*radians/2),2);
      d(i,j) = d(j,i) = 2*radius_km*std::asin(std::sqrt(std::min(1.0, std::max(0.0,a))));
    }
  }
  return d;
}

// [[Rcpp::export]]
arma::vec gewr_warp_cpp(const arma::vec& q, const arma::vec& t, const arma::vec& gamma) {
  arma::uword m = t.n_elem;
  if (m < 2 || q.n_elem != m || gamma.n_elem != m || !t.is_finite() || !q.is_finite() || !gamma.is_finite())
    Rcpp::stop("Invalid warping inputs");
  if (std::abs(t[0]) > 1e-8 || std::abs(t[m-1]-1) > 1e-8 ||
      std::abs(gamma[0]) > 1e-8 || std::abs(gamma[m-1]-1) > 1e-8)
    Rcpp::stop("Warp/grid endpoints must be 0 and 1");
  arma::vec dt = arma::diff(t), dg = arma::diff(gamma);
  if (arma::any(dt <= 0) || arma::any(dg <= 0)) Rcpp::stop("Warp/grid must increase strictly");
  arma::vec slopes = dg / dt, out(m);
  arma::uword j = 0;
  for (arma::uword i = 0; i < m; ++i) {
    double x = std::min(t[m-1], std::max(t[0], gamma[i]));
    while (j + 1 < m - 1 && t[j+1] < x) ++j;
    double fraction = (x-t[j])/(t[j+1]-t[j]);
    double derivative = i == 0 ? slopes[0] : i == m-1 ? slopes[m-2] : (slopes[i-1]+slopes[i])/2;
    out[i] = (q[j]*(1-fraction)+q[j+1]*fraction)*std::sqrt(derivative);
  }
  return out;
}

// Exact squared-integral score for the piecewise-linear interpolants of q1,
// q2, and gamma. Gamma' is constant between its knots; integration knots also
// include each crossing of a source-curve knot by gamma.
// [[Rcpp::export]]
double gewr_elastic_score_cpp(const arma::vec& q1, const arma::vec& q2,
                              const arma::vec& t, const arma::vec& gamma) {
  const arma::uword m = t.n_elem;
  if (m < 2 || q1.n_elem != m || q2.n_elem != m || gamma.n_elem != m ||
      !q1.is_finite() || !q2.is_finite() || !t.is_finite() || !gamma.is_finite())
    Rcpp::stop("Invalid elastic score inputs");
  if (std::abs(t[0]) > 1e-8 || std::abs(t[m-1] - 1) > 1e-8 ||
      std::abs(gamma[0]) > 1e-8 || std::abs(gamma[m-1] - 1) > 1e-8 ||
      arma::any(arma::diff(t) <= 0) || arma::any(arma::diff(gamma) <= 0))
    Rcpp::stop("Elastic score grids must increase from 0 to 1");
  auto interpolate = [&](const arma::vec& q, double x) {
    if (x <= t[0]) return q[0];
    if (x >= t[m-1]) return q[m-1];
    const auto it = std::upper_bound(t.begin(), t.end(), x);
    const arma::uword j = static_cast<arma::uword>(it - t.begin() - 1);
    const double fraction = (x - t[j]) / (t[j+1] - t[j]);
    return q[j] * (1 - fraction) + q[j+1] * fraction;
  };
  double integral = 0;
  for (arma::uword i = 0; i + 1 < m; ++i) {
    const double slope = (gamma[i+1] - gamma[i]) / (t[i+1] - t[i]);
    if (!std::isfinite(slope) || slope <= 0)
      Rcpp::stop("Invalid elastic warp slope");
    const double root_slope = std::sqrt(slope);
    double previous_t = t[i];
    double previous_r = q1[i] - root_slope * interpolate(q2, gamma[i]);
    auto it = std::upper_bound(t.begin(), t.end(), gamma[i]);
    while (it != t.end() && *it < gamma[i+1]) {
      const double x = t[i] + (*it - gamma[i]) / slope;
      const double fraction = (x - t[i]) / (t[i+1] - t[i]);
      const arma::uword j = static_cast<arma::uword>(it - t.begin());
      const double r = q1[i] * (1 - fraction) + q1[i+1] * fraction -
                       root_slope * q2[j];
      const double width = x - previous_t;
      integral += width * (previous_r * previous_r + previous_r * r + r * r) / 3;
      previous_t = x;
      previous_r = r;
      ++it;
    }
    const double r = q1[i+1] - root_slope * interpolate(q2, gamma[i+1]);
    const double width = t[i+1] - previous_t;
    integral += width * (previous_r * previous_r + previous_r * r + r * r) / 3;
  }
  if (!std::isfinite(integral) || integral < -1e-10)
    Rcpp::stop("Non-finite elastic score");
  return std::sqrt(std::max(0.0, integral));
}

// [[Rcpp::export]]
arma::vec gewr_weights_cpp(const arma::vec& dg, const arma::vec& de, double hg, double he) {
  if (dg.n_elem == 0 || dg.n_elem != de.n_elem || !dg.is_finite() || !de.is_finite() ||
      arma::any(dg < 0) || arma::any(de < 0) || !(hg > 0) || !(he > 0))
    Rcpp::stop("Invalid kernel arguments");
  arma::vec logw(dg.n_elem, arma::fill::zeros);
  if (std::isfinite(hg)) logw -= 0.5*arma::square(dg/hg);
  if (std::isfinite(he)) logw -= 0.5*arma::square(de/he);
  if (!logw.is_finite()) Rcpp::stop("Bandwidth too small for finite arithmetic");
  return arma::exp(logw-logw.max());
}

struct Fit {
  double prediction = NA_REAL, ess = 0, condition = R_PosInf;
  arma::vec beta;
  std::string status = "invalid_weights";
  explicit Fit(arma::uword p) : beta(p) { beta.fill(NA_REAL); }
};

Fit weighted_fit(const arma::mat& X, const arma::vec& y, arma::vec w,
                 const arma::rowvec& x0, double min_ess, double tolerance,
                 arma::rowvec* smoother_row = nullptr) {
  Fit out(X.n_cols);
  if (!(min_ess >= 0) || !std::isfinite(min_ess) || !(tolerance > 0) || tolerance >= 1)
    Rcpp::stop("Invalid regression numerical thresholds");
  if (w.n_elem == 0 || w.n_elem != X.n_rows || !w.is_finite() || arma::any(w < 0)) return out;
  const double max_weight = w.max();
  if (max_weight <= 0) return out;
  // Common rescaling preserves WLS and ESS, and bounds the sum by the row count.
  // Kernel weights already have maximum one, so their arithmetic is unchanged.
  w /= max_weight;
  w /= arma::accu(w);
  out.ess = 1 / arma::dot(w,w);
  if (out.ess + 1e-10 < min_ess) { out.status = "low_ess"; return out; }
  arma::rowvec scales = arma::sqrt(w.t()*arma::square(X));
  if (!scales.is_finite() || arma::any(scales < 1e-14)) { out.status = "rank_deficient"; return out; }
  arma::mat A = X;
  A.each_row() /= scales;
  A.each_col() %= arma::sqrt(w);
  arma::mat U,V; arma::vec s;
  if (!arma::svd_econ(U,s,V,A) || s.n_elem < X.n_cols || s.min() <= 0) {
    out.status = "rank_deficient"; return out;
  }
  out.condition = s.max()/s.min();
  if (s.min() <= tolerance*s.max()) { out.status = "rank_deficient"; return out; }
  // Full-rank SVD solution equals unpenalized WLS. Scaling is purely numerical.
  out.beta = (V*((U.t()*(y%arma::sqrt(w)))/s))/scales.t();
  if (smoother_row != nullptr) {
    arma::rowvec a = (x0 / scales) * V;
    a /= s.t();
    *smoother_row = (a * U.t()) % arma::sqrt(w).t();
  }
  out.prediction = arma::as_scalar(x0*out.beta);
  out.status = "ok";
  return out;
}

// [[Rcpp::export]]
Rcpp::List gewr_fit_cpp(const arma::mat& X, const arma::vec& y, const arma::vec& w,
                       const arma::rowvec& x0, double min_ess = 0, double tolerance = 1e-10) {
  if (X.n_rows == 0 || X.n_cols == 0 || X.n_rows != y.n_elem || X.n_cols != x0.n_elem ||
      !X.is_finite() || !y.is_finite() || !x0.is_finite())
    Rcpp::stop("Invalid regression inputs");
  Fit f = weighted_fit(X,y,w,x0,min_ess,tolerance);
  return Rcpp::List::create(Rcpp::_ ["prediction"] = f.prediction, Rcpp::_ ["coefficients"] = f.beta,
    Rcpp::_ ["ess"] = f.ess, Rcpp::_ ["condition"] = f.condition, Rcpp::_ ["status"] = f.status);
}

// [[Rcpp::export]]
Rcpp::List gewr_predict_cpp(const arma::mat& X, const arma::vec& y, const arma::mat& dg,
    const arma::mat& de, const arma::uvec& train, const arma::uvec& test,
    double hg, double he, double min_ess, double tolerance) {
  arma::uword n = X.n_rows;
  if (n == 0 || X.n_cols == 0 || !train.n_elem || !test.n_elem || y.n_elem != n || train.max() >= n || test.max() >= n ||
      dg.n_rows != n || dg.n_cols != n || de.n_rows != n || de.n_cols != n ||
      !X.is_finite() || !y.is_finite()) Rcpp::stop("Invalid prediction dimensions");
  arma::mat Xt = X.rows(train); arma::vec yt = y.elem(train);
  arma::vec predictions(test.n_elem), ess(test.n_elem), conditions(test.n_elem);
  arma::mat coefficients(test.n_elem, X.n_cols);
  Rcpp::CharacterVector status(test.n_elem);
  for (arma::uword j = 0; j < test.n_elem; ++j) {
    if (j % 64 == 0) Rcpp::checkUserInterrupt();
    arma::vec g = dg.row(test[j]).t(), e = de.row(test[j]).t();
    Fit f = weighted_fit(Xt,yt,gewr_weights_cpp(g.elem(train),e.elem(train),hg,he),X.row(test[j]),min_ess,tolerance);
    predictions[j]=f.prediction; ess[j]=f.ess; conditions[j]=f.condition;
    coefficients.row(j)=f.beta.t(); status[j]=f.status;
  }
  return Rcpp::List::create(Rcpp::_ ["prediction"] = predictions, Rcpp::_ ["coefficients"] = coefficients,
    Rcpp::_ ["ess"] = ess, Rcpp::_ ["condition"] = conditions, Rcpp::_ ["status"] = status);
}

// Full-sample smoother diagnostics conditional on fixed bandwidths. The row is
// streamed rather than retaining an n-by-n hat matrix in memory.
// [[Rcpp::export]]
Rcpp::List gewr_smoother_cpp(const arma::mat& X, const arma::vec& y,
    const arma::mat& dg, const arma::mat& de, double hg, double he,
    double min_ess, double tolerance) {
  const arma::uword n = X.n_rows;
  if (n == 0 || X.n_cols == 0 || y.n_elem != n ||
      dg.n_rows != n || dg.n_cols != n || de.n_rows != n || de.n_cols != n ||
      !X.is_finite() || !y.is_finite()) Rcpp::stop("Invalid smoother dimensions");
  arma::vec fitted(n), leverage(n), row_ss(n), ess(n), conditions(n);
  Rcpp::CharacterVector status(n);
  double trS = 0, trStS = 0;
  bool all_ok = true;
  for (arma::uword i = 0; i < n; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    arma::rowvec smoother_row;
    Fit f = weighted_fit(X, y,
      gewr_weights_cpp(dg.row(i).t(), de.row(i).t(), hg, he),
      X.row(i), min_ess, tolerance, &smoother_row);
    fitted[i] = f.prediction; ess[i] = f.ess;
    conditions[i] = f.condition; status[i] = f.status;
    if (f.status == "ok") {
      leverage[i] = smoother_row[i];
      row_ss[i] = arma::dot(smoother_row, smoother_row);
      trS += leverage[i]; trStS += row_ss[i];
    } else {
      leverage[i] = NA_REAL; row_ss[i] = NA_REAL; all_ok = false;
    }
  }
  return Rcpp::List::create(Rcpp::_ ["prediction"] = fitted,
    Rcpp::_ ["leverage"] = leverage, Rcpp::_ ["row_ss"] = row_ss,
    Rcpp::_ ["ess"] = ess, Rcpp::_ ["condition"] = conditions,
    Rcpp::_ ["status"] = status,
    Rcpp::_ ["trS"] = all_ok ? trS : NA_REAL,
    Rcpp::_ ["trStS"] = all_ok ? trStS : NA_REAL);
}
