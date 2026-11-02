assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}

trapz <- function(t, y) gewr_trapz_cpp(t, y)

geographic_distance <- function(lonlat) gewr_geographic_cpp(lonlat)

prepare_curves <- function(monthly, df = 10, grid_size = 101L) {
  assert(is.matrix(monthly) && all(is.finite(monthly)), "Curves must be complete")
  t <- seq(0, 1, length.out = nrow(monthly))
  grid <- seq(0, 1, length.out = grid_size)
  f <- q <- matrix(0, grid_size, ncol(monthly), dimnames = list(NULL, colnames(monthly)))
  for (j in seq_len(ncol(monthly))) {
    if (diff(range(monthly[, j])) < 1e-12) {
      f[, j] <- monthly[1, j]
    } else {
      fit <- stats::smooth.spline(t, monthly[, j], df = df)
      f[, j] <- stats::predict(fit, grid)$y
      deriv <- stats::predict(fit, grid, deriv = 1)$y
      q[, j] <- gewr_srsf_cpp(deriv)
    }
  }
  list(time = grid, f = f, q = q, df = df, monthly = monthly)
}

warp_action <- function(q, t, gamma) as.numeric(gewr_warp_cpp(q, t, gamma))

# Integrate the requested SRSF objective for piecewise-linear q and gamma.
# The display-only warp_action values at knots are not an integration rule.
elastic_score <- function(q1, q2, t, gamma)
  gewr_elastic_score_cpp(q1, q2, t, gamma)

# Each candidate is scored on the same unnormalized objective. "DP" retains
# the configured entry point and adds DPo and fourfold-grid DP candidates.
elastic_pair <- function(q1, q2, t, method = "DP", return_warp = FALSE) {
  identity <- elastic_score(q1, q2, t, t)
  if (sum(abs(q1)) < 1e-12 || sum(abs(q2)) < 1e-12 || identity < 1e-12) {
    return(if (return_warp) list(distance = identity, gamma = t, warp_distance = identity,
                                asymmetry = 0, distance_direction = "identity") else identity)
  }
  assert(is.character(method) && length(method) == 1L && !is.na(method),
         "Alignment method must be a single string")
  optimizer_warp <- function(a, b, candidate) {
    if (candidate != "DP_refined")
      return(as.numeric(fdasrvf::optimum.reparam(
        a, t, b, t, method = candidate, lambda = 0)))
    refined_t <- seq(0, 1, length.out = 4L * (length(t) - 1L) + 1L)
    refined_a <- stats::approx(t, a, xout = refined_t, ties = "ordered")$y
    refined_b <- stats::approx(t, b, xout = refined_t, ties = "ordered")$y
    refined_gamma <- as.numeric(fdasrvf::optimum.reparam(
      refined_a, refined_t, refined_b, refined_t, method = "DP", lambda = 0))
    stats::approx(refined_t, refined_gamma, xout = t, ties = "ordered")$y
  }
  directional <- function(a, b) {
    best <- list(distance = identity, gamma = t)
    candidates <- if (identical(method, "DP"))
      c("DP", "DPo", "DP_refined") else method
    for (candidate in candidates) {
      gamma <- optimizer_warp(a, b, candidate)
      assert(length(gamma) == length(t) && all(is.finite(gamma)) &&
               abs(gamma[1]) < 1e-8 && abs(tail(gamma, 1) - 1) < 1e-8,
             "Invalid alignment endpoints")
      assert(all(diff(gamma) > 0), "Non-invertible numerical warp")
      d <- elastic_score(a, b, t, gamma)
      if (d < best$distance) best <- list(distance = d, gamma = gamma)
    }
    best
  }
  forward <- directional(q1, q2)
  reverse <- directional(q2, q1)
  # The symmetric pair distance uses the better directional objective. For display,
  # gamma always warps q2 onto q1; a reverse warp is not inverted numerically.
  distance <- min(forward$distance, reverse$distance)
  if (return_warp) {
    return(list(distance = distance, gamma = forward$gamma,
                warp_distance = forward$distance,
                asymmetry = abs(forward$distance - reverse$distance),
                distance_direction = if (distance >= identity) "identity" else
                  if (forward$distance <= reverse$distance) "forward" else "reverse"))
  }
  distance
}

kernel_weights <- function(dg, de, hg, he) as.numeric(gewr_weights_cpp(dg, de, hg, he))

local_fit <- function(X, y, w, x0, min_ess = 0, rank_tolerance = 1e-10) {
  fit <- gewr_fit_cpp(X, y, w, x0, min_ess, rank_tolerance)
  fit$coefficients <- as.numeric(fit$coefficients)
  fit
}

predict_local <- function(X, y, dg, de, train, test, hg, he, validation) {
  valid_indices <- function(ids) {
    is.numeric(ids) && !is.complex(ids) && is.null(dim(ids)) && length(ids) > 0L &&
      all(is.finite(ids)) && all(ids == floor(ids)) &&
      all(ids >= 1 & ids <= nrow(X) & ids <= .Machine$integer.max) && !anyDuplicated(ids)
  }
  # Validate before coercion: as.integer() would silently truncate fractional indices.
  # Each vector must be unique; overlap between train and test is valid for maps.
  assert(valid_indices(train), "Invalid train indices: use distinct whole-number row indices within X")
  assert(valid_indices(test), "Invalid test indices: use distinct whole-number row indices within X")
  threshold <- max(validation$min_ess, validation$ess_per_parameter * ncol(X))
  fit <- gewr_predict_cpp(X, y, dg, de, as.integer(train - 1L), as.integer(test - 1L),
                         hg, he, threshold, validation$rank_tolerance)
  for (name in c("prediction", "ess", "condition")) fit[[name]] <- as.numeric(fit[[name]])
  fit
}

prediction_metrics <- function(y, prediction) {
  assert(length(y) == length(prediction), "Prediction dimension mismatch")
  if (any(!is.finite(prediction))) return(data.frame(n = length(y), RMSE = NA_real_,
    MAE = NA_real_, R2 = NA_real_, failures = sum(!is.finite(prediction))))
  sst <- sum((y - mean(y))^2)
  data.frame(n = length(y), RMSE = sqrt(mean((y - prediction)^2)),
             MAE = mean(abs(y - prediction)), R2 = if (sst > 0)
               1 - sum((y - prediction)^2) / sst else NA_real_, failures = 0L)
}
