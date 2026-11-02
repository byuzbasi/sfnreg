testthat::test_that("the two-bandwidth kernel has the requested product geometry", {
  dg <- c(0, 1, 0, 1)
  de <- c(0, 0, 2, 2)
  w <- kernel_weights(dg, de, hg = 1, he = 2)
  reference <- exp(-0.5 * ((dg / 1)^2 + (de / 2)^2))
  testthat::expect_equal(w / w[1], reference / reference[1], tolerance = 1e-14)
  testthat::expect_equal(w[4] / w[1], (w[2] / w[1]) * (w[3] / w[1]),
                         tolerance = 1e-14)
  testthat::expect_equal(kernel_weights(dg, de, Inf, 2),
                         kernel_weights(rep(0, 4), de, Inf, 2))
})

testthat::test_that("vertical shifts vanish but amplitude scaling remains visible", {
  t <- seq(0, 1, length.out = 36)
  base <- matrix(5 + sin(2 * pi * t), ncol = 1)
  shifted <- prepare_curves(base + 3, grid_size = 51)
  original <- prepare_curves(base, grid_size = 51)
  scaled <- prepare_curves(matrix(5 + 4 * sin(2 * pi * t), ncol = 1), grid_size = 51)
  testthat::expect_equal(original$q, shifted$q, tolerance = 1e-8)
  testthat::expect_equal(scaled$q, 2 * original$q, tolerance = 1e-6)
  testthat::expect_equal(elastic_pair(original$q[, 1], shifted$q[, 1], original$time), 0,
                         tolerance = 1e-7)
  testthat::expect_gt(elastic_pair(original$q[, 1], scaled$q[, 1], original$time), 0.1)
})

testthat::test_that("display warp has its own auditable forward objective", {
  t <- seq(0, 1, length.out = 101)
  q <- cos(2 * pi * t)
  gamma <- expm1(-0.7 * t) / expm1(-0.7)
  warped <- warp_action(q, t, gamma)
  fit <- elastic_pair(q, warped, t, return_warp = TRUE)
  realized <- elastic_score(q, warped, t, fit$gamma)
  testthat::expect_true(all(diff(fit$gamma) > 0))
  testthat::expect_equal(c(fit$gamma[1], tail(fit$gamma, 1)), c(0, 1), tolerance = 1e-8)
  testthat::expect_equal(realized, fit$warp_distance, tolerance = 1e-8)
  testthat::expect_lte(fit$distance, fit$warp_distance + 1e-12)
  reverse <- elastic_pair(warped, q, t, return_warp = TRUE)
  testthat::expect_equal(abs(fit$warp_distance - reverse$warp_distance),
                         fit$asymmetry, tolerance = 1e-8)
  testthat::expect_lt(fit$distance, sqrt(trapz(t, (q - warped)^2)))
  testthat::expect_lte(fit$distance,
                        elastic_pair(q, warped, t, method = "DPo") + 1e-12)
})

testthat::test_that("inner CV flags inadmissible ESS without selecting a fitted model", {
  cfg <- test_config$validation
  cfg$inner_folds <- 2L
  cfg$grid_size <- 2L
  cfg$grid_expansions <- 0L
  cfg$min_ess <- 9
  cfg$ess_per_parameter <- 1
  set.seed(406)
  n <- 18L
  coords <- matrix(runif(2 * n), ncol = 2)
  X <- cbind(1, rnorm(n))
  y <- rnorm(n)
  d <- as.matrix(dist(coords))
  tuned <- tune_bandwidth(X, y, d, d, coords, train = seq_len(16),
                          method = "GEWR", validation = cfg)
  testthat::expect_false(tuned$valid)
  testthat::expect_true(all(is.infinite(tuned$surface$MSE)))
  testthat::expect_true(all(tuned$surface$failures == 16L))
  testthat::expect_equal(tuned$surface$failure_low_ess, rep(16L, nrow(tuned$surface)))
  testthat::expect_equal(tuned$surface$min_training_n, rep(8L, nrow(tuned$surface)))
})

testthat::test_that("CV reasons separate deficient rank from insufficient training", {
  cfg <- test_config$validation
  cfg$inner_folds <- 2L
  cfg$grid_size <- 2L
  cfg$grid_expansions <- 0L
  cfg$min_ess <- 0
  cfg$ess_per_parameter <- 0
  coords <- cbind(seq(0, 1, length.out = 16), rep(0, 16))
  x <- seq(-1, 1, length.out = 16)
  X <- cbind(1, x, x)
  d <- as.matrix(dist(coords))
  rank_fit <- tune_bandwidth(X, x^2, d, d, coords, 1:16, "OLS", cfg)
  testthat::expect_equal(rank_fit$surface$failure_rank_deficient, 16L)
  testthat::expect_equal(rank_fit$surface$failure_low_ess, 0L)
  cfg$buffer_km <- 2
  empty_fit <- tune_bandwidth(X, x^2, d, d, coords, 1:16, "OLS", cfg)
  testthat::expect_equal(empty_fit$surface$failure_insufficient_training, 16L)
  testthat::expect_equal(empty_fit$surface$min_training_n, 0L)
  testthat::expect_true(is.na(empty_fit$surface$min_ess))
  reason_names <- c("failure_low_ess", "failure_rank_deficient",
    "failure_insufficient_training", "failure_invalid_weights", "failure_other")
  for (fit in list(rank_fit, empty_fit)) {
    testthat::expect_equal(rowSums(fit$surface[, reason_names, drop = FALSE]),
                           as.numeric(fit$surface$failures))
    testthat::expect_false(fit$valid)
  }
})
