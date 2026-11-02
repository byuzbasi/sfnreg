testthat::test_that("Monte Carlo tails retain negative values and include ties", {
  testthat::expect_equal(anova_bootstrap_tail(0, rep(0, 9)), 1)
  testthat::expect_equal(anova_bootstrap_tail(2, 0:1), 1/3)
  testthat::expect_equal(anova_bootstrap_tail(-2, c(-3, -2, -1)), 3/4)
  testthat::expect_equal(anova_bootstrap_tail(100, seq_len(9)), 0.1)
  testthat::expect_error(anova_bootstrap_tail(1, c(1, NA)), "Invalid")
  testthat::expect_error(anova_bootstrap_tail(1, numeric()), "Invalid")
})

testthat::test_that("known Gaussian covariance and task RNG reproduce the DGP", {
  base <- list(X = matrix(1, 3, 1), geo = as.matrix(stats::dist(c(0, 0.2, 0.7))))
  sim <- list(noise_sd = 2, spatial_error_range = 0.2)
  iid <- anova_bootstrap_covariance(base, sim, "independent")
  spatial <- anova_bootstrap_covariance(base, sim, "spatial")
  testthat::expect_equal(iid, diag(4, 3))
  testthat::expect_equal(spatial[1, 2], 4 * exp(-1))
  testthat::expect_equal(unname(diag(spatial)), rep(4 * (1 + 1e-10), 3))
  testthat::expect_equal(crossprod(chol(spatial)), spatial, tolerance = 1e-12)
  seed <- anova_bootstrap_seed(20260926, 5, "GWR", "spatial", 1)
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  expected <- as.numeric(t(chol(spatial)) %*% stats::rnorm(3))
  set.seed(918); before <- .Random.seed; kind <- RNGkind()
  testthat::expect_identical(anova_bootstrap_noise(seed, spatial), expected)
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_identical(RNGkind(), kind)
  testthat::expect_identical(anova_bootstrap_noise(seed, spatial), expected)
  keys <- expand.grid(reference = c("GWR", "Elastic"),
    error = c("independent", "spatial"), draw = 1:9, stringsAsFactors = FALSE)
  seeds <- vapply(seq_len(nrow(keys)), function(k) anova_bootstrap_seed(20260926, 5,
    keys$reference[k], keys$error[k], keys$draw[k]), integer(1))
  testthat::expect_equal(length(unique(seeds)), 36)
  testthat::expect_error(anova_bootstrap_noise(seed, matrix(c(1, 2, 0, 1), 2)), "Invalid")
  testthat::expect_error(anova_bootstrap_covariance(base, sim, "permutation"), "Invalid")
  testthat::expect_equal(anova_bootstrap_noise(seed, 2.5^2 * spatial),
    2.5 * expected, tolerance = 1e-12)
  for (bad in list(matrix(numeric(), 0, 0), matrix(TRUE, 3, 3), spatial + 0i))
    testthat::expect_error(anova_bootstrap_noise(seed, bad), "Invalid")
  testthat::expect_error(anova_bootstrap_noise(seed, matrix(1, 3, 3)), "positive definite")
  for (bad in list(1.5, 0, -1, .Machine$integer.max + 1, NA_real_, "1")) {
    testthat::expect_error(anova_bootstrap_seed(bad, 5, "GWR", "spatial", 1), "Invalid")
    testthat::expect_error(anova_bootstrap_noise(bad, spatial), "Invalid")
  }
  testthat::expect_error(anova_bootstrap_seed(1, 5.5, "GWR", "spatial", 1), "Invalid")
  testthat::expect_error(anova_bootstrap_seed(1, 5, "GWR", "spatial", 1.5), "Invalid")
  testthat::expect_error(anova_bootstrap_covariance(
    within(base, geo <- geo[-1, -1]), sim, "spatial"), "covariance distances")
})

testthat::test_that("each response is retuned and the RSS contrast is reproducible", {
  set.seed(929)
  n <- 24L
  coords <- matrix(stats::runif(n * 2), n, 2)
  X <- cbind(intercept = 1, x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  y <- as.numeric(X %*% c(1, 1, -0.5) + stats::rnorm(n))
  distances <- list(geo = as.matrix(stats::dist(coords)),
    elastic = as.matrix(stats::dist(stats::rnorm(n))))
  cfg <- test_config$validation
  cfg$grid_size <- 2L; cfg$grid_expansions <- 0L; cfg$inner_folds <- 2L
  cfg$min_ess <- 6; cfg$ess_per_parameter <- 1.5; cfg$target_ess_check <- TRUE
  pair <- anova_bootstrap_pair(X, y, distances, coords, cfg, "GWR")
  testthat::expect_true(validate_anova_bootstrap_pair(pair, X, y, distances, coords, cfg, "GWR"))
  maps <- full_local_maps(X, y, distances, coords, cfg)
  table <- anova_diagnostics(X, y, distances, maps, cfg)
  testthat::expect_equal(pair$statistic,
    table$comparisons$RSS_reduction[table$comparisons$reference == "GWR"], tolerance = 1e-10)
  changed_y <- y + 2 * X[, 2] * sin(coords[, 1] * 5)
  second <- anova_bootstrap_pair(X, changed_y, distances, coords, cfg, "GWR")
  for (m in c("GWR", "GEWR")) {
    h <- tune_bandwidth(X, changed_y, distances$geo, distances$elastic,
      coords, seq_len(n), m, cfg)
    h <- target_supported_bandwidth(h, distances$geo, distances$elastic,
      seq_len(n), seq_len(n), cfg, ncol(X))
    testthat::expect_identical(second$fits[[m]]$tuning, h)
    testthat::expect_false(identical(pair$fits[[m]]$tuning$surface$MSE,
      second$fits[[m]]$tuning$surface$MSE))
  }
  elastic <- anova_bootstrap_pair(X, y, distances, coords, cfg, "Elastic")
  testthat::expect_true(validate_anova_bootstrap_pair(elastic, X, y, distances, coords, cfg, "Elastic"))
  tampered <- pair; tampered$statistic <- pair$statistic + 1
  testthat::expect_error(validate_anova_bootstrap_pair(tampered, X, y, distances, coords,
    cfg, "GWR"), "RSS statistic differs")
  tampered <- pair; tampered$fits$GEWR$diagnostics$fit$prediction[1] <- 999
  testthat::expect_error(validate_anova_bootstrap_pair(tampered, X, y, distances, coords,
    cfg, "GWR"), "smoother diagnostics differ")
  bad_X <- cbind(X, duplicate = X[, 2])
  testthat::expect_error(anova_bootstrap_pair(bad_X, y, distances, coords, cfg, "GWR"),
    "no valid bandwidth")
  testthat::expect_error(anova_bootstrap_pair(X, y, distances, coords[-1, ], cfg, "GWR"),
    "coordinates")
  tampered <- pair; tampered$fits$GEWR$tuning$surface$outer_min_ess[1] <- -1
  testthat::expect_error(validate_anova_bootstrap_pair(tampered, X, y, distances, coords,
    cfg, "GWR"), "target-support diagnostics differ")
  # Retuning respects response units, including the full finite CV surface.
  shifted <- anova_bootstrap_pair(X, 7 + 2.5 * y, distances, coords, cfg, "GWR")
  for (m in names(pair$fits)) {
    testthat::expect_equal(c(shifted$fits[[m]]$tuning$hg, shifted$fits[[m]]$tuning$he),
      c(pair$fits[[m]]$tuning$hg, pair$fits[[m]]$tuning$he))
    testthat::expect_equal(shifted$fits[[m]]$tuning$surface$MSE,
      2.5^2 * pair$fits[[m]]$tuning$surface$MSE, tolerance = 1e-9)
  }
  testthat::expect_equal(shifted$statistic, 2.5^2 * pair$statistic, tolerance = 1e-9)
  # One resample exercises the same affine property with the covariance rescaled.
  Sigma <- diag(0.4^2, n)
  mu <- pair$fits$GWR$diagnostics$fit$prediction
  resample <- anova_bootstrap_pair(X, mu + anova_bootstrap_noise(930, Sigma),
    distances, coords, cfg, "GWR")
  rescaled <- anova_bootstrap_pair(X, 7 + 2.5 * mu +
    anova_bootstrap_noise(930, 2.5^2 * Sigma), distances, coords, cfg, "GWR")
  testthat::expect_equal(rescaled$statistic, 2.5^2 * resample$statistic, tolerance = 1e-9)
  testthat::expect_equal(anova_bootstrap_tail(shifted$statistic, rescaled$statistic),
    anova_bootstrap_tail(pair$statistic, resample$statistic))
  cfg$target_ess_check <- FALSE; cfg$min_ess <- 0; cfg$ess_per_parameter <- 0
  unscreened <- anova_bootstrap_pair(X, y, distances, coords, cfg, "GWR")
  testthat::expect_true(validate_anova_bootstrap_pair(
    unscreened, X, y, distances, coords, cfg, "GWR"))
})

testthat::test_that("inference metadata keeps conditional, oracle and plugin claims separate", {
  contract <- anova_inference_contract()
  testthat::expect_identical(contract$inference_gate, "NOT_EVALUATED")
  testthat::expect_false(contract$significance_decision)
  testthat::expect_match(contract$conditional, "no_F_reference")
  testthat::expect_match(contract$oracle, "fully_specified")
  testthat::expect_match(contract$plugin, "requires_size_calibration")
})
