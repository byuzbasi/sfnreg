testthat::test_that("conditional smoother matches independent weighted hat rows", {
  set.seed(927)
  n <- 24L
  X <- cbind(1, matrix(rnorm(2 * n), n, 2))
  y <- as.numeric(X %*% c(0.5, -1, 2) + rnorm(n))
  geo <- as.matrix(stats::dist(matrix(runif(2 * n), n, 2)))
  elastic <- as.matrix(stats::dist(matrix(rnorm(3 * n), n, 3)))
  cfg <- test_config$validation
  cfg$min_ess <- 0
  cfg$ess_per_parameter <- 0
  d <- list(geo = geo, elastic = elastic)
  h <- c(0.7, 1.4)
  observed <- smoother_diagnostics(X, y, d, h[1], h[2], cfg)
  S <- matrix(0, n, n)
  for (i in seq_len(n)) {
    w <- exp(-0.5 * ((geo[i, ] / h[1])^2 + (elastic[i, ] / h[2])^2))
    S[i, ] <- as.numeric(X[i, , drop = FALSE] %*%
      solve(crossprod(X, X * w), t(X) %*% diag(w)))
  }
  testthat::expect_equal(observed$fit$prediction,
                         as.numeric(S %*% y), tolerance = 1e-9)
  testthat::expect_equal(observed$fit$leverage,
                         diag(S), tolerance = 1e-9)
  testthat::expect_equal(observed$trS, sum(diag(S)), tolerance = 1e-9)
  testthat::expect_equal(observed$trStS, sum(S^2), tolerance = 1e-9)
  testthat::expect_equal(observed$residual_df,
                         sum((diag(n) - S)^2), tolerance = 1e-9)
  testthat::expect_equal(observed$RSS,
                         sum((y - S %*% y)^2), tolerance = 1e-9)
  testthat::expect_equal(observed$MS,
                         observed$RSS / observed$residual_df)
  Q <- crossprod(diag(n) - S)
  testthat::expect_equal(S %*% X, X, tolerance = 1e-9)
  testthat::expect_equal(observed$RSS, as.numeric(crossprod(y, Q %*% y)), tolerance = 1e-9)
  testthat::expect_equal(observed$residual_df, sum(diag(Q)), tolerance = 1e-9)
  # With an intercept, a response shift and unit change leave S and df fixed.
  transformed <- smoother_diagnostics(X, 7 - 2.5 * y, d, h[1], h[2], cfg)
  testthat::expect_equal(transformed$fit$prediction,
    7 - 2.5 * observed$fit$prediction, tolerance = 1e-9)
  testthat::expect_equal(transformed$RSS, 2.5^2 * observed$RSS, tolerance = 1e-9)
  testthat::expect_equal(transformed$residual_df, observed$residual_df)
  units <- smoother_diagnostics(X, y,
    list(geo = geo * 1000, elastic = elastic * 3), h[1] * 1000, h[2] * 3, cfg)
  testthat::expect_equal(units, observed, tolerance = 1e-9)
})

testthat::test_that("smoother limits, OLS degrees of freedom, and paired ANOVA samples hold", {
  set.seed(928)
  n <- 30L
  X <- cbind(1, matrix(rnorm(2 * n), n, 2))
  y <- as.numeric(X %*% c(1, 0.5, -0.2) + rnorm(n))
  geo <- as.matrix(stats::dist(matrix(runif(2 * n), n, 2)))
  elastic <- as.matrix(stats::dist(matrix(rnorm(2 * n), n, 2)))
  d <- list(geo = geo, elastic = elastic)
  cfg <- test_config$validation
  cfg$min_ess <- 0
  cfg$ess_per_parameter <- 0
  ols <- smoother_diagnostics(X, y, d, Inf, Inf, cfg)
  H <- X %*% solve(crossprod(X), t(X))
  testthat::expect_equal(ols$fit$prediction,
                         as.numeric(H %*% y), tolerance = 1e-10)
  testthat::expect_equal(ols$trS, ncol(X), tolerance = 1e-10)
  testthat::expect_equal(ols$residual_df, n - ncol(X), tolerance = 1e-10)
  testthat::expect_equal(
    smoother_diagnostics(X, y, d, 1, Inf, cfg)$fit$prediction,
    smoother_diagnostics(X, y, list(geo = geo, elastic = geo), 1, Inf, cfg)$fit$prediction)
  testthat::expect_equal(
    smoother_diagnostics(X, y, d, Inf, 1, cfg)$fit$prediction,
    smoother_diagnostics(X, y, list(geo = elastic, elastic = elastic), Inf, 1, cfg)$fit$prediction)
  bandwidths <- list(OLS = c(Inf, Inf), GWR = c(1, Inf),
                     Elastic = c(Inf, 1), GEWR = c(1, 1))
  maps <- lapply(bandwidths, function(h) list(
    tuning = list(hg = h[1], he = h[2], valid = TRUE),
    fit = predict_local(X, y, geo, elastic, seq_len(n), seq_len(n),
                        h[1], h[2], cfg)))
  table <- anova_diagnostics(X, y, d, maps, cfg)
  testthat::expect_identical(table$models$method, names(bandwidths))
  testthat::expect_equal(table$models$RSS[1], ols$RSS, tolerance = 1e-10)
  testthat::expect_true(all(table$models$n == n))
  testthat::expect_equal(table$comparisons$RSS_reduction,
    table$comparisons$reference_RSS - table$comparisons$candidate_RSS)
  testthat::expect_equal(nrow(table$points), length(bandwidths) * n)
  testthat::expect_error(
    smoother_diagnostics(X, y, d, 1e-4, 1e-4,
                         within(cfg, min_ess <- n)), "every full-sample")
  wrong <- maps; wrong$GWR <- maps$GEWR
  testthat::expect_error(anova_diagnostics(X, y, d, wrong, cfg), "infinite elastic")
  wrong <- maps; wrong$OLS <- maps$Elastic
  testthat::expect_error(anova_diagnostics(X, y, d, wrong, cfg), "infinite elastic")
  wrong <- maps; wrong$Elastic <- maps$GEWR
  testthat::expect_error(anova_diagnostics(X, y, d, wrong, cfg), "infinite geographic")
})

testthat::test_that("ANOVA fails on misaligned or malformed samples without repairing them", {
  n <- 12L; X <- cbind(1, seq_len(n)); y <- sin(seq_len(n))
  d <- as.matrix(stats::dist(seq_len(n)))
  cfg <- test_config$validation; cfg$min_ess <- 0; cfg$ess_per_parameter <- 0
  fit <- function(X = X0, y = y0, geo = d0, elastic = d0, hg = Inf, he = Inf)
    smoother_diagnostics(X, y, list(geo = geo, elastic = elastic), hg, he, cfg)
  X0 <- X; y0 <- y; d0 <- d
  for (bad in list(matrix(y), y[-1], y + 0i, replace(y, 1, NA), as.character(y)))
    testthat::expect_error(fit(y = bad), "Invalid ANOVA inputs")
  for (bad in list(d[-1, -1], d[, -1], d + 0i, replace(d, 1, NA),
                   replace(d, 1, 1), replace(d, 2, -1), replace(d, 2, 999)))
    testthat::expect_error(fit(elastic = bad), "Invalid ANOVA distance")
  for (bad in list(0, -Inf, NA_real_, c(1, 2), 1 + 0i))
    testthat::expect_error(fit(hg = bad), "Invalid ANOVA bandwidths")
  rownames(X) <- rownames(d)
  testthat::expect_equal(fit(X = X), fit())
  testthat::expect_error(fit(X = X[n:1, ]), "labels/order differ")
  testthat::expect_error(fit(y = setNames(y, rev(rownames(d)))), "labels/order differ")
  permuted <- d[n:1, n:1]
  testthat::expect_error(fit(elastic = permuted), "labels/order differ")
})
