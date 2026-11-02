calibration_test_config <- function(mode) list(protocol_version = "gewr-anova-calibration-v1",
  execution_mode = mode, seed = 20260926L, covariance = "known_simulation", alpha = 0.05,
  runtime = list(workers = 1L, progress_seconds = 30),
  source_ids = if (mode == "smoke") 5L else 5:8,
  response_repetitions = if (mode == "smoke") 1L else 5L,
  bootstrap_draws = if (mode == "smoke") 9L else 99L)

testthat::test_that("calibration inventory respects nulls, pairing, and frozen scope", {
  smoke <- calibration_test_config("smoke")
  pilot <- calibration_test_config("pilot")
  s <- calibration_plan(smoke); p <- calibration_plan(pilot)
  testthat::expect_equal(nrow(s$tasks), 232L)
  testthat::expect_equal(nrow(p$tasks), 47840L)
  testthat::expect_equal(nrow(p$cases), 320L)
  testthat::expect_equal(sum(p$cases$null), 160L)
  testthat::expect_equal(length(unique(s$tasks$rng_stream)), 152L)
  testthat::expect_equal(sort(unique(p$tasks$rng_stream)), seq_len(31840L))
  testthat::expect_true(all(p$cases$null[p$tasks$case_id[p$tasks$mean_mode == "oracle"]]))
  testthat::expect_equal(as.numeric(table(p$cases$observed_stream)), rep(2, 160))
  # Smoke draws occupy the same reserved streams as the matching pilot cells.
  key <- function(cases) paste(cases$source_id, cases$response_rep, cases$scenario,
    cases$error, cases$reference)
  for (k in seq_len(nrow(s$cases))) {
    i <- match(key(s$cases[k, ]), key(p$cases))
    a <- s$tasks[s$tasks$case_id == k, c("mean_mode", "draw", "rng_stream")]
    b <- p$tasks[p$tasks$case_id == i & p$tasks$draw <= 9, names(a)]
    testthat::expect_equal(unname(as.matrix(a)), unname(as.matrix(b)))
  }
  bad <- pilot; bad$bootstrap_draws <- 9
  testthat::expect_error(calibration_plan(bad), "bootstrap count")
  bad <- smoke; bad$source_ids <- 5.1
  testthat::expect_error(calibration_plan(bad), "source or response")
  testthat::expect_error(calibration_is_null("GTWR", "GWR"), "hypothesis")
})

testthat::test_that("reserved RNG streams are reproducible and isolated from caller state", {
  set.seed(930); before <- .Random.seed; kind <- RNGkind()
  streams <- calibration_streams(20260926)
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_identical(RNGkind(), kind)
  testthat::expect_identical(streams, calibration_streams(20260926))
  testthat::expect_equal(anyDuplicated(as.data.frame(streams)), 0L)
  testthat::expect_equal(unname(streams[2, ]),
    unname(parallel::nextRNGStream(streams[1, ])))
  Sigma <- matrix(c(2, .3, .3, 1), 2)
  noise <- calibration_noise(streams[17, ], Sigma)
  expected <- with_calibration_rng({
    assign(".Random.seed", streams[17, ], envir = .GlobalEnv)
    as.numeric(t(chol(Sigma)) %*% stats::rnorm(2))
  })
  testthat::expect_identical(noise, expected)
  testthat::expect_identical(calibration_noise(streams[17, ], Sigma), noise)
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_identical(RNGkind(), kind)
  testthat::expect_false(identical(noise, calibration_noise(streams[18, ], Sigma)))
  testthat::expect_error(calibration_noise(1L, Sigma), "Invalid")
  testthat::expect_error(calibration_noise(streams[1, ], matrix(1, 2, 2)), "positive definite")
})

testthat::test_that("rates keep design strata and finite-repetition uncertainty explicit", {
  cfg <- calibration_test_config("pilot")
  d <- expand.grid(source_id = 5:8, response_rep = 1:5)
  d$scenario <- "geography"; d$error <- "independent"; d$reference <- "GWR"
  d$null <- TRUE; d$mean_mode <- "plugin"
  d$reject <- d$response_rep <= d$source_id - 5L
  r <- calibration_rates(d, cfg)
  testthat::expect_equal(r$rates_by_design$rejection_rate, c(0, .2, .4, .6))
  testthat::expect_equal(r$rates_by_design$upper_95[1], 1 - .025^(1/5))
  testthat::expect_equal(r$rates_fixed_design_average$mean_rate, .3)
  testthat::expect_equal(r$rates_fixed_design_average$stratified_MCSE,
    sqrt(sum(c(0, .2, .4, .6) * (1 - c(0, .2, .4, .6)) / 4)) / 4)
  testthat::expect_true(r$rates_fixed_design_average$MCSE_may_be_zero_from_sparse_counts)
  testthat::expect_error(calibration_rates(d[-1, ], cfg), "Incomplete")
  d$null <- FALSE
  testthat::expect_true(all(calibration_rates(d, cfg)$rates_by_design$interpretation ==
    "alternative_rejection_not_validated_power"))
  testthat::expect_identical(calibration_contract(cfg)$inference_gate, "NOT_VALIDATED")
  # The one-response smoke has an entirely missing numeric MCSE column.
  cfg <- calibration_test_config("smoke")
  d <- d[d$source_id == 5 & d$response_rep == 1, ]
  one <- calibration_rates(d, cfg)$rates_by_design
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  utils::write.csv(one, path, row.names = FALSE, na = "")
  testthat::expect_identical(calibration_read_table(path, one), one)
})
