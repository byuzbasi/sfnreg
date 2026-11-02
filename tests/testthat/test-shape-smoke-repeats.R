# Repository-only workflow tests. Installed-package tests have no research runs.
testthat::test_that("shape diagnostics compare group identities without depending on collation", {
  expected <- data.frame(grid="dense", n=96L, replication=2L, scenario="joint",
    error="spatial", method=c("GEWR", "GeoL2"), fold=1L, min_ess=c(10, 12))
  testthat::expect_true(shape_smoke_table_equal(expected[2:1, ], expected, "selected_neighbourhoods"))
  wrong <- expected; wrong$min_ess[1] <- 11
  testthat::expect_false(shape_smoke_table_equal(wrong, expected, "selected_neighbourhoods"))
  testthat::expect_false(shape_smoke_table_equal(expected[1:1, ], expected, "selected_neighbourhoods"))
  testthat::expect_false(shape_smoke_table_equal(expected[c(1,1), ], expected, "selected_neighbourhoods"))
  wrong <- expected; wrong$replication <- 3L
  testthat::expect_false(shape_smoke_table_equal(wrong, expected, "selected_neighbourhoods"))
})

testthat::test_that("repeat smoke preserves the design and freezes IDs and seeds", {
  original_path <- test_config_path("simulation-shape-smoke-v1.yml")
  testthat::skip_if_not(file.exists(original_path))
  original <- yaml::read_yaml(original_path)
  testthat::expect_identical(shape_smoke_tasks(original), cbind(grid="dense", simulation_tasks(original)))
  seeds <- c(29863233L, 29864242L)
  for (id in 2:3) {
    cfg <- yaml::read_yaml(test_config_path(sprintf("simulation-shape-smoke-rep%d-v1.yml", id)))
    equivalent <- cfg
    equivalent$protocol_version <- original$protocol_version
    equivalent$simulation$replication_id <- NULL
    testthat::expect_identical(equivalent, original)
    tasks <- shape_smoke_tasks(cfg)
    testthat::expect_identical(unique(tasks$replication), id)
    testthat::expect_equal(nrow(tasks), 8L)
    testthat::expect_identical(task_seed(cfg$seed, 96L, id), seeds[id-1L])
    # Real data generation is cheap; no elastic alignment or regression is run.
    actual <- simulate_shape_base(96L, shape_smoke_replication(cfg), cfg)
    testthat::expect_identical(actual, simulate_shape_base(96L, id, original))
    testthat::expect_identical(dim(actual$monthly), c(36L, 96L))
    testthat::expect_identical(actual$seed, seeds[id-1L])
    testthat::expect_identical(shape_geometry_inputs(cfg), shape_geometry_inputs(original))
    for (bad in list(1L, 4L, NA_integer_, 2.5, "2", c(2L, 3L))) {
      altered <- cfg; altered$simulation$replication_id <- bad
      testthat::expect_error(shape_smoke_replication(altered), "prespecified replication IDs")
    }
    altered <- cfg; altered$simulation$replications <- 2L
    testthat::expect_error(shape_smoke_replication(altered), "one-replication smoke")
  }
  original$simulation$replication_id <- 2L
  testthat::expect_error(shape_smoke_replication(original), "historical v1")
})

testthat::test_that("repeat smoke routes, checkpoints and verifies without new numerical fits", {
  root <- test_research_root()
  source_path <- file.path(root, "results/gewr-shape-smoke-20260928-v1")
  testthat::skip_if_not(file.exists(file.path(source_path, "COMPLETED")))
  check_workflow <- function() {
    previous <- setwd(root); on.exit(setwd(previous), add=TRUE)
    source <- read_shape_smoke_report(source_path)
    metadata <- jsonlite::read_json(file.path(source_path, "run.json"), simplifyVector=TRUE)
    record <- read_shard(file.path(source_path, "base.rds"), metadata$signature)
    geometry <- setNames(lapply(c("analytic", "smoothed", "noisy"), function(stage)
      read_shard(file.path(source_path, "geometry", paste0(stage, ".rds")), metadata$signature)),
      c("analytic", "smoothed", "noisy"))
    scratch <- tempfile("gewr-routing-test-"); dir.create(scratch)
    on.exit(unlink(scratch, recursive=TRUE), add=TRUE)
    # Saved numerical results are TEST FIXTURES ONLY. Rebinding occurs only in
    # this runner's private environment. These are not new simulation results.
    for (id in 2:3) {
      cfg_path <- sprintf("config/simulation-shape-smoke-rep%d-v1.yml", id)
      cfg <- yaml::read_yaml(cfg_path)
      env <- new.env(parent=environment(run_shape_smoke))
      runner <- run_shape_smoke; environment(runner) <- env
      fixture_base <- record$base; fixture_base$seed <- task_seed(cfg$seed, 96L, id)
      env$simulate_shape_base <- function(n, replication, config) {
        stopifnot(n == 96L, identical(replication, id), identical(config, cfg))
        fixture_base
      }
      fit_calls <- 0L
      matching_value <- function(y) {
        match <- which(vapply(source$values, function(v) identical(y,
          simulation_response(record$base, v$task$scenario, v$task$error, cfg)$y), logical(1)))
        stopifnot(length(match) == 1L)
        source$values[[match]]
      }
      env$simulation_diagnostic_cv <- function(base, y, distances, curves, validation, heartbeat) {
        fit_calls <<- fit_calls + 1L
        matching_value(y)$cv
      }
      env$shape_recovery <- function(base, response, distances, curves, validation, heartbeat) {
        value <- matching_value(response$y)
        list(recovery=value$recovery, maps=value$maps)
      }
      env$distance_matrices <- function(curves, geo, config, checkpoint_dir, signature,
                                        heartbeat, stop_after=Inf) {
        if (ncol(curves$q) == 12L) return(geometry[[basename(checkpoint_dir)]])
        stopifnot(identical(basename(checkpoint_dir), paste0("96-", id)))
        pairs <- which(upper.tri(geo), arr.ind=TRUE)
        chunks <- split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs))/config$functional$pair_chunk_size))
        fresh <- 0L
        for (chunk in seq_along(chunks)) {
          path <- file.path(checkpoint_dir, sprintf("pair-%06d.rds", chunk))
          if (is.null(read_shard(path, signature))) {
            ij <- pairs[chunks[[chunk]], , drop=FALSE]
            value <- list(pairs=ij, values=cbind(record$distances$elastic[ij],
              record$distances$l2[ij], record$distances$srsf[ij], 0))
            save_shard(value, path, signature); fresh <- fresh + 1L
          }
          heartbeat(chunk, length(chunks))
          if (fresh >= stop_after) stop("Intentional fixture checkpoint interruption")
        }
        record$distances
      }
      env$report_shape_geometry <- function(...) invisible(NULL)
      env$report_simulation_diagnostic <- function(...) invisible(NULL)
      env$report_shape_recovery <- function(...) invisible(NULL)
      output <- file.path(scratch, paste0("fixture-only-rep", id))
      testthat::expect_error(runner(cfg_path, output, stop_after_chunks=1L), "fixture checkpoint interruption")
      chunk_path <- file.path(output, "distance_chunks", paste0("96-", id), "pair-000001.rds")
      chunk_hash <- sha256(chunk_path)
      progress <- jsonlite::read_json(file.path(output, "progress.json"), simplifyVector=TRUE)
      testthat::expect_identical(progress$status, "FAILED")
      testthat::expect_equal(progress$completed, 1L)
      testthat::expect_false(file.exists(file.path(output, "COMPLETED")))
      testthat::expect_error(runner(cfg_path, output, resume=TRUE, stop_after_tasks=1L),
        "Intentional shape smoke interruption after validated task checkpoint")
      task_path <- file.path(output, "tasks", "task-00001.rds")
      task_hash <- sha256(task_path)
      gate <- runner(cfg_path, output, resume=TRUE)
      testthat::expect_identical(gate$technical_gate, "PASS")
      testthat::expect_equal(gate$validated_tasks, 8L)
      testthat::expect_identical(sha256(chunk_path), chunk_hash)
      testthat::expect_identical(sha256(task_path), task_hash)
      testthat::expect_identical(yaml::read_yaml(file.path(output, "config.yml")), cfg)
      saved <- read_shape_smoke_report(output)
      testthat::expect_identical(saved$replication, id)
      testthat::expect_identical(saved$seed, task_seed(cfg$seed, 96L, id))
      testthat::expect_identical(unique(saved$tables$metrics$replication), id)
      testthat::expect_equal(nrow(saved$tables$predictions), 5376L)
      testthat::expect_equal(fit_calls, 8L)
      testthat::expect_identical(runner(cfg_path, output, verify=TRUE), gate)
      testthat::expect_identical(runner(cfg_path, output, resume=TRUE), gate)
      testthat::expect_equal(fit_calls, 8L)
      testthat::expect_error(runner(cfg_path, output), "refusing overwrite")
      altered <- cfg; altered$simulation$replication_id <- 5L - id
      testthat::expect_error(new_run(output, altered, resume=TRUE), "Resume signature mismatch")
      testthat::expect_false(dir.exists(file.path(output, ".lock")))
      progress <- jsonlite::read_json(file.path(output, "progress.json"), simplifyVector=TRUE)
      testthat::expect_identical(progress$status, "COMPLETED")
      utils::write.csv(data.frame(corrupt=TRUE), file.path(output, "metrics.csv"), row.names=FALSE)
      testthat::expect_error(read_shape_smoke_report(output), "Manifest mismatch")
    }
    verify_manifest(source_path)
  }
  check_workflow()
})
