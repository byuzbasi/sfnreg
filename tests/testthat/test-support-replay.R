testthat::test_that("saved shape sources retain their signed seeds and inventories", {
  root <- test_research_root()
  testthat::skip_if_not(file.exists(file.path(root,"results/gewr-shape-smoke-rep3-20260928-v1/COMPLETED")))
  check <- function() {
    before <- setwd(root); on.exit(setwd(before),add=TRUE)
    paths <- c("results/gewr-shape-smoke-20260928-v1",
      sprintf("results/gewr-shape-smoke-rep%d-20260928-v1",2:3))
    for (id in seq_along(paths)) {
      source <- read_shape_support_source(paths[id])
      testthat::expect_identical(source$record$base$seed,task_seed(20260926,96L,id))
      testthat::expect_equal(nrow(source$tasks),8L)
      testthat::expect_identical(source$manifest_hash,sha256(file.path(paths[id],"manifest.csv")))
      diagnostic <- shape_design_diagnostics(source$record$base,source$record$distances,
        source$record$curves,spatial_blocks(source$record$base$coords,3L))
      testthat::expect_equal(nrow(diagnostic$associations),7L)
      testthat::expect_true(all(is.finite(diagnostic$associations$value)))
      testthat::expect_equal(nrow(diagnostic$folds),3L)
      testthat::expect_equal(diagnostic$components$sd[1],diagnostic$components$sd[2])
    }
  }
  check()
})

testthat::test_that("one real replay task checkpoints and rejects accidental overwrite", {
  root <- test_research_root()
  testthat::skip_if_not(file.exists(file.path(root,"results/gewr-shape-smoke-rep3-20260928-v1/COMPLETED")))
  smoke <- function() {
    before <- setwd(root); on.exit(setwd(before),add=TRUE)
    output <- tempfile("gewr-support-replay-smoke-")
    on.exit(unlink(output,recursive=TRUE),add=TRUE)
    source <- "results/gewr-shape-smoke-rep3-20260928-v1"
    source_hash <- sha256(file.path(source,"manifest.csv"))
    testthat::expect_error(run_shape_support_replay(source,output,stop_after_tasks=1L),
      "Intentional support replay interruption")
    path <- file.path(output,"tasks","task-00001.rds")
    meta <- jsonlite::read_json(file.path(output,"run.json"),simplifyVector=TRUE)
    task <- read_shard(path,meta$signature)
    testthat::expect_identical(task$task$replication,3L)
    testthat::expect_identical(task$task$grid,"support")
    testthat::expect_equal(nrow(task$cv$predictions),672L)
    testthat::expect_true(all(task$cv$bandwidths$outer_min_ess>=8-1e-10))
    testthat::expect_equal(sum(!is.finite(task$cv$predictions$prediction)),0L)
    tables <- simulation_diagnostic_tables(list(task))
    testthat::expect_equal(nrow(tables$metrics),7L)
    testthat::expect_true(all(c("outer_supported_candidates","outer_min_ess") %in%
      names(tables$bandwidths)))
    preview <- file.path(output,"preview")
    dir.create(preview)
    report_simulation_diagnostic(tables,preview)
    report_shape_recovery(list(task),preview)
    testthat::expect_true(file.exists(file.path(preview,"metrics.html")))
    testthat::expect_true(file.exists(file.path(preview,"coefficient_recovery.png")))
    testthat::expect_equal(length(list.files(preview,"^cv_surface-.*[.]png$")),1L)
    testthat::expect_false(file.exists(file.path(output,"COMPLETED")))
    testthat::expect_error(run_shape_support_replay(source,output),"refusing overwrite")
    before_shard <- sha256(path)
    testthat::expect_error(run_shape_support_replay(source,output,resume=TRUE,stop_after_tasks=1L),
      "Intentional support replay interruption")
    testthat::expect_identical(sha256(path),before_shard)
    testthat::expect_identical(sha256(file.path(source,"manifest.csv")),source_hash)
    testthat::expect_false(dir.exists(file.path(output,".lock")))
  }
  smoke()
})
