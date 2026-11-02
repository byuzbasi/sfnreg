null_test_cfg <- function(mode) yaml::read_yaml(test_config_path(
  paste0("anova-null-calibration-", mode, "-v2.yml")))

testthat::test_that("v2 preserves null restrictions and paired response streams", {
  s <- null_v2_plan(null_test_cfg("smoke")); p <- null_v2_plan(null_test_cfg("pilot"))
  testthat::expect_equal(nrow(s$cases), 8L)
  testthat::expect_equal(nrow(s$tasks), 152L)
  testthat::expect_equal(nrow(p$cases), 800L)
  testthat::expect_equal(nrow(p$tasks), 159200L)
  testthat::expect_true(all(p$cases$null))
  testthat::expect_false(any(p$cases$scenario == "joint"))
  testthat::expect_true(all(p$tasks$rng_stream > 31840L & p$tasks$rng_stream <= 191040L))
  testthat::expect_equal(length(unique(p$tasks$rng_stream)), 79800L)
  neither <- p$cases[p$cases$scenario == "neither", ]
  testthat::expect_equal(as.numeric(table(neither$observed_stream)), rep(2, 200))
  key <- function(c) paste(c$source_id, c$response_rep, c$scenario, c$error, c$reference)
  for (k in seq_len(nrow(s$cases))) {
    i <- match(key(s$cases[k, ]), key(p$cases))
    a <- s$tasks[s$tasks$case_id == k, c("mean_mode", "draw", "rng_stream")]
    b <- p$tasks[p$tasks$case_id == i & p$tasks$draw <= 9, names(a)]
    testthat::expect_equal(unname(as.matrix(a)), unname(as.matrix(b)))
  }
  bad <- null_test_cfg("pilot"); bad$response_repetitions <- 26L
  testthat::expect_error(null_v2_plan(bad), "Invalid null v2 design")
  bad <- null_test_cfg("smoke"); bad$bootstrap_draws <- 99L
  testthat::expect_error(null_v2_plan(bad), "bootstrap count")
})

testthat::test_that("v2 leaves historical RNG reservation unchanged", {
  set.seed(405); before <- .Random.seed
  new <- null_v2_streams(20260926)
  testthat::expect_identical(.Random.seed, before)
  old <- calibration_streams(20260926)
  testthat::expect_identical(new[1:31840, ], old)
  testthat::expect_identical(unname(new[31841, ]),
    unname(parallel::nextRNGStream(old[31840, ])))
  testthat::expect_equal(anyDuplicated(as.data.frame(new)), 0L)
})

testthat::test_that("portable hashing ignores named-list order but preserves values", {
  testthat::expect_identical(null_v2_hash(list(a=1L,b=list(z=2))),
    null_v2_hash(list(b=list(z=2),a=1)))
  testthat::expect_false(identical(null_v2_hash(list(a=1)), null_v2_hash(list(a=2))))
})

testthat::test_that("cross-node lock recovery requires positive scheduler evidence", {
  testthat::expect_true(null_v2_slurm_terminal(character(),"TIMEOUT"))
  testthat::expect_true(null_v2_slurm_terminal(character(),"COMPLETED"))
  testthat::expect_false(null_v2_slurm_terminal("RUNNING","COMPLETED"))
  testthat::expect_false(null_v2_slurm_terminal(character(),character()))
  testthat::expect_false(null_v2_slurm_terminal(character(),"RUNNING"))
  testthat::expect_false(null_v2_slurm_terminal(character(),c("FAILED","COMPLETED")))
})

testthat::test_that("corrupted or foreign task envelopes cannot be reused", {
  path <- tempfile(fileext=".rds")
  on.exit(unlink(path),add=TRUE)
  saveRDS(list(signature="expected",payload_sha256="corrupt",value=list(x=1)),path)
  testthat::expect_error(read_shard(path,"expected"),"Invalid shard")
  saveRDS(list(signature="foreign",payload_sha256=object_hash(list(x=1)),value=list(x=1)),path)
  testthat::expect_error(read_shard(path,"expected"),"Invalid shard")
})
