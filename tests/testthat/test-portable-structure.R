# These tests inspect interfaces/resources/state only. They never call a model.
testthat::test_that("portable installed DLL and public interfaces are available", {
  ns<-asNamespace("sfnreg");dll<-getLoadedDLLs()[["sfnreg"]]
  testthat::expect_false(dll[["dynamicLookup"]])
  native<-names(getDLLRegisteredRoutines(dll)$.Call)
  testthat::expect_true(all(paste0("_sfnreg_gewr_batch_",c("create","prepare","predict","cv","info"),"_cpp")%in%native))
  for(n in c("local_fit","predict_local","tune_bandwidth","nested_cv","anova_diagnostics"))
    testthat::expect_true(is.function(getExportedValue("sfnreg",n)))
  testthat::expect_true(is.function(get(".batch_cv_surface",ns)))
})
testthat::test_that("portable test resources authenticate all frozen configurations", {
  m<-test_fixture_manifest();testthat::expect_equal(nrow(m),10L)
  testthat::expect_false(anyDuplicated(m$file)>0L)
  for(name in m$file) {
    p<-test_config_path(name)
    testthat::expect_true(file.exists(p))
    testthat::expect_true(startsWith(normalizePath(p),normalizePath(system.file(package="sfnreg"))))
    testthat::expect_type(yaml::read_yaml(p),"list")
  }
})
testthat::test_that("portable fixtures retain the canonical study and null settings", {
  actual<-yaml::read_yaml(system.file("config","study.yml",package="sfnreg",mustWork=TRUE))
  testthat::expect_identical(test_config,actual)
  for(mode in c("smoke","pilot")) {
    cfg<-yaml::read_yaml(test_config_path(paste0("anova-null-calibration-",mode,"-v2.yml")))
    testthat::expect_identical(cfg$seed,20260926L)
    testthat::expect_identical(cfg$covariance,"known_simulation")
    testthat::expect_equal(cfg$bootstrap_draws,if(mode=="smoke")9 else 99)
  }
})
testthat::test_that("portable fixture lookup rejects external and unknown paths", {
  for(name in c("../study.yml","/tmp/study.yml","config/study.yml","not-present.yml",".."))
    testthat::expect_error(test_config_path(name))
})
testthat::test_that("portable RNG helpers preserve state without drawing values", {
  before<-test_rng_snapshot();test_rng_restore(before)
  testthat::expect_identical(test_rng_snapshot(),before)
  testthat::expect_true(all(c("kind","exists","seed")%in%names(before)))
})
testthat::test_that("portable research fixtures require explicit opt in", {
  enabled<-identical(Sys.getenv("GEWR_TEST_SCOPE","unit"),"research")
  testthat::expect_identical(test_research_enabled(),enabled)
  if(!enabled) {
    z<-tryCatch(test_research_root(),skip=function(e)e)
    testthat::expect_s3_class(z,"skip")
  } else testthat::expect_true(dir.exists(test_research_root()))
})
testthat::test_that("portable batch test has no private driver globals or receipts", {
  p<-test_package_test_path("test-batch-candidate.R")
  symbols<-all.names(parse(p,keep.source=FALSE),functions=TRUE)
  testthat::expect_false(any(c("ep_rng","ep_restore_rng","pa_root","pa_signature",
    "pa_fixture_receipt","save_shard",".GlobalEnv")%in%symbols))
  testthat::expect_true(all(c("test_rng_snapshot","test_rng_restore")%in%symbols))
})
testthat::test_that("portable helper and numerical tests remain installed", {
  path<-test_package_test_path()
  for(name in c("helper-config.R","helper-portable.R","test-core.R","test-anova.R",
    "test-anova-bootstrap.R","test-batch-candidate.R","test-support-replay.R"))
    testthat::expect_true(file.exists(file.path(path,name)))
  testthat::expect_true(all(c("GWR","GEWR","Elastic")%in%test_config$application$methods)||
    all(c("geography","elastic","joint","neither")%in%test_config$simulation$scenarios))
})
