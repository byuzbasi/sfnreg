# Test-only state and resource helpers; no research driver is imported.
test_package_test_path <- function(...) {
  p <- system.file("tests", "testthat", ..., package = "sfnreg")
  if (nzchar(p)) return(p)
  p <- testthat::test_path(...)
  stopifnot(file.exists(p))
  p
}
test_fixture_manifest <- function() utils::read.csv(system.file("testdata", "config", "manifest.csv",
  package="sfnreg",mustWork=TRUE),stringsAsFactors=FALSE)
test_config_path <- function(name) {
  stopifnot(is.character(name),length(name)==1L,!is.na(name),identical(name,basename(name)),
    !name%in%c(".",".."),!grepl("[/\\\\]",name))
  m<-test_fixture_manifest();stopifnot(name%in%m$file)
  p<-system.file("testdata","config",name,package="sfnreg",mustWork=TRUE)
  stopifnot(identical(digest::digest(file=p,algo="sha256"),m$sha256[match(name,m$file)]));p
}
test_rng_snapshot <- function() list(kind=RNGkind(),
  exists=exists(".Random.seed",.GlobalEnv,inherits=FALSE),
  seed=if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))get(".Random.seed",.GlobalEnv) else NULL)
test_rng_restore <- function(state) {
  do.call(RNGkind,as.list(state$kind))
  if(state$exists)assign(".Random.seed",state$seed,.GlobalEnv) else
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
  invisible(NULL)
}
test_research_enabled <- function() identical(Sys.getenv("GEWR_TEST_SCOPE","unit"),"research")
test_research_root <- function() {
  if(!test_research_enabled())testthat::skip("Explicit research scope and external research fixtures required")
  root<-Sys.getenv("GEWR_RESEARCH_ROOT","")
  if(!nzchar(root))stop("GEWR_RESEARCH_ROOT is required for research scope")
  root<-normalizePath(root,mustWork=TRUE)
  stopifnot(file.exists(file.path(root,"R/runtime.R")),dir.exists(file.path(root,"config")))
  root
}
