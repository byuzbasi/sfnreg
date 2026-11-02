# Works both in an R CMD check tests directory and with --install-tests.
(function() {
  library(testthat)
  library(gewr)
  scope<-Sys.getenv("GEWR_TEST_SCOPE","unit")
  stopifnot(scope%in%c("unit","research","structural"))
  if(scope=="research"&&!nzchar(Sys.getenv("GEWR_RESEARCH_ROOT","")))
    stop("Research tests require GEWR_RESEARCH_ROOT")
  attempts<-new.env(parent=emptyenv());attempts$names<-character()
  blocked<-character()
  if(scope=="structural") {
    ns<-asNamespace("gewr")
    high<-c("local_fit","predict_local","tune_bandwidth","nested_cv","full_local_maps",
      "smoother_diagnostics","anova_diagnostics","prepare_curves","elastic_pair","distance_matrices",
      "simulate_base","simulate_shape_base","simulation_response","anova_bootstrap_noise",
      "calibration_noise","anova_bootstrap_pair",".batch_cache_create",".batch_cache_prepare",
      ".batch_cache_predict",".batch_cv_surface")
    blocked<-unique(c(grep("^gewr_.*_cpp$",ls(ns,all.names=TRUE),value=TRUE),high))
    blocked<-blocked[vapply(blocked,exists,TRUE,envir=ns,inherits=FALSE)]
    guards<-setNames(lapply(blocked,function(n)local({name<-n;function(...) {
      attempts$names<-c(attempts$names,name);stop("NUMERICAL_WORK_FORBIDDEN_IN_STRUCTURAL_PROFILE")
    }})),blocked)
    do.call(testthat::local_mocked_bindings,c(guards,list(.package="gewr",.env=environment())))
  }
  filter<-if(scope=="structural")"^portable-structure$" else NULL
  if(dir.exists("testthat")) {
    result<-testthat::test_check("gewr",filter=filter,reporter="summary",shuffle=FALSE,
      stop_on_failure=TRUE,stop_on_warning=TRUE)
  } else {
    if(!nzchar(system.file("tests","testthat",package="gewr")))
      stop("Install the candidate with --install-tests before running standalone tests")
    result<-testthat::test_package("gewr",filter=filter,reporter="summary",shuffle=FALSE,
      stop_on_failure=TRUE,stop_on_warning=TRUE)
  }
  stopifnot(length(attempts$names)==0L)
  invisible(list(scope=scope,result=result,guard_attempts=attempts$names,blocked_functions=blocked))
})()
