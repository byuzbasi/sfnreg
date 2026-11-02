source("scripts/bootstrap.R")
args <- parse_args()
assert(!is.null(args$run) && !is.null(args$kind) && !is.null(args$mode),
       "Required: --kind=simulation|application --mode=smoke|production --run=PATH")
assert(args$kind %in% c("simulation","application") && args$mode %in% c("smoke","production"), "Invalid mode/kind")
variant_scope <- if(is.null(args$variants)) "all" else args$variants
assert(is.null(args$variants) || args$kind == "application", "--variants applies only to applications")
assert(variant_scope %in% c("all", "primary"), "--variants must be all or primary")
config <- yaml::read_yaml(if(is.null(args$config)) "config/study.yml" else args$config)
config$execution_mode <- args$mode; config$kind <- args$kind
if(variant_scope == "primary") config$application_variant_scope <- "primary"
if(!is.null(args$stress)) {
  assert(args$kind=="simulation","--stress applies only to simulation")
  assert(args$stress %in% c("phase","correlated","noisy"),"Unknown stress design")
  config$stress <- args$stress
  if(args$stress=="phase") config$simulation$scenarios <- "phase"
  if(args$stress=="correlated") config$simulation$amplitude_correlation <- 0.7
  if(args$stress=="noisy") config$simulation$measurement_sd <- 0.20
}
smoke <- args$mode == "smoke"
stop_after_tasks <- if(is.null(args$`stop-after-tasks`)) Inf else as.integer(args$`stop-after-tasks`)
assert(is.infinite(stop_after_tasks) || (smoke && args$kind=="simulation" && stop_after_tasks>0),
       "Intentional interruption is available only for simulation smoke tests")
stop_after_distance_chunks <- if(is.null(args$`stop-after-distance-chunks`)) Inf else
  suppressWarnings(as.integer(args$`stop-after-distance-chunks`))
assert(length(stop_after_distance_chunks)==1L &&
         (is.infinite(stop_after_distance_chunks) ||
            (smoke && args$kind=="application" &&
               isTRUE(is.finite(stop_after_distance_chunks) && stop_after_distance_chunks>0))),
       "Distance interruption is available only for application smoke tests")
if(smoke) {
  config$simulation$sample_sizes <- 48L; config$simulation$replications <- 1L
  config$validation$outer_folds <- 3L; config$validation$inner_folds <- 2L
  config$validation$grid_size <- 2L; config$validation$grid_expansions <- 0L
  config$validation$min_ess <- 8; config$validation$ess_per_parameter <- 1.5
  config$functional$grid_size <- 51L; config$functional$pair_chunk_size <- 200L
}
inputs <- NULL
if(args$kind == "application") {
  assert(!is.null(args$input) && file.exists(args$input),"Application requires --input=analysis.rds")
  verify_manifest(dirname(args$input))
  inputs <- list(path=normalizePath(args$input),sha256=sha256(args$input))
}
if(isTRUE(args$`recover-lock`)) recover_lock(args$run)
if(file.exists(file.path(args$run,"COMPLETED"))) {
  assert(isTRUE(args$resume),"Completed run exists; refusing overwrite")
  meta<-jsonlite::read_json(file.path(args$run,"run.json"),simplifyVector=TRUE)
  assert(identical(meta$signature,scientific_signature(config,inputs)),"Completed-run signature mismatch")
  verify_manifest(args$run)
  marker<-jsonlite::read_json(file.path(args$run,"COMPLETED"),simplifyVector=TRUE)
  assert(identical(marker$manifest_sha256,sha256(file.path(args$run,"manifest.csv"))),"Completion marker mismatch")
  cat("Completed run verified; no computation performed.\n")
  quit(status=0)
}
run <- new_run(args$run,config,inputs,resume=isTRUE(args$resume))
tryCatch({
  if(args$kind=="simulation") run_simulation(config,run,stop_after_tasks) else
    run_application(config,run,args$input,smoke,stop_after_distance_chunks)
},error=function(e) {
  write_json(list(error=conditionMessage(e),utc=utc_now()),file.path(run$path,paste0("failure-",format(Sys.time(),"%Y%m%dT%H%M%S"),".json")))
  p<-file.path(run$path,"progress.json")
  if(file.exists(p)) {
    last<-jsonlite::read_json(p,simplifyVector=TRUE)
    progress(run,last$stage,last$total,last$completed,failed=as.integer(last$completed<last$total),
             recent=last$most_recent_unit,status="FAILED",eta_override=NA_real_)
  }
  stop(e)
},finally=close_run(run))
