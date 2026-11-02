application_variants <- function(config, smoke = FALSE) {
  variants <- data.frame(id = "primary", window = 36, df = config$functional$spline_df, buffer = 0, rotation = 0)
  if (smoke || identical(config$application_variant_scope, "primary")) return(variants)
  rbind(variants,
    data.frame(id = paste0("window-", c(30,24)), window = c(30,24), df = config$functional$spline_df, buffer = 0, rotation = 0),
    data.frame(id = paste0("smooth-", config$functional$sensitivity_df), window = 36, df = config$functional$sensitivity_df, buffer = 0, rotation = 0),
    data.frame(id = paste0("buffer-", config$validation$sensitivity_buffers_km), window = 36, df = config$functional$spline_df, buffer = config$validation$sensitivity_buffers_km, rotation = 0),
    data.frame(id = c("blocks-minus30", "blocks-plus30"), window = 36, df = config$functional$spline_df, buffer = 0, rotation = c(-30,30)))
}

neighbour_disagreement <- function(maps, distances, k = 20L) {
  assert(all(c("GWR", "GEWR") %in% names(maps)), "Missing neighbourhood models")
  n <- nrow(distances$geo); k <- min(k, n-1L)
  rows <- lapply(seq_len(n), function(i) {
    ids <- setdiff(seq_len(n), i)
    weights <- lapply(c("GWR", "GEWR"), function(method) {
      h <- maps[[method]]$tuning
      w <- kernel_weights(distances$geo[i,ids], distances$elastic[i,ids], h$hg, h$he)
      w/sum(w)
    })
    a <- ids[order(weights[[1]], decreasing=TRUE)[seq_len(k)]]
    b <- ids[order(weights[[2]], decreasing=TRUE)[seq_len(k)]]
    data.frame(index=i, total_variation=sum(abs(weights[[1]]-weights[[2]]))/2,
      top_k=k, jaccard=length(intersect(a,b))/length(union(a,b)))
  })
  do.call(rbind,rows)
}

run_application <- function(config, run, input, smoke = FALSE, stop_after_distance_chunks = Inf) {
  dat <- readRDS(input)
  assert(smoke || !isTRUE(dat$smoke), "A smoke subset cannot be used for national production")
  variants <- application_variants(config, smoke)
  paths <- file.path(run$path,"tasks",paste0(variants$id,".rds"))
  valid <- function(v) validate_cv_result(v,nrow(dat$X)) && length(v$maps)==4 &&
    all(vapply(v$maps,function(x) all(dim(x$fit$coefficients)==dim(dat$X)),logical(1)))
  results <- lapply(paths,read_shard,signature=run$signature,validator=valid)
  completed <- sum(!vapply(results,is.null,logical(1))); baseline <- completed; last <- Sys.time(); recent <- NA_character_
  heartbeat <- function(force=FALSE) {
    if(force || as.numeric(difftime(Sys.time(),last,units="secs"))>=config$runtime$progress_seconds) {
      progress(run,"application",nrow(variants),completed,running=as.integer(completed<nrow(variants)),base_completed=baseline,
               recent=recent,eta_override=NA_real_)
      last <<- Sys.time()
    }
  }
  heartbeat(TRUE)
  geo <- geographic_distance(dat$lonlat)
  for (i in seq_len(nrow(variants))) {
    if(!is.null(results[[i]])) next
    v <- variants[i,]; curve_key <- paste(v$window,v$df,sep="-")
    curves <- prepare_curves(tail(dat$monthly,v$window),v$df,config$functional$grid_size)
    distance_last <- NULL; distance_baseline <- NA_integer_
    distance_heartbeat <- function(done,total) {
      if(is.na(distance_baseline)) distance_baseline <<- done
      if(is.null(distance_last) || done==total ||
         (is.finite(stop_after_distance_chunks) && done>=stop_after_distance_chunks) ||
         as.numeric(difftime(Sys.time(),distance_last,units="secs"))>=config$runtime$progress_seconds) {
        progress(run,"distances",total,done,running=as.integer(done<total),
                 base_completed=distance_baseline,
                 recent=if(done>0) paste0(v$id,"/pair-",sprintf("%06d",done)) else NA_character_)
        distance_last <<- Sys.time()
      }
    }
    d <- distance_matrices(curves,geo,config,file.path(run$path,"distance_chunks",curve_key),run$signature,
                            heartbeat=distance_heartbeat,stop_after=stop_after_distance_chunks)
    validation <- config$validation; validation$buffer_km <- v$buffer
    theta<-v$rotation*pi/180
    coords<-dat$coords %*% matrix(c(cos(theta),sin(theta),-sin(theta),cos(theta)),2)
    cv<-nested_cv(dat$X,dat$y,d,coords,validation,heartbeat)
    maps<-full_local_maps(dat$X,dat$y,d,coords,validation,heartbeat)
    disagreements<-neighbour_disagreement(maps,d)
    # Outcome-independent selection: largest weight-distribution disagreement.
    representatives<-head(disagreements$index[order(-disagreements$total_variation,disagreements$index)],3)
    neighbourhoods<-lapply(representatives,function(index) {
      ids<-setdiff(seq_len(nrow(dat$X)),index)
      weights<-lapply(c("GWR","GEWR"),function(m) {
        h<-maps[[m]]$tuning; w<-kernel_weights(d$geo[index,ids],d$elastic[index,ids],h$hg,h$he); w/sum(w)
      })
      selected<-unique(c(head(ids[order(weights[[1]],decreasing=TRUE)],5),head(ids[order(weights[[2]],decreasing=TRUE)],5)))
      warps<-lapply(selected,function(j) elastic_pair(curves$q[,index],curves$q[,j],curves$time,return_warp=TRUE))
      list(index=index,weights=data.frame(index=ids,GWR=weights[[1]],GEWR=weights[[2]],
          geographic_km=d$geo[index,ids],elastic_distance=d$elastic[index,ids]),
        selected=selected,warps=warps)
    })
    value<-list(variant=v,cv=cv,maps=maps,disagreement=disagreements,neighbourhoods=neighbourhoods,
                curves=curves,max_alignment_discrepancy=d$max_directional_discrepancy)
    assert(valid(value),"Application validation failed")
    save_shard(value,paths[i],run$signature);results[[i]]<-value;completed<-completed+1L;recent<-v$id;heartbeat(TRUE)
  }
  metrics<-do.call(rbind,lapply(results,function(x)cbind(variant=x$variant$id,x$cv$metrics)))
  write_csv(metrics,file.path(run$path,"application_metrics.csv"),replace=TRUE)
  write_csv(variants,file.path(run$path,"variants.csv"),replace=TRUE)
  local_failures<-sum(vapply(results,function(v)sum(vapply(v$maps,
    function(m)sum(m$fit$status!="ok"),numeric(1))),numeric(1)))
  gates<-list(expected_tasks=nrow(variants),validated_tasks=completed,complete=completed==nrow(variants),
    numerical_failures=sum(metrics$failures),local_fit_failures=local_failures,
    scientific_gate=if(any(metrics$failures>0)||local_failures>0) "REVIEW_REQUIRED" else "PASS")
  write_json(gates,file.path(run$path,"validation.json"),replace=TRUE)
  progress(run,"application",nrow(variants),completed,base_completed=baseline,status="COMPLETED",recent=recent,eta_override=0)
  write_manifest(run$path);verify_manifest(run$path)
  write_json(list(manifest_sha256=sha256(file.path(run$path,"manifest.csv"))),file.path(run$path,"COMPLETED"))
  invisible(gates)
}
