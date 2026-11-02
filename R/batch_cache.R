# Internal opt-in cache helpers. No change to tune_bandwidth or its defaults.
.batch_indices <- function(x,n) {
  stopifnot(is.numeric(x),!is.complex(x),is.null(dim(x)),length(x)>0L,
    all(is.finite(x)),all(x==floor(x)),all(x>=1 & x<=n),!anyDuplicated(x))
  as.integer(x-1L)
}
.batch_cache_create <- function(X,dg,de,slots,cap=512*1024^2) {
  stopifnot(is.matrix(X),is.matrix(dg),is.matrix(de),is.numeric(slots),length(slots)==1L,
    is.finite(slots),slots==floor(slots),slots>0,slots<=.Machine$integer.max)
  e <- new.env(parent=emptyenv())
  e$X <- X;e$dg <- dg;e$de <- de;e$slots <- as.integer(slots)
  e$identity <- digest::digest(list(X,dg,de),algo="sha256")
  e$pointer <- gewr_batch_create_cpp(X,dg,de,as.integer(slots),cap)
  e$prepared <- new.env(parent=emptyenv());class(e)<-"gewr_batch_cache"
  lockEnvironment(e,bindings=TRUE);e
}
.batch_cache_check <- function(cache,X=cache$X,dg=cache$dg,de=cache$de) {
  stopifnot(inherits(cache,"gewr_batch_cache"),is.environment(cache),
    identical(X,cache$X),identical(dg,cache$dg),identical(de,cache$de))
  invisible(TRUE)
}
.batch_slot <- function(cache,slot) {
  stopifnot(is.numeric(slot),length(slot)==1L,is.finite(slot),slot==floor(slot),
    slot>=0,slot<cache$slots);as.integer(slot)
}
.batch_cache_prepare <- function(cache,slot,train,test,hg,he,min_ess,tolerance) {
  .batch_cache_check(cache);slot<-.batch_slot(cache,slot)
  tr<-.batch_indices(train,nrow(cache$X));te<-.batch_indices(test,nrow(cache$X))
  stopifnot(!exists(as.character(slot),cache$prepared,inherits=FALSE))
  gewr_batch_prepare_cpp(cache$pointer,slot,tr,te,hg,he,min_ess,tolerance)
  assign(as.character(slot),list(train=as.integer(train),test=as.integer(test),
    hg=hg,he=he,min_ess=min_ess,tolerance=tolerance),cache$prepared)
  invisible(NULL)
}
.batch_cache_predict <- function(cache,slot,y,X=cache$X,dg=cache$dg,de=cache$de,
                                  train=NULL,test=NULL,hg=NULL,he=NULL,min_ess=NULL,tolerance=NULL) {
  .batch_cache_check(cache,X,dg,de);slot<-.batch_slot(cache,slot)
  meta<-get(as.character(slot),cache$prepared,inherits=FALSE)
  supplied<-list(train=train,test=test,hg=hg,he=he,min_ess=min_ess,tolerance=tolerance)
  for(n in names(supplied))if(!is.null(supplied[[n]]))stopifnot(identical(supplied[[n]],meta[[n]]))
  ans<-gewr_batch_predict_cpp(cache$pointer,slot,y)
  for(n in c("prediction","ess","condition"))ans[[n]]<-as.numeric(ans[[n]])
  ans
}
.batch_cv_surface <- function(cache,slots,targets,y,train,grid,heartbeat=function()NULL) {
  .batch_cache_check(cache);ids<-.batch_indices(train,nrow(cache$X))
  stopifnot(is.matrix(slots),is.numeric(slots),all(is.finite(slots)),all(slots==floor(slots)),
    all(slots>=0 & slots<cache$slots),ncol(slots)==nrow(grid),nrow(slots)==length(targets),
    all(c("hg","he")%in%names(grid)))
  tt<-lapply(targets,.batch_indices,n=nrow(cache$X));all_ids<-unlist(tt,use.names=FALSE)
  stopifnot(!anyDuplicated(all_ids),setequal(all_ids,ids))
  for(k in seq_along(targets))for(g in seq_len(nrow(grid))) {
    meta<-get(as.character(slots[k,g]),cache$prepared,inherits=FALSE)
    stopifnot(identical(meta$test,as.integer(targets[[k]])),!length(intersect(meta$train,meta$test)),
      all(meta$train%in%train),length(meta$train)>=ncol(cache$X),
      identical(meta$train,get(as.character(slots[k,1L]),cache$prepared,inherits=FALSE)$train),
      identical(meta$hg,grid$hg[g]),identical(meta$he,grid$he[g]))
  }
  storage.mode(slots)<-"integer"
  raw<-gewr_batch_cv_cpp(cache$pointer,slots,tt,y)
  rows<-lapply(seq_len(nrow(grid)),function(g) {
    pred<-raw$prediction[train,g];status<-raw$status[train,g];ess<-raw$ess[train,g]
    heartbeat();failed<-!is.finite(pred)
    known<-c("low_ess","rank_deficient","insufficient_training","invalid_weights")
    data.frame(hg=grid$hg[g],he=grid$he[g],
      MSE=if(all(is.finite(pred)))mean((y[train]-pred)^2) else Inf,
      failures=sum(failed),failure_low_ess=sum(failed&status=="low_ess"),
      failure_rank_deficient=sum(failed&status=="rank_deficient"),
      failure_insufficient_training=sum(failed&status=="insufficient_training"),
      failure_invalid_weights=sum(failed&status=="invalid_weights"),
      failure_other=sum(failed&!status%in%known),min_training_n=min(raw$training_n[train]),
      min_ess=if(any(is.finite(ess)))min(ess[is.finite(ess)]) else NA_real_)
  })
  do.call(rbind,rows)
}
