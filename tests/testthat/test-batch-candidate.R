# Exactly four deterministic fixtures: 8 legacy +8 cached local solves.
testthat::test_that("installed candidate is generic and preserves small WLS solutions", {
  ns<-asNamespace("sfnreg");getf<-function(n)get(n,ns)
  create<-getf(".batch_cache_create");prepare<-getf(".batch_cache_prepare")
  predict<-getf(".batch_cache_predict");info<-getf("gewr_batch_info_cpp")
  before<-test_rng_snapshot();rows<-list();probes<-list();legacy_solves<-cached_solves<-0L
  failed<-function(expr)inherits(tryCatch(force(expr),error=identity),"error")
  preserve<-function(expr) {r<-test_rng_snapshot();on.exit(test_rng_restore(r));force(expr)}
  for(n in c(48L,64L))for(p in c(2L,3L)) {
    u<-seq_len(n)/n
    X<-cbind(1,u,u^2)[,seq_len(p),drop=FALSE];y<-1+2*u+sin(5*u)
    d<-abs(outer(u,u,"-"));tr<-seq_len(n-2L);te<-c(n,n-1L)
    cache<-create(X,d,d,3L)
    prepare(cache,0L,tr,te,Inf,Inf,30,1e-10)
    old<-preserve(getf("predict_local")(X,y,d,d,tr,te,Inf,Inf,
      list(min_ess=30,ess_per_parameter=5,rank_tolerance=1e-10)))
    legacy_solves<-legacy_solves+2L
    z<-predict(cache,0L,y);cached_solves<-cached_solves+2L
    testthat::expect_identical(old$status,z$status)
    for(k in names(old))testthat::expect_equal(old[[k]],z[[k]],tolerance=1e-12)
    stats<-info(cache$pointer)
    testthat::expect_equal(stats$local_response_solves,2)
    probes[[paste(n,p,sep="/")]]<-c(
      fractional=failed(prepare(cache,1L,c(1,2.5),te,Inf,Inf,30,1e-10)),
      duplicate=failed(prepare(cache,1L,c(1,1),te,Inf,Inf,30,1e-10)),
      changed_X=failed(predict(cache,0L,y,X=X+1)),
      changed_ESS=failed(predict(cache,0L,y,min_ess=29)),
      changed_bandwidth=failed(predict(cache,0L,y,hg=1)),
      changed_targets=failed(predict(cache,0L,y,test=rev(te))),
      invalid_slot=failed(predict(cache,4L,y)),
      memory_cap=failed(create(X,d,d,1L,cap=1)),
      locked_binding=failed(assign("X",X+1,cache)),
      bad_CV_slots=failed(getf(".batch_cv_surface")(cache,matrix(.5,1,1),list(te),y,te,
        data.frame(hg=Inf,he=Inf))),
      expired_pointer=failed(info(unserialize(serialize(cache$pointer,NULL)))))
    testthat::expect_true(all(probes[[paste(n,p,sep="/")]]))
    testthat::expect_identical(info(cache$pointer),stats)
    # Preparation-only statuses, no additional response solution or predictor call.
    prepare(cache,1L,tr,te,Inf,Inf,n+1,1e-10)
    testthat::expect_equal(unname(info(cache$pointer)$prepared_statuses[2]),2L)
    rankX<-cbind(1,u,u)
    rank<-create(rankX,d,d,1L);prepare(rank,0L,tr,te,Inf,Inf,30,1e-10)
    testthat::expect_equal(unname(info(rank$pointer)$prepared_statuses[3]),2L)
    testthat::expect_equal(info(rank$pointer)$applications,0)
    testthat::expect_equal(info(cache$pointer)$applications,1)
    rows[[length(rows)+1L]]<-data.frame(n=n,p=p,legacy_WLS=2L,cached_WLS=2L,
      maximum_difference=max(abs(old$coefficients-z$coefficients)),
      global_limit_normal_residual=max(abs(crossprod(X[tr,],
        y[tr]-as.numeric(X[tr,]%*%old$coefficients[1,])))))
  }
  testthat::expect_identical(legacy_solves+cached_solves,16L)
  testthat::expect_identical(test_rng_snapshot(),before)
  testthat::expect_equal(nrow(do.call(rbind,rows)),4L)
})
