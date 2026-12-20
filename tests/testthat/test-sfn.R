testthat::test_that("selection respects support, pooled errors and the shared boundary", {
  L <- data.frame(hg=c(1,1,Inf,Inf),he=c(1,Inf,1,Inf),
                  MSE=c(.2,.5,.5,.7),outer_supported=c(FALSE,TRUE,TRUE,TRUE))
  E <- transform(L,MSE=c(.1,.5,.45,.7))
  a <- sfn_select(L,E)
  testthat::expect_identical(a$choice,"elastic")
  testthat::expect_identical(a$index,c(l2=3L,elastic=3L))
  E$MSE[3] <- Inf
  L$MSE[3] <- Inf
  E$hg[1:2] <- 1 + 1e-14
  testthat::expect_identical(sfn_select(L,E)$choice,"shared")
  testthat::expect_identical(sfn_select(L,E)$used,"l2")
  E$MSE[2] <- .5 - 1e-15
  testthat::expect_identical(sfn_select(L,E)$used,"elastic")
  testthat::expect_identical(sfn_select(L,E)$choice,"shared")
  E$MSE[2] <- .3
  testthat::expect_error(sfn_select(L,E),"Inconsistent")
  testthat::expect_error(sfn_select(L,transform(E,hg=hg*2)),"geographic")
  testthat::expect_error(sfn_select(L,transform(E,outer_supported=FALSE)),"No inner-valid")
  testthat::expect_error(sfn_select(L,rbind(E,E)),"Invalid SFN")
  testthat::expect_error(sfn_select(L,transform(E,MSE=c(Inf,.6,.5,.7))),"Exact tie")
  testthat::expect_error(sfn_select(L,transform(E,MSE=NA_real_)),"Invalid SFN")
})
testthat::test_that("invalid designs stop before calculation", {
  X <- matrix(1,6,1)
  f <- c(1,1,2,2)
  testthat::expect_error(sfn_prepare(X,folds=f,min_ess=1,train=1:4,targets=4:5),"disjoint")
  testthat::expect_error(sfn_prepare(X,folds=f,min_ess=3,train=1:4,targets=5:6),"Inner training")
  testthat::expect_error(sfn_prepare(X,folds=f,min_ess=1),"one inner fold")
  testthat::expect_error(sfn_fit(1:6,prepared=list()),"original prepared")
  testthat::expect_error(sfn_prepare(X,folds=1:6,min_ess=1,distances=list()),"Missing")
  testthat::expect_error(sfn_diagnostics(list()),"SFN fit")
})
