testthat::test_that("C++ integrals, SRSF, and geographic distances match independent formulas", {
  t <- seq(0,1,length.out=101)
  testthat::expect_equal(trapz(t,t), 0.5, tolerance=1e-12)
  testthat::expect_equal(as.numeric(gewr_srsf_cpp(c(-4,0,9))), c(-2,0,3))
  xy <- rbind(c(-73,42),c(-118,34),c(0,0))
  testthat::expect_equal(geographic_distance(xy), geosphere::distm(xy,fun=geosphere::distHaversine)/1000, tolerance=1e-9)
  testthat::expect_error(trapz(c(1,0),c(1,2)), "increase")
  testthat::expect_error(warp_action(c(1,1),c(0,1),c(0.2,1)), "endpoints")
})

testthat::test_that("RcppArmadillo WLS equals independent R weighted least squares", {
  set.seed(82); X <- cbind(1,matrix(rnorm(150),50,3)); y <- rnorm(50); w <- runif(50)
  actual <- local_fit(X,y,w,X[1,])
  expected <- stats::lm.wfit(X,y,w)$coefficients
  testthat::expect_equal(actual$coefficients,unname(expected),tolerance=1e-10)
  testthat::expect_equal(actual$ess,sum(w)^2/sum(w^2),tolerance=1e-10)
  testthat::expect_identical(actual$status,"ok")
  testthat::expect_identical(local_fit(cbind(X,X[,2]),y,w,c(X[1,],X[1,2]))$status,"rank_deficient")
  testthat::expect_identical(local_fit(X,y,c(1,rep(0,49)),X[1,],min_ess=10)$status,"low_ess")
})

testthat::test_that("all three bandwidth limits equal independently fitted models", {
  set.seed(52); n<-40; X<-cbind(1,rnorm(n)); y<-rnorm(n)
  g<-seq(0,2,length.out=n); e<-rev(g)^2
  combinations<-list(c(0.8,Inf),c(Inf,1.2),c(Inf,Inf))
  reference<-list(exp(-0.5*(g/0.8)^2),exp(-0.5*(e/1.2)^2),rep(1,n))
  for(i in seq_along(combinations)) {
    h<-combinations[[i]]
    fit<-local_fit(X,y,kernel_weights(g,e,h[1],h[2]),X[1,])
    testthat::expect_equal(fit$coefficients,unname(stats::lm.wfit(X,y,reference[[i]])$coefficients),tolerance=1e-10)
  }
  testthat::expect_equal(kernel_weights(g,e,Inf,Inf),rep(1,n))
  testthat::expect_error(kernel_weights(g,e,0,1),"Invalid")
})

testthat::test_that("elastic objective preserves amplitude and removes pure phase approximately", {
  t<-seq(0,1,length.out=101); q<-cos(2*pi*t)
  testthat::expect_equal(elastic_pair(q,q,t),0)
  testthat::expect_equal(elastic_pair(q,2*q,t),sqrt(trapz(t,q^2)),tolerance=0.01)
  gamma<-expm1(0.7*t)/expm1(0.7)
  warped<-warp_action(q,t,gamma)
  aligned<-elastic_pair(q,warped,t)
  unaligned<-sqrt(trapz(t,(q-warped)^2))
  testthat::expect_lt(aligned,unaligned*0.45)
  testthat::expect_equal(aligned,elastic_pair(warped,q,t),tolerance=1e-12)
  f<-matrix(5+sin(2*pi*seq(0,1,length.out=36)),ncol=1)
  a<-prepare_curves(f); b<-prepare_curves(f+3)
  testthat::expect_equal(a$q,b$q,tolerance=1e-8)
  testthat::expect_equal(unname(prepare_curves(matrix(5,36,2))$q),matrix(0,101,2))
})

testthat::test_that("exact piecewise-linear elastic integration resists coarse-grid artifacts", {
  t <- seq(0, 1, length.out = 51)
  gamma <- expm1(0.7 * t) / expm1(0.7)
  testthat::expect_equal(elastic_score(t, rep(0, length(t)), t, t),
                         sqrt(1/3), tolerance = 1e-12)
  testthat::expect_equal(elastic_score(rep(0, length(t)), rep(1, length(t)), t, gamma),
                         1, tolerance = 1e-12)
  q1 <- sin(2 * pi * t) + 0.2 * t
  q2 <- cos(3 * pi * t)
  fine_t <- seq(0, 1, length.out = 16001)
  fine_q1 <- stats::approx(t, q1, xout = fine_t)$y
  fine_q2 <- stats::approx(t, q2, xout = fine_t)$y
  fine_gamma <- stats::approx(t, gamma, xout = fine_t)$y
  reference <- sqrt(trapz(fine_t,
    (fine_q1 - warp_action(fine_q2, fine_t, fine_gamma))^2))
  testthat::expect_equal(elastic_score(q1, q2, t, gamma), reference,
                         tolerance = 2e-4)
  slopes <- rep(1, length(t) - 1L)
  slopes[20:30] <- 1e-5
  nearly_flat <- c(0, cumsum(slopes) / sum(slopes))
  fine_nearly_flat <- stats::approx(t, nearly_flat, xout = fine_t)$y
  fine_reference <- sqrt(trapz(fine_t,
    (fine_q1 - warp_action(fine_q2, fine_t, fine_nearly_flat))^2))
  testthat::expect_equal(elastic_score(q1, q2, t, nearly_flat), fine_reference,
                         tolerance = 2e-4)
  testthat::expect_error(elastic_score(q1, q2, t, rev(gamma)), "increase")
})

testthat::test_that("batch C++ prediction equals individual local solutions", {
  set.seed(44); n<-35; X<-cbind(1,rnorm(n)); y<-rnorm(n); d<-as.matrix(dist(matrix(runif(n*2),n)))
  cfg<-test_config$validation; cfg$min_ess<-2; cfg$ess_per_parameter<-1
  train<-1:30; test<-31:35
  out<-predict_local(X,y,d,d,train,test,Inf,Inf,cfg)
  beta<-coef(lm(y[train]~X[train,]-1))
  testthat::expect_equal(out$prediction,as.numeric(X[test,]%*%beta),tolerance=1e-10)
})

testthat::test_that("WLS is invariant to finite common weight scales including overflow totals", {
  x <- seq(-1, 1, length.out = 40)
  X <- cbind(1, x, x^2)
  y <- 1 + 2 * x - 0.5 * x^2 + 0.1 * sin(7 * x)
  w <- seq(0.25, 1, length.out = length(x))
  w[c(1, 7)] <- 0
  beta <- unname(stats::lm.wfit(X, y, w)$coefficients)
  reference <- local_fit(X, y, w, X[20, ])
  for (multiplier in c(1e-300, 1, 1e308)) {
    scaled <- w * multiplier
    testthat::expect_true(all(is.finite(scaled)))
    fit <- local_fit(X, y, scaled, X[20, ])
    testthat::expect_identical(fit$status, "ok")
    testthat::expect_equal(fit$coefficients, beta, tolerance = 1e-10)
    testthat::expect_equal(fit$prediction, as.numeric(X[20, ] %*% beta), tolerance = 1e-10)
    testthat::expect_equal(fit$ess, sum(w)^2 / sum(w^2), tolerance = 1e-10)
    testthat::expect_equal(fit$condition, reference$condition, tolerance = 1e-10)
    testthat::expect_identical(local_fit(X, y, scaled, X[20, ], min_ess = 40)$status, "low_ess")
    testthat::expect_identical(local_fit(cbind(X, x), y, scaled, c(X[20, ], x[20]))$status,
                              "rank_deficient")
  }
  for (bad in list(rep(0, 40), c(-1, w[-1]), c(NA_real_, w[-1]), c(Inf, w[-1]))) {
    fit <- local_fit(X, y, bad, X[20, ])
    testthat::expect_identical(fit$status, "invalid_weights")
    testthat::expect_true(all(is.na(fit$coefficients)))
  }
})

testthat::test_that("prediction indices are validated before integer conversion", {
  x <- seq(-1, 1, length.out = 16)
  X <- cbind(1, x)
  y <- x^2
  d <- as.matrix(dist(x))
  cfg <- test_config$validation
  cfg$min_ess <- 2
  cfg$ess_per_parameter <- 1
  bad <- list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, 0, -1, 17, 1.5,
              c(1, 1), "1", TRUE, list(1), matrix(1), factor("1"))
  for (ids in bad) {
    testthat::expect_error(predict_local(X, y, d, d, ids, 13:16, Inf, Inf, cfg),
                           "Invalid train indices")
    testthat::expect_error(predict_local(X, y, d, d, 1:12, ids, Inf, Inf, cfg),
                           "Invalid test indices")
  }
  # Unsorted integral doubles retain their order; train/test overlap is valid for maps.
  ids <- as.numeric(c(16:9, 1:8))
  target <- c(16, 1, 8)
  fit <- predict_local(X, y, d, d, ids, target, Inf, Inf, cfg)
  beta <- unname(stats::lm.wfit(X, y, rep(1, 16))$coefficients)
  testthat::expect_equal(fit$prediction, as.numeric(X[target, ] %*% beta), tolerance = 1e-10)
  testthat::expect_true(all(fit$status == "ok"))
})

testthat::test_that("empty regression designs fail before linear algebra", {
  testthat::expect_error(local_fit(matrix(numeric(), 0, 2), numeric(), numeric(), c(1, 0)),
                         "Invalid regression inputs")
  testthat::expect_error(local_fit(matrix(numeric(), 3, 0), 1:3, rep(1, 3), numeric()),
                         "Invalid regression inputs")
  d <- as.matrix(dist(1:3))
  testthat::expect_error(predict_local(matrix(numeric(), 3, 0), 1:3, d, d, 1:2, 3,
                                      Inf, Inf, test_config$validation),
                         "Invalid prediction dimensions")
})
