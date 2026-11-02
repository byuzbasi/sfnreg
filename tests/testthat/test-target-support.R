testthat::test_that("target ESS screen selects an existing inner-CV candidate without outcomes", {
  train <- 1:12; targets <- 13:16
  coords <- cbind(c(seq(0, 0.11, length.out=12), rep(0.9,4)), rep(0,16))
  dg <- as.matrix(stats::dist(coords)); de <- matrix(0,16,16)
  surface <- data.frame(hg=c(0.05, Inf), he=c(Inf,Inf), MSE=c(1,2))
  original <- list(hg=0.05,he=Inf,score=1,valid=TRUE,surface=surface)
  validation <- list(min_ess=8,ess_per_parameter=1.5,target_ess_check=TRUE)
  selected <- target_supported_bandwidth(original,dg,de,train,targets,validation,p=3)
  testthat::expect_identical(original$hg,0.05)
  testthat::expect_identical(selected$hg,Inf)
  testthat::expect_equal(selected$score,2)
  testthat::expect_equal(selected$target_support$outer_supported,1L)
  testthat::expect_equal(selected$target_support$selected_min_ess,12)
  testthat::expect_false(selected$surface$outer_supported[1])
  testthat::expect_true(selected$surface$outer_supported[2])
  validation$target_ess_check <- FALSE
  testthat::expect_identical(target_supported_bandwidth(original,dg,de,train,targets,validation,3),original)
  no_valid <- original; no_valid$surface$MSE[] <- Inf
  validation$target_ess_check <- TRUE
  testthat::expect_error(target_supported_bandwidth(no_valid,dg,de,train,targets,validation,3),
    "No inner-valid bandwidth")
  very_narrow <- original
  very_narrow$surface$hg[1] <- 1e-12
  very_narrow$hg <- 1e-12
  screened <- target_supported_bandwidth(very_narrow,dg,de,train,targets,validation,3)
  testthat::expect_identical(screened$hg,Inf)
  testthat::expect_equal(screened$surface$outer_min_ess[1],1)
})

testthat::test_that("saved replication-three GEWR candidate has an ESS-safe alternative", {
  root <- test_research_root()
  path <- file.path(root,"results/gewr-shape-smoke-rep3-20260928-v1")
  testthat::skip_if_not(file.exists(file.path(path,"COMPLETED")))
  meta <- jsonlite::read_json(file.path(path,"run.json"),simplifyVector=TRUE)
  record <- read_shard(file.path(path,"base.rds"),meta$signature)
  task <- read_shard(file.path(path,"tasks","task-00005.rds"),meta$signature)
  if (task$task$scenario!="joint" || task$task$error!="independent")
    task <- Filter(function(v) v$task$scenario=="joint" && v$task$error=="independent",
      lapply(list.files(file.path(path,"tasks"),full.names=TRUE),read_shard,signature=meta$signature))[[1]]
  fold <- 2L; outer <- task$cv$outer_folds
  train <- which(outer!=fold); targets <- which(outer==fold)
  surface <- task$cv$surfaces[task$cv$surfaces$method=="GEWR" & task$cv$surfaces$fold==fold,]
  selected_old <- task$cv$bandwidths[task$cv$bandwidths$method=="GEWR" &
    task$cv$bandwidths$fold==fold,]
  cfg <- yaml::read_yaml(file.path(path,"config.yml")); cfg$validation$target_ess_check <- TRUE
  tuned <- list(hg=selected_old$hg,he=selected_old$he,score=selected_old$inner_MSE,
    valid=selected_old$valid,surface=surface)
  selected <- target_supported_bandwidth(tuned,record$distances$geo,record$distances$elastic,
    train,targets,cfg$validation,ncol(record$base$X))
  testthat::expect_lt(selected_old$hg,Inf)
  testthat::expect_lt(min(task$cv$predictions$ess[task$cv$predictions$method=="GEWR" &
    task$cv$predictions$fold==fold]),8)
  testthat::expect_equal(selected$target_support$selected_min_ess,
    min(vapply(targets,function(i) {
      w <- kernel_weights(record$distances$geo[i,train],record$distances$elastic[i,train],
        selected$hg,selected$he)
      sum(w)^2/sum(w^2)
    },numeric(1))))
  testthat::expect_gte(selected$target_support$selected_min_ess,8)
  testthat::expect_gt(selected$target_support$outer_supported,0)
  testthat::expect_true(any(selected$surface$hg==selected$hg &
    selected$surface$he==selected$he & is.finite(selected$surface$MSE)))
})

testthat::test_that("held-out response changes do not affect target support selection", {
  cfg <- test_config
  cfg$validation$outer_folds <- 3L; cfg$validation$inner_folds <- 2L
  cfg$validation$grid_size <- 2L; cfg$validation$grid_expansions <- 0L
  cfg$validation$min_ess <- 4; cfg$validation$ess_per_parameter <- 1
  cfg$validation$target_ess_check <- TRUE
  base <- simulate_base(24L,1L,cfg)
  d <- list(geo=base$geo,elastic=base$geo,l2=base$geo,srsf=base$geo)
  y <- simulation_response(base,"joint","independent",cfg)$y
  a <- nested_cv(base$X,y,d,base$coords,cfg$validation,methods=c("OLS","GWR","Elastic","GEWR"))
  held <- which(a$outer_folds==2L)
  changed <- y; changed[held] <- changed[held]+1e6
  b <- nested_cv(base$X,changed,d,base$coords,cfg$validation,methods=c("OLS","GWR","Elastic","GEWR"))
  testthat::expect_identical(a$bandwidths[a$bandwidths$fold==2L,],
                             b$bandwidths[b$bandwidths$fold==2L,])
  columns <- setdiff(names(a$predictions),"observed")
  testthat::expect_identical(a$predictions[a$predictions$fold==2L,columns],
                             b$predictions[b$predictions$fold==2L,columns])
  testthat::expect_true(all(a$bandwidths$outer_min_ess>=4-1e-10))
})
