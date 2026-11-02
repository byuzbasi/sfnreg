testthat::test_that("spatial splits and tuning never use held-out outcomes", {
  cfg<-test_config; cfg$validation$grid_size<-2L
  cfg$validation$grid_expansions<-0L; cfg$validation$inner_folds<-2L
  cfg$validation$min_ess<-5; cfg$validation$ess_per_parameter<-1
  b<-simulate_base(30,1,cfg); d<-b$geo; y<-simulation_response(b,"joint","independent",cfg)$y
  a<-tune_bandwidth(b$X,y,d,d,b$coords,1:24,"GEWR",cfg$validation)
  y[25:30]<-1e8
  z<-tune_bandwidth(b$X,y,d,d,b$coords,1:24,"GEWR",cfg$validation)
  testthat::expect_identical(a,z)
  folds<-spatial_blocks(b$coords,5)
  testthat::expect_equal(sort(unique(folds)),1:5)
  testthat::expect_true(all(a$inner_folds$index %in% 1:24))
})

testthat::test_that("outer-fold predictions and bandwidths exclude that fold's outcomes", {
  cfg <- test_config
  cfg$validation$outer_folds <- 4L
  cfg$validation$inner_folds <- 2L
  cfg$validation$grid_size <- 2L
  cfg$validation$grid_expansions <- 0L
  cfg$validation$min_ess <- 5
  cfg$validation$ess_per_parameter <- 1
  cfg$functional$grid_size <- 51L
  base <- simulate_base(32, 3, cfg)
  curves <- prepare_curves(base$monthly, cfg$functional$spline_df, cfg$functional$grid_size)
  distances <- distance_matrices(curves, base$geo, cfg)
  testthat::expect_true(all(distances$elastic <= distances$srsf + 1e-10))
  y <- simulation_response(base, "joint", "independent", cfg)$y
  original <- nested_cv(base$X, y, distances, base$coords, cfg$validation)
  held_out <- which(original$outer_folds == 2L)
  altered_y <- y
  altered_y[held_out] <- altered_y[held_out] + 1e6
  altered <- nested_cv(base$X, altered_y, distances, base$coords, cfg$validation)
  target_rows <- original$predictions$fold == 2L
  columns <- setdiff(names(original$predictions), "observed")
  testthat::expect_true(all(original$predictions$status[target_rows] == "ok"))
  testthat::expect_identical(original$outer_folds, altered$outer_folds)
  testthat::expect_identical(original$inner_folds, altered$inner_folds)
  testthat::expect_identical(original$bandwidths[original$bandwidths$fold == 2L, ],
                            altered$bandwidths[altered$bandwidths$fold == 2L, ])
  testthat::expect_identical(original$surfaces[original$surfaces$fold == 2L, ],
                            altered$surfaces[altered$surfaces$fold == 2L, ])
  testthat::expect_identical(original$predictions[target_rows, columns],
                            altered$predictions[target_rows, columns])
  testthat::expect_equal(altered$predictions$observed[target_rows] -
                          original$predictions$observed[target_rows],
                        rep(1e6, sum(target_rows)))
})

testthat::test_that("resume validates signatures and content; overwrite is refused", {
  p<-tempfile(); dir.create(p); on.exit(unlink(p,recursive=TRUE))
  f<-file.path(p,"shard.rds")
  save_shard(list(x=1:4),f,"s1")
  testthat::expect_equal(read_shard(f,"s1"),list(x=1:4))
  testthat::expect_error(read_shard(f,"s2"),"Invalid shard")
  testthat::expect_error(save_shard(1,f,"s1"),"replace")
  write_manifest(p); testthat::expect_true(verify_manifest(p))
  envelope<-readRDS(f); envelope$value$x<-5; saveRDS(envelope,f)
  testthat::expect_error(read_shard(f,"s1"),"Invalid shard")
  testthat::expect_error(verify_manifest(p),"mismatch")
})

testthat::test_that("pair-chunk interruption resumes with identical distances", {
  cfg<-test_config; cfg$functional$pair_chunk_size<-5L
  b<-simulate_base(8,1,cfg); curves<-prepare_curves(b$monthly)
  p<-tempfile(); dir.create(p); on.exit(unlink(p,recursive=TRUE))
  testthat::expect_error(distance_matrices(curves,b$geo,cfg,p,"sig",stop_after=1),"Intentional")
  before<-sha256(file.path(p,"pair-000001.rds"))
  resumed<-distance_matrices(curves,b$geo,cfg,p,"sig")
  direct<-distance_matrices(curves,b$geo,cfg)
  testthat::expect_equal(resumed,direct,tolerance=1e-12)
  testthat::expect_equal(before,sha256(file.path(p,"pair-000001.rds")))
})

testthat::test_that("two local workers preserve serial shards and resume", {
  testthat::skip_on_os("windows")
  cfg <- test_config
  cfg$functional$pair_chunk_size <- 5L
  cfg$functional$grid_size <- 51L
  cfg$runtime$workers <- 1L
  b <- simulate_base(8, 4, cfg)
  curves <- prepare_curves(b$monthly, cfg$functional$spline_df,
                           cfg$functional$grid_size)
  serial_dir <- tempfile()
  parallel_dir <- tempfile()
  dir.create(serial_dir)
  dir.create(parallel_dir)
  on.exit(unlink(c(serial_dir, parallel_dir), recursive = TRUE))
  serial <- distance_matrices(curves, b$geo, cfg, serial_dir, "same-signature")
  cfg$runtime$workers <- 2L
  testthat::expect_error(distance_matrices(curves, b$geo, cfg, parallel_dir,
                                            "same-signature", stop_after = 1),
                         "Intentional")
  first <- sha256(file.path(parallel_dir, "pair-000001.rds"))
  resumed <- distance_matrices(curves, b$geo, cfg, parallel_dir, "same-signature")
  testthat::expect_identical(serial, resumed)
  testthat::expect_identical(first,
    sha256(file.path(parallel_dir, "pair-000001.rds")))
  names <- sort(list.files(serial_dir, pattern = "^pair-[0-9]{6}[.]rds$"))
  testthat::expect_identical(names, sort(list.files(parallel_dir)))
  testthat::expect_identical(
    unname(vapply(file.path(serial_dir, names), sha256, character(1))),
    unname(vapply(file.path(parallel_dir, names), sha256, character(1))))
})

testthat::test_that("simulation seeds and signal allocation are reproducible", {
  cfg<-test_config; a<-simulate_base(30,2,cfg); b<-simulate_base(30,2,cfg)
  testthat::expect_identical(a,b)
  testthat::expect_equal(sapply(a$fields[1:3],sd),c(geography=1,elastic=1,joint=1))
  testthat::expect_true(all(a$fields$neither==0))
  metrics<-prediction_metrics(c(1,2,3),c(NA,2,3))
  testthat::expect_true(is.na(metrics$RMSE)); testthat::expect_equal(metrics$failures,1)
})
testthat::test_that("BLS identifiers match published county examples", {
  testthat::expect_identical(bls_county_series(c("01001","04001","11001")),
    c("LAUCN010010000000003","LAUCN040010000000003","LAUST110000000000003"))
})

testthat::test_that("prespecified design and sensitivity variants are complete", {
  tasks<-simulation_tasks(test_config)
  testthat::expect_equal(nrow(tasks),3200)
  keys<-unique(tasks[,c("n","replication")])
  seeds<-mapply(task_seed,MoreArgs=list(seed=test_config$seed),n=keys$n,replication=keys$replication)
  testthat::expect_false(anyDuplicated(seeds)>0)
  variants<-application_variants(test_config)
  testthat::expect_equal(nrow(variants),9)
  testthat::expect_equal(sort(unique(variants$window)),c(24,30,36))
  testthat::expect_equal(sort(unique(variants$buffer)),c(0,100,200))
  primary_config<-test_config
  primary_config$application_variant_scope<-"primary"
  testthat::expect_identical(application_variants(primary_config)$id,"primary")
  testthat::expect_identical(application_variants(test_config,smoke=TRUE)$id,"primary")
})

testthat::test_that("GeoTV uses the norm of the unnormalized piecewise-linear SRSF", {
  t <- c(0, 0.5, 1)
  curves <- list(time = t, q = cbind(c(0, 0, 0), c(1, 1, 1), c(2, 2, 2), c(0, 1, 2)))
  tv <- simulation_tv_distance(curves)
  testthat::expect_equal(tv$root_tv, c(0, 1, 2, sqrt(4/3)), ignore_attr = TRUE)
  testthat::expect_equal(tv$distance[2, 3], 1)
  testthat::expect_equal(diag(tv$distance), rep(0, 4))
  testthat::expect_equal(tv$distance, t(tv$distance))
  # Equal norms can conceal distinct SRSF shapes: the comparator is only a summary.
  curves$q <- cbind(c(1, 1, 1), c(-1, -1, -1))
  testthat::expect_equal(simulation_tv_distance(curves)$distance[1, 2], 0)
})

testthat::test_that("diagnostic GeoTV preserves folds and excludes held-out outcomes", {
  cfg <- test_config
  val <- cfg$validation
  val$outer_folds <- 3L; val$inner_folds <- 2L
  val$grid_size <- 2L; val$grid_expansions <- 0L
  val$min_ess <- 4; val$ess_per_parameter <- 1
  b <- simulate_base(24L, 1L, cfg)
  curves <- prepare_curves(b$monthly, 10, 51L)
  # Synthetic distances suffice here: this test targets routing and outcome leakage.
  distances <- list(geo = b$geo, elastic = b$geo, srsf = b$geo, l2 = b$geo)
  y <- simulation_response(b, "joint", "independent", cfg)$y
  a <- simulation_diagnostic_cv(b, y, distances, curves, val)
  held <- which(a$outer_folds == 2L)
  changed <- y; changed[held] <- changed[held] + 1e6
  z <- simulation_diagnostic_cv(b, changed, distances, curves, val)
  testthat::expect_equal(nrow(a$predictions), 24L * 7L)
  testthat::expect_true(all(a$predictions$status == "ok"))
  testthat::expect_setequal(a$metrics$method, c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF", "GeoTV"))
  cols <- setdiff(names(a$predictions), "observed")
  testthat::expect_identical(a$predictions[a$predictions$fold == 2L, cols],
                            z$predictions[z$predictions$fold == 2L, cols])
  testthat::expect_identical(a$bandwidths[a$bandwidths$fold == 2L, ],
                            z$bandwidths[z$bandwidths$fold == 2L, ])
  testthat::expect_identical(a$surfaces[a$surfaces$fold == 2L, ],
                            z$surfaces[z$surfaces$fold == 2L, ])
  direct <- distances; direct$elastic <- simulation_tv_distance(curves)$distance
  reference <- nested_cv(b$X, y, direct, b$coords, val, methods = "GEWR")
  testthat::expect_equal(a$predictions$prediction[a$predictions$method == "GeoTV"],
                        reference$predictions$prediction)
  value <- list(task = data.frame(grid = "coarse", n = 24L, replication = 1L,
                                  scenario = "joint", error = "independent"), cv = a)
  tables <- simulation_diagnostic_tables(list(value))
  testthat::expect_false(anyDuplicated(names(tables$metrics)) > 0L)
  testthat::expect_equal(nrow(tables$selected_neighbourhoods), 21L)
  testthat::expect_equal(tables$paired_comparisons$RMSE_GEWR_minus_comparator,
    tables$paired_comparisons$GEWR_RMSE - tables$paired_comparisons$RMSE)
})

testthat::test_that("two-peak family preserves TV and has the stated analytical derivative", {
  t <- seq(0.01, 0.99, length.out = 80L)
  for (phase in c(-0.8, 0, 0.8)) for (shape in c(-0.5, 0, 0.5)) {
    a <- two_peak_curve(t, 1.3, shape, phase)
    h <- 1e-6
    finite_difference <- (two_peak_curve(t+h, 1.3, shape, phase)$f -
                          two_peak_curve(t-h, 1.3, shape, phase)$f)/(2*h)
    testthat::expect_equal(a$derivative, finite_difference, tolerance = 1e-7)
    turns <- c(0, 0.25, 0.5, 0.75, 1)
    if (phase != 0) turns <- log1p(turns * expm1(phase))/phase
    tv <- sum(vapply(seq_len(4L), function(k) stats::integrate(function(x)
      abs(two_peak_curve(x, 1.3, shape, phase)$derivative), turns[k], turns[k+1L],
      rel.tol = 1e-10)$value, numeric(1)))
    testthat::expect_equal(tv, 4*1.3, tolerance = 1e-8)
  }
  peaks <- two_peak_curve(c(0,0.25,0.5,0.75,1), 2, 0.5, 0)$f
  testthat::expect_equal(peaks, c(6,9,6,7,6))
})

testthat::test_that("shape draws preserve baseline covariates, errors and noise", {
  cfg <- test_config; cfg$simulation$shape_range <- c(-0.5, 0.5)
  old <- simulate_base(24L, 1L, cfg)
  b <- simulate_shape_base(24L, 1L, cfg)
  for (name in c("X", "coords", "geo", "errors", "amplitude", "phase", "seed"))
    testthat::expect_identical(b[[name]], old[[name]])
  testthat::expect_equal(b$monthly-b$latent, old$monthly-old$latent, tolerance = 1e-14)
  testthat::expect_identical(b, simulate_shape_base(24L, 1L, cfg))
  testthat::expect_true(all(abs(b$shape) <= 0.5))
  testthat::expect_equal(b$fields$elastic, as.numeric(scale(b$shape)))
  testthat::expect_equal(sapply(b$fields[1:3], stats::sd), c(geography=1,elastic=1,joint=1))
  testthat::expect_identical(b$fields$neither, rep(0,24L))
})

testthat::test_that("geometry gate cannot be passed by noisy curves alone", {
  s <- data.frame(representation=c("analytic","smoothed","noisy"),
                   median_phase_less_than_shape=c(TRUE,FALSE,TRUE))
  gate <- shape_smoke_gate(list(geometry_summary=s), list())
  testthat::expect_identical(gate$geometry_gate, "REVIEW_REQUIRED")
  testthat::expect_identical(gate$expected_tasks, 0L)
  testthat::expect_false(gate$smoke_96_executed)
  s$median_phase_less_than_shape <- c(TRUE,TRUE,FALSE)
  testthat::expect_identical(shape_smoke_gate(list(geometry_summary=s),list())$geometry_gate, "PASS")
})

testthat::test_that("geometry accepts mixed integer/double YAML shape levels", {
  cfg <- test_config
  cfg$geometry <- yaml::read_yaml(text="shape: [-0.5, 0, 0.5]\nlog_amplitude: [-0.65, 0.65]\nphase: [-0.8, 0.8]\ngrid_size: 101\nreplication: 1")
  input <- shape_geometry_inputs(cfg)
  testthat::expect_type(input$parameters$shape, "double")
  testthat::expect_equal(nrow(input$parameters), 12L)
  testthat::expect_identical(dim(input$monthly), c(36L,12L))
  testthat::expect_identical(input, shape_geometry_inputs(cfg))
  testthat::expect_identical(names(input$curves), c("analytic","smoothed","noisy"))
})

testthat::test_that("report names distinguish proposed methods and controls without recoding data", {
  dictionary <- report_method_dictionary()
  testthat::expect_identical(dictionary$method_id,
    c("OLS","GWR","Elastic","GEWR","GeoL2","GeoSRSF","GeoTV"))
  testthat::expect_equal(sum(dictionary$role=="Study-defined control"),3L)
  testthat::expect_identical(report_method_labels("GEWR"),"GEWR - proposed method")
  testthat::expect_match(report_method_labels("GeoTV"),"sqrt-TV")
  testthat::expect_match(report_method_labels("GeoSRSF"),"unaligned SRSF-L2")
  testthat::expect_error(report_method_labels("unknown"),"Unknown report method")
  testthat::expect_identical(report_method_labels("DP",strict=FALSE),"DP")
  raw <- data.frame(method=dictionary$method_id,he=c(Inf,Inf,0.2,0.3,2,0.4,0.5),RMSE=seq_len(7))
  before <- raw
  displayed <- report_method_table(raw)
  testthat::expect_identical(raw,before)
  testthat::expect_identical(displayed[c("he","RMSE")],raw[c("he","RMSE")])
  testthat::expect_identical(displayed$he_meaning,dictionary$he_meaning)
  testthat::expect_identical(displayed$method,dictionary$label)
  paired <- data.frame(comparator=factor(c("GeoL2","GeoTV")),difference=c(-0.1,0.2))
  testthat::expect_identical(report_method_table(paired)$difference,paired$difference)
  testthat::expect_identical(report_method_table(paired)$comparator,report_method_labels(paired$comparator))
})
