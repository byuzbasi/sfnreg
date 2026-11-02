testthat::test_that("balanced shape profile freezes its independent replication and settings", {
  path <- test_config_path("simulation-shape-balanced-rep4-v1.yml")
  testthat::skip_if_not(file.exists(path))
  cfg <- yaml::read_yaml(path)
  prior <- yaml::read_yaml(test_config_path("simulation-shape-smoke-rep3-v1.yml"))
  equivalent <- cfg
  equivalent$protocol_version <- prior$protocol_version
  equivalent$simulation$replication_id <- prior$simulation$replication_id
  equivalent$simulation$log_amplitude_range <- NULL
  equivalent$simulation$geography_pattern <- NULL
  equivalent$geometry$log_amplitude <- prior$geometry$log_amplitude
  equivalent$validation$target_ess_check <- NULL
  testthat::expect_identical(equivalent,prior)
  testthat::expect_identical(shape_smoke_replication(cfg), 4L)
  testthat::expect_identical(task_seed(cfg$seed, 96L, 4L), 29865251L)
  tasks <- shape_smoke_tasks(cfg)
  testthat::expect_equal(nrow(tasks), 8L)
  testthat::expect_identical(unique(tasks$replication), 4L)
  testthat::expect_identical(cfg$validation$target_ess_check, TRUE)
  for (change in c("id", "amplitude", "geography", "support", "geometry")) {
    bad <- cfg
    if (change == "id") bad$simulation$replication_id <- 3L
    if (change == "amplitude") bad$simulation$log_amplitude_range <- c(-0.4, 0.4)
    if (change == "geography") bad$simulation$geography_pattern <- "other"
    if (change == "support") bad$validation$target_ess_check <- FALSE
    if (change == "geometry") bad$geometry$log_amplitude <- c(-0.65, 0.65)
    testthat::expect_error(shape_smoke_replication(bad), "approved profile")
  }
})

testthat::test_that("balanced confirmation smoke freezes four new independent seeds", {
  reference <- yaml::read_yaml(test_config_path("simulation-shape-balanced-rep4-v1.yml"))
  seeds <- c(`5`=29866260L, `6`=29867269L, `7`=29868278L, `8`=29869287L)
  for (id in 5:8) {
    path <- test_config_path(sprintf("simulation-shape-balanced-rep%d-v1.yml", id))
    testthat::expect_true(file.exists(path))
    cfg <- yaml::read_yaml(path)
    equivalent <- cfg
    equivalent$simulation$replication_id <- 4L
    testthat::expect_identical(equivalent, reference)
    testthat::expect_identical(shape_smoke_replication(cfg), as.integer(id))
    testthat::expect_identical(task_seed(cfg$seed, 96L, id), unname(seeds[as.character(id)]))
    tasks <- shape_smoke_tasks(cfg)
    testthat::expect_identical(nrow(tasks), 8L)
    testthat::expect_identical(unique(tasks$replication), as.integer(id))
    base <- simulate_shape_base(96L, id, cfg)
    testthat::expect_identical(base$seed, unname(seeds[as.character(id)]))
    testthat::expect_identical(dim(base$monthly), c(36L, 96L))
  }
  invalid <- reference
  invalid$simulation$replication_id <- 9L
  testthat::expect_error(shape_smoke_replication(invalid), "approved profile")
})

testthat::test_that("balanced DGP changes both localization fields without changing X or error draws", {
  path <- test_config_path("simulation-shape-balanced-rep4-v1.yml")
  testthat::skip_if_not(file.exists(path))
  cfg <- yaml::read_yaml(path)
  old <- simulate_base(24L, 4L, cfg)
  new <- simulate_shape_base(24L, 4L, cfg)
  for (name in c("X", "coords", "geo", "errors", "phase", "seed"))
    testthat::expect_identical(new[[name]], old[[name]])
  testthat::expect_identical(new, simulate_shape_base(24L, 4L, cfg))
  testthat::expect_equal(log(new$amplitude), log(old$amplitude) * (0.3 / 0.65), tolerance=1e-14)
  testthat::expect_true(all(log(new$amplitude) >= -0.3 & log(new$amplitude) <= 0.3))
  testthat::expect_equal(new$monthly-new$latent, old$monthly-old$latent, tolerance=1e-14)
  g <- sin(pi * old$coords[,1]) * cos(pi * old$coords[,2])
  g <- as.numeric((g-mean(g))/stats::sd(g))
  z <- as.numeric((new$shape-mean(new$shape))/stats::sd(new$shape))
  joint <- g+z+0.5*g*z
  joint <- as.numeric((joint-mean(joint))/stats::sd(joint))
  testthat::expect_equal(new$fields$geography,g)
  testthat::expect_equal(new$fields$elastic,z)
  testthat::expect_equal(new$fields$joint,joint)
  testthat::expect_identical(new$fields$neither,old$fields$neither)
  testthat::expect_equal(vapply(new$fields[c("geography","elastic","joint")],stats::sd,numeric(1)),
    c(geography=1,elastic=1,joint=1))
  for (scenario in cfg$simulation$scenarios) {
    response <- simulation_response(new,scenario,"independent",cfg)
    testthat::expect_equal(response$beta[,"x1"],1+new$fields[[scenario]])
  }
})

testthat::test_that("balanced geometry retains twelve curves and the approved amplitude range", {
  path <- test_config_path("simulation-shape-balanced-rep4-v1.yml")
  testthat::skip_if_not(file.exists(path))
  cfg <- yaml::read_yaml(path)
  geometry <- shape_geometry_inputs(cfg)
  testthat::expect_equal(nrow(geometry$parameters),12L)
  testthat::expect_setequal(unique(geometry$parameters$log_amplitude),c(-0.3,0.3))
  testthat::expect_equal(geometry$parameters$true_tv,4*geometry$parameters$amplitude)
  testthat::expect_identical(geometry,shape_geometry_inputs(cfg))
})
