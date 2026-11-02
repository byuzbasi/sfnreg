task_seed <- function(seed, n, replication) {
  # Frozen deterministic mapping; seed does not depend on execution order or resume.
  as.integer((as.double(seed) + 100003 * n + 1009 * replication) %% 2147483646 + 1)
}

simulate_base <- function(n, replication, config) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(task_seed(config$seed, n, replication))
  coords <- cbind(stats::runif(n), stats::runif(n))
  t <- seq(0, 1, length.out = config$simulation$monthly_points)
  # A positive scale changes total variation, hence is identifiable in the elastic
  # quotient. Phase warps vary independently; the DGP never uses fitted kernel weights.
  amplitude <- exp(stats::runif(n, -0.65, 0.65))
  if (!is.null(config$simulation$amplitude_correlation) && config$simulation$amplitude_correlation > 0) {
    rho <- config$simulation$amplitude_correlation
    geographic_rank <- stats::qnorm((rank(sin(2*pi*coords[,1])*cos(pi*coords[,2]))-0.5)/n)
    score <- rho * geographic_rank + sqrt(1-rho^2) * stats::rnorm(n)
    amplitude <- exp(1.3 * stats::pnorm(score) - 0.65)
  }
  phase <- stats::runif(n, -0.8, 0.8)
  latent <- monthly <- matrix(0, length(t), n)
  for (i in seq_len(n)) {
    gamma <- if (abs(phase[i]) < 1e-8) t else expm1(phase[i] * t) / expm1(phase[i])
    latent[, i] <- 6 + amplitude[i] * (sin(2 * pi * gamma) + 0.35 * sin(4 * pi * gamma))
    monthly[, i] <- latent[, i] + stats::rnorm(length(t), sd = config$simulation$measurement_sd)
  }
  standard <- function(x) as.numeric((x - mean(x)) / stats::sd(x))
  geography <- standard(sin(2 * pi * coords[, 1]) * cos(pi * coords[, 2]))
  elastic <- standard(log(amplitude))
  joint <- standard(geography + elastic + 0.5 * geography * elastic)
  X <- cbind(intercept = 1, x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  geo <- as.matrix(stats::dist(coords))
  iid <- stats::rnorm(n)
  covariance <- exp(-geo / config$simulation$spatial_error_range)
  spatial <- as.numeric(t(chol(covariance + diag(1e-10, n))) %*% stats::rnorm(n))
  list(X = X, coords = coords, monthly = monthly, latent = latent, geo = geo,
       fields = list(geography = geography, elastic = elastic, joint = joint, neither = rep(0, n), phase = standard(phase)),
       errors = list(independent = iid, spatial = spatial), amplitude = amplitude, phase = phase,
       seed = task_seed(config$seed, n, replication))
}

simulation_response <- function(base, scenario, error, config) {
  beta <- cbind(intercept = rep(1, nrow(base$X)), x1 = 1 + base$fields[[scenario]], x2 = rep(-0.5, nrow(base$X)))
  list(y = rowSums(base$X * beta) + config$simulation$noise_sd * base$errors[[error]], beta = beta)
}

simulation_tasks <- function(config) {
  tasks<-expand.grid(n = config$simulation$sample_sizes,
    replication = seq_len(config$simulation$replications), scenario = config$simulation$scenarios,
    error = config$simulation$errors, stringsAsFactors = FALSE)
  tasks<-tasks[order(tasks$n,tasks$replication,tasks$scenario,tasks$error),]
  rownames(tasks)<-NULL
  tasks
}

validate_cv_result <- function(value, n, methods = 6L) {
  is.list(value) && nrow(value$cv$predictions) == n * methods &&
    nrow(value$cv$metrics) == methods && !anyDuplicated(paste(value$cv$predictions$method, value$cv$predictions$index)) &&
    all(value$cv$predictions$index %in% seq_len(n)) &&
    all(value$cv$predictions$status %in% c("ok", "low_ess", "rank_deficient", "no_valid_bandwidth", "invalid_weights"))
}

run_simulation <- function(config, run, stop_after_tasks = Inf) {
  tasks <- simulation_tasks(config)
  paths <- file.path(run$path, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  existing <- lapply(seq_along(paths), function(i) read_shard(paths[i], run$signature,
    function(v) validate_cv_result(v, tasks$n[i]) && identical(v$task, tasks[i, , drop = FALSE])))
  completed <- sum(!vapply(existing, is.null, logical(1))); base_completed <- completed
  results <- existing; cache_key <- NULL; last <- Sys.time(); recent <- NA_character_
  block_times <- list(); current_block_start <- Sys.time(); current_block_n <- NA_integer_
  eta <- function() {
    pending<-which(vapply(results,is.null,logical(1)))
    if(!length(pending)) return(0)
    remaining<-unique(tasks[pending,c("n","replication")])
    sizes<-unique(remaining$n)
    if(any(vapply(as.character(sizes),function(k)length(block_times[[k]])<2L,logical(1)))) return(NA_real_)
    sum(vapply(as.character(sizes),function(k) sum(remaining$n==as.integer(k))*stats::median(block_times[[k]]),numeric(1)))
  }
  heartbeat <- function(force = FALSE) {
    if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= config$runtime$progress_seconds) {
      progress(run, "simulation", nrow(tasks), completed, running = as.integer(completed < nrow(tasks)),
               base_completed = base_completed, recent = recent, eta_override = eta()); last <<- Sys.time()
    }
  }
  for (i in seq_len(nrow(tasks))) {
    if (!is.null(results[[i]])) next
    task <- tasks[i, , drop = FALSE]
    key <- paste(task$n, task$replication, sep = "-")
    if (!identical(key, cache_key)) {
      current_block_start <- Sys.time(); current_block_n <- task$n
      base <- simulate_base(task$n, task$replication, config)
      curves <- prepare_curves(base$monthly, config$functional$spline_df, config$functional$grid_size)
      distances <- distance_matrices(curves, base$geo, config,
        checkpoint_dir = file.path(run$path, "distance_chunks", key), signature = run$signature,
        heartbeat = function(a, b) heartbeat())
      cache_key <- key
    }
    response <- simulation_response(base, task$scenario, task$error, config)
    cv <- nested_cv(base$X, response$y, distances, base$coords, config$validation, heartbeat)
    maps <- full_local_maps(base$X, response$y, distances, base$coords, config$validation, heartbeat)
    recovery <- do.call(rbind, lapply(names(maps), function(method) data.frame(method = method,
      coefficient_RMSE = sqrt(mean((maps[[method]]$fit$coefficients - response$beta)^2)),
      failed_locations = sum(maps[[method]]$fit$status != "ok"))))
    value <- list(task = task, seed = base$seed, cv = cv, coefficient_recovery = recovery,
                   max_alignment_discrepancy = distances$max_directional_discrepancy)
    assert(validate_cv_result(value, task$n), "Simulation result failed validation")
    save_shard(value, paths[i], run$signature)
    results[[i]] <- value; completed <- completed + 1L; recent <- basename(paths[i])
    if(i==nrow(tasks) || tasks$n[i+1]!=task$n || tasks$replication[i+1]!=task$replication) {
      k<-as.character(current_block_n)
      # Only entirely fresh blocks estimate throughput; partially resumed blocks are not comparable.
      block_ids<-which(tasks$n==task$n & tasks$replication==task$replication)
      if(all(vapply(existing[block_ids],is.null,logical(1))))
        block_times[[k]]<-c(block_times[[k]],as.numeric(difftime(Sys.time(),current_block_start,units="secs")))
    }
    heartbeat(TRUE)
    if (completed - base_completed >= stop_after_tasks)
      stop("Intentional smoke interruption after validated task checkpoint", call. = FALSE)
  }
  metrics <- do.call(rbind, lapply(results, function(v) cbind(v$task[rep(1, nrow(v$cv$metrics)), ], v$cv$metrics)))
  write_csv(metrics, file.path(run$path, "simulation_metrics.csv"), replace = TRUE)
  recovery <- do.call(rbind, lapply(results, function(v) cbind(v$task[rep(1, nrow(v$coefficient_recovery)), ], v$coefficient_recovery)))
  write_csv(recovery, file.path(run$path, "coefficient_recovery.csv"), replace = TRUE)
  local_failures <- sum(recovery$failed_locations)
  gates <- list(expected_tasks = nrow(tasks), validated_tasks = completed,
    numerical_failures = sum(metrics$failures), complete = completed == nrow(tasks),
    local_fit_failures = local_failures,
    scientific_gate = if (any(metrics$failures > 0) || local_failures > 0) "REVIEW_REQUIRED" else "PASS")
  write_json(gates, file.path(run$path, "validation.json"), replace = TRUE)
  progress(run, "simulation", nrow(tasks), completed, base_completed = base_completed, recent = recent,
           status = "COMPLETED", eta_override = 0)
  write_manifest(run$path); verify_manifest(run$path)
  write_json(list(manifest_sha256 = sha256(file.path(run$path, "manifest.csv"))), file.path(run$path, "COMPLETED"))
  invisible(gates)
}

# Opt-in, fixed-data diagnostic. The production DGP and six-method API above
# remain unchanged; GeoTV is evaluated through the existing GEWR fitting path.
simulation_tv_distance <- function(curves) {
  zero <- numeric(length(curves$time))
  root_tv <- apply(curves$q, 2L, function(q)
    elastic_score(q, zero, curves$time, curves$time))
  list(root_tv = root_tv, distance = abs(outer(root_tv, root_tv, "-")))
}

simulation_diagnostic_cv <- function(base, y, distances, curves, validation,
                                     heartbeat = function() NULL) {
  cv <- nested_cv(base$X, y, distances, base$coords, validation, heartbeat)
  tv_distances <- distances
  tv_distances$elastic <- simulation_tv_distance(curves)$distance
  tv <- nested_cv(base$X, y, tv_distances, base$coords, validation, heartbeat,
                  methods = "GEWR")
  assert(identical(cv$outer_folds, tv$outer_folds), "GeoTV outer folds differ")
  for (name in c("predictions", "metrics", "bandwidths", "surfaces", "inner_folds")) {
    tv[[name]]$method <- "GeoTV"
    cv[[name]] <- rbind(cv[[name]], tv[[name]])
  }
  cv
}

read_simulation_smoke_source <- function(path) {
  verify_manifest(path)
  manifest_hash <- sha256(file.path(path, "manifest.csv"))
  meta <- jsonlite::read_json(file.path(path, "run.json"), simplifyVector = TRUE)
  marker <- jsonlite::read_json(file.path(path, "COMPLETED"), simplifyVector = TRUE)
  gate <- jsonlite::read_json(file.path(path, "validation.json"), simplifyVector = TRUE)
  assert(identical(marker$manifest_sha256, manifest_hash) && isTRUE(gate$complete) &&
           gate$scientific_gate == "PASS" && gate$expected_tasks == 8L &&
           gate$validated_tasks == 8L, "Expected a complete, validated baseline smoke")
  # Reconstruct the original R types; JSON alone loses integer/double distinctions.
  cfg <- yaml::read_yaml("config/study.yml")
  cfg$execution_mode <- "smoke"; cfg$kind <- "simulation"
  cfg$simulation$sample_sizes <- 48L; cfg$simulation$replications <- 1L
  cfg$validation$outer_folds <- 3L; cfg$validation$inner_folds <- 2L
  cfg$validation$grid_size <- 2L; cfg$validation$grid_expansions <- 0L
  cfg$validation$min_ess <- 8; cfg$validation$ess_per_parameter <- 1.5
  cfg$functional$grid_size <- 51L; cfg$functional$pair_chunk_size <- 200L
  assert(identical(jsonlite::toJSON(cfg, auto_unbox = TRUE),
                   jsonlite::toJSON(meta$config, auto_unbox = TRUE)) &&
           identical(meta$signature, object_hash(list(config = cfg, inputs = meta$inputs,
                     code = meta$code, software = meta$software))),
         "Source is not the frozen baseline smoke configuration/signature")
  numeric_files <- c("R/core.R", "R/distances.R", "R/validation.R", "src/gewr_core.cpp")
  assert(all(vapply(numeric_files, function(f) identical(sha256(f), meta$code[[f]]), logical(1))),
         "Source numerical implementation differs; cached-distance reuse is not validated")
  software <- software_record()
  assert(identical(software$R, meta$software$R) &&
           identical(software$platform, meta$software$platform) &&
           identical(software$packages, meta$software$packages), "Source software differs")
  tasks <- simulation_tasks(cfg)
  files <- file.path(path, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  assert(setequal(basename(files), list.files(file.path(path, "tasks"), "[.]rds$")),
         "Source task inventory differs")
  values <- lapply(seq_along(files), function(i) read_shard(files[i], meta$signature,
    function(v) validate_cv_result(v, 48L) && identical(v$task, tasks[i, , drop = FALSE])))
  base <- simulate_base(48L, 1L, cfg)
  curves <- prepare_curves(base$monthly, cfg$functional$spline_df, cfg$functional$grid_size)
  pair_dir <- file.path(path, "distance_chunks", "48-1")
  pair_files <- file.path(pair_dir, sprintf("pair-%06d.rds",
    seq_len(ceiling(choose(48L, 2L) / cfg$functional$pair_chunk_size))))
  manifest <- utils::read.csv(file.path(path, "manifest.csv"))
  assert(all(file.exists(pair_files)) &&
           all(substring(pair_files, nchar(path) + 2L) %in% manifest$path) &&
           setequal(basename(pair_files), list.files(pair_dir, "[.]rds$")),
         "Incomplete cached distances; this diagnostic never computes missing pairs")
  before <- vapply(pair_files, sha256, character(1))
  distances <- distance_matrices(curves, base$geo, cfg, pair_dir, meta$signature)
  assert(identical(before, vapply(pair_files, sha256, character(1))), "Source pair cache changed")
  # Reproduce all stored six-method results before any new comparison. This also
  # detects changes to regenerated X/y, county order, folds or preprocessing.
  for (i in seq_along(values)) {
    y <- simulation_response(base, tasks$scenario[i], tasks$error[i], cfg)$y
    replay <- nested_cv(base$X, y, distances, base$coords, cfg$validation)
    assert(identical(replay, values[[i]]$cv) && values[[i]]$seed == base$seed,
           paste("Source coarse-CV replay differs at task", i))
  }
  list(config = cfg, meta = meta, tasks = tasks, values = values, base = base,
       curves = curves, distances = distances, manifest_sha256 = manifest_hash)
}

run_simulation_diagnostic <- function(source, output, resume = FALSE, verify = FALSE,
                                      stop_after_tasks = Inf) {
  assert(length(stop_after_tasks) == 1L && !is.na(stop_after_tasks) &&
           stop_after_tasks > 0 && (is.infinite(stop_after_tasks) ||
           stop_after_tasks == floor(stop_after_tasks)), "Invalid smoke interruption count")
  assert(!dir.exists(output) || resume || verify, "Diagnostic exists; refusing overwrite")
  assert(!verify || file.exists(file.path(output, "COMPLETED")), "Diagnostic is incomplete")
  input <- read_simulation_smoke_source(source)
  dense <- input$config$validation
  dense$grid_size <- 8L; dense$grid_expansions <- 2L
  profiles <- list(coarse = input$config$validation, dense = dense)
  methods <- c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF", "GeoTV")
  tasks <- do.call(rbind, lapply(names(profiles), function(g) cbind(grid = g, input$tasks)))
  rownames(tasks) <- NULL
  cfg <- list(protocol = "simulation-fixed-distance-diagnostic-v1", execution_mode = "smoke",
    kind = "simulation_diagnostic", seed = input$config$seed, base_seed = input$base$seed,
    methods = methods, profiles = profiles, tasks = tasks,
    tv_definition = "absolute difference of exact piecewise-linear SRSF L2 norms")
  inputs <- list(source = normalizePath(source), manifest_sha256 = input$manifest_sha256,
                 signature = input$meta$signature)
  paths <- file.path(output, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  valid <- function(v, i) {
    if (!is.list(v) || !identical(v$task, tasks[i, , drop = FALSE]) ||
        !validate_cv_result(v, 48L, methods = 7L) ||
        !setequal(v$cv$metrics$method, methods)) return(FALSE)
    original <- input$values[[which(input$tasks$scenario == tasks$scenario[i] &
                                     input$tasks$error == tasks$error[i])]]$cv
    pred <- v$cv$predictions
    y <- simulation_response(input$base, tasks$scenario[i], tasks$error[i], input$config)$y
    identical(v$cv$outer_folds, original$outer_folds) &&
      all(pred$observed == y[pred$index]) && all(pred$fold == original$outer_folds[pred$index]) &&
      all(vapply(methods, function(m) {
        a <- v$cv$inner_folds[v$cv$inner_folds$method == m, c("outer_fold", "index", "fold")]
        b <- original$inner_folds[original$inner_folds$method == "GEWR", names(a)]
        isTRUE(all.equal(a, b, check.attributes = FALSE))
      }, logical(1))) && nrow(v$cv$bandwidths) == length(methods) * 3L
  }
  read_results <- function(signature) lapply(seq_along(paths), function(i)
    read_shard(paths[i], signature, function(v) valid(v, i)))
  verify_done <- function() {
    verify_manifest(output)
    meta <- jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)
    marker <- jsonlite::read_json(file.path(output, "COMPLETED"), simplifyVector = TRUE)
    gate <- jsonlite::read_json(file.path(output, "validation.json"), simplifyVector = TRUE)
    assert(identical(meta$signature, object_hash(list(config = cfg, inputs = inputs,
      code = meta$code, software = meta$software))) &&
      identical(marker$manifest_sha256, sha256(file.path(output, "manifest.csv"))),
      "Diagnostic signature or completion marker mismatch")
    values <- read_results(meta$signature)
    assert(all(!vapply(values, is.null, logical(1))) && gate$expected_tasks == nrow(tasks) &&
      gate$validated_tasks == nrow(tasks) && isTRUE(gate$complete) &&
      setequal(basename(paths), list.files(file.path(output, "tasks"), "[.]rds$")),
      "Diagnostic task inventory is incomplete")
    tables <- simulation_diagnostic_tables(values)
    for (name in names(tables)) {
      saved <- utils::read.csv(file.path(output, paste0(name, ".csv")))
      assert(isTRUE(all.equal(saved, tables[[name]], tolerance = 1e-9, check.attributes = FALSE)),
             paste("Diagnostic aggregate differs:", name))
    }
    failures <- sum(tables$metrics$failures)
    assert(gate$numerical_failures == failures && gate$invalid_bandwidths ==
      sum(!tables$bandwidths$valid) && gate$technical_gate ==
      if (failures == 0L && all(tables$bandwidths$valid)) "PASS" else "REVIEW_REQUIRED",
      "Diagnostic numerical gate differs from task outputs")
    cat("Verified", nrow(tasks), "smoke diagnostic tasks and", nrow(tables$predictions),
        "held-out predictions; technical gate:", gate$technical_gate, "\n")
    invisible(gate)
  }
  if (verify || file.exists(file.path(output, "COMPLETED"))) {
    if (resume) assert(identical(scientific_signature(cfg, inputs),
      jsonlite::read_json(file.path(output, "run.json"))$signature), "Completed-run signature mismatch")
    return(verify_done())
  }
  run <- new_run(output, cfg, inputs, resume)
  on.exit(close_run(run), add = TRUE)
  values <- read_results(run$signature)
  completed <- sum(!vapply(values, is.null, logical(1))); base_completed <- completed
  recent <- NA_character_; last <- Sys.time()
  durations <- list(coarse = numeric(), dense = numeric())
  eta <- function() {
    pending <- which(vapply(values, is.null, logical(1)))
    if (!length(pending)) return(0)
    grids <- unique(tasks$grid[pending])
    if (any(vapply(grids, function(g) length(durations[[g]]) < 2L, logical(1)))) return(NA_real_)
    sum(vapply(grids, function(g) sum(tasks$grid[pending] == g) * stats::median(durations[[g]]), numeric(1)))
  }
  heartbeat <- function(force = FALSE) {
    if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= 30) {
      progress(run, "simulation_diagnostic", nrow(tasks), completed,
        running = as.integer(completed < nrow(tasks)), base_completed = base_completed, recent = recent,
        eta_override = eta())
      last <<- Sys.time()
    }
  }
  tryCatch({
    heartbeat(TRUE)
    for (i in seq_len(nrow(tasks))) {
      if (!is.null(values[[i]])) next
      started <- Sys.time()
      y <- simulation_response(input$base, tasks$scenario[i], tasks$error[i], input$config)$y
      cv <- simulation_diagnostic_cv(input$base, y, input$distances, input$curves,
                                      profiles[[tasks$grid[i]]], heartbeat)
      value <- list(task = tasks[i, , drop = FALSE], seed = input$base$seed, cv = cv)
      assert(valid(value, i), "Diagnostic folds, sample or output dimensions differ")
      save_shard(value, paths[i], run$signature)
      values[[i]] <- value; completed <- completed + 1L; recent <- basename(paths[i])
      g <- tasks$grid[i]
      durations[[g]] <- c(durations[[g]], as.numeric(difftime(Sys.time(), started, units = "secs")))
      heartbeat(TRUE)
      if (completed - base_completed >= stop_after_tasks)
        stop("Intentional diagnostic smoke interruption after validated task checkpoint", call. = FALSE)
    }
    tables <- simulation_diagnostic_tables(values)
    report_simulation_diagnostic(tables, output)
    tv <- simulation_tv_distance(input$curves)
    pairs <- which(upper.tri(input$distances$elastic), arr.ind = TRUE)
    write_csv(data.frame(i = pairs[, 1], j = pairs[, 2],
      elastic = input$distances$elastic[pairs], tv = tv$distance[pairs]),
      file.path(output, "elastic_tv_pairs.csv"), replace = TRUE)
    write_csv(data.frame(index = seq_len(48L), root_tv = tv$root_tv),
      file.path(output, "curve_tv_features.csv"), replace = TRUE)
    verify_manifest(source)
    assert(identical(input$manifest_sha256, sha256(file.path(source, "manifest.csv"))),
           "Source manifest changed")
    joint <- tables$paired_comparisons
    joint <- joint[joint$grid == "dense" & joint$scenario == "joint" &
                     joint$comparator %in% c("OLS", "GWR", "Elastic"), ]
    numerical_failures <- sum(tables$metrics$failures)
    invalid_bandwidths <- sum(!tables$bandwidths$valid)
    gate <- list(expected_tasks = nrow(tasks), validated_tasks = completed, complete = TRUE,
      expected_predictions = 48L * 7L * nrow(tasks), numerical_failures = numerical_failures,
      invalid_bandwidths = invalid_bandwidths, source_coarse_replay_identical = TRUE,
      source_unchanged = TRUE, technical_gate = if (numerical_failures == 0L &&
        invalid_bandwidths == 0L) "PASS" else "REVIEW_REQUIRED",
      performance_status = "DESCRIPTIVE_ONLY_SINGLE_REPLICATION",
      GEWR_joint_RMSE_lower_than_three = lapply(split(joint, joint$error), function(d)
        nrow(d) == 3L && all(is.finite(d$RMSE_GEWR_minus_comparator) & d$RMSE_GEWR_minus_comparator < 0)),
      elastic_tv_spearman = stats::cor(input$distances$elastic[pairs], tv$distance[pairs], method = "spearman"))
    write_json(gate, file.path(output, "validation.json"), replace = TRUE)
    progress(run, "simulation_diagnostic", nrow(tasks), completed, base_completed = base_completed,
      recent = recent, status = "COMPLETED", eta_override = 0)
    write_manifest(output); verify_manifest(output)
    write_json(list(manifest_sha256 = sha256(file.path(output, "manifest.csv"))), file.path(output, "COMPLETED"))
    verify_done()
  }, error = function(e) {
    write_json(list(error = conditionMessage(e), utc = utc_now()),
      tempfile("failure-", tmpdir = output, fileext = ".json"))
    progress(run, "simulation_diagnostic", nrow(tasks), completed,
      failed = as.integer(completed < nrow(tasks)), recent = recent, status = "FAILED", eta_override = NA_real_)
    stop(e)
  })
}

# Separate approved shape family; default simulate_base() and its random stream
# are unchanged. The shape draw is taken AFTER the baseline draws are complete.
two_peak_curve <- function(time, amplitude, shape, phase) {
  gamma <- if (abs(phase) < 1e-8) time else expm1(phase * time) / expm1(phase)
  derivative_gamma <- if (abs(phase) < 1e-8) rep(1, length(time)) else
    phase * exp(phase * time) / expm1(phase)
  height <- amplitude * ifelse(gamma <= 0.5, 1 + shape, 1 - shape)
  f <- 6 + height * sin(2 * pi * gamma)^2
  derivative <- height * 2 * pi * sin(4 * pi * gamma) * derivative_gamma
  list(f = f, derivative = derivative, q = gewr_srsf_cpp(derivative), gamma = gamma)
}

simulate_shape_base <- function(n, replication, config) {
  base <- simulate_base(n, replication, config)
  measurement_error <- base$monthly - base$latent
  balanced <- identical(config$protocol_version, "gewr-shape-balanced-smoke-v1")
  if (balanced) {
    bounds <- config$simulation$log_amplitude_range
    assert(identical(as.numeric(bounds), c(-0.3, 0.3)) &&
      identical(config$simulation$geography_pattern, "sin_pi_x_cos_pi_y") &&
      is.null(config$simulation$amplitude_correlation),
      "Balanced shape profile settings differ from the approved design")
    # Affine rescaling retains the baseline uniform draw/rank and the RNG stream.
    u <- (log(base$amplitude) + 0.65) / 1.3
    base$amplitude <- exp(bounds[1] + diff(bounds) * u)
  }
  base$shape <- stats::runif(n, config$simulation$shape_range[1], config$simulation$shape_range[2])
  time <- seq(0, 1, length.out = config$simulation$monthly_points)
  base$latent <- vapply(seq_len(n), function(i)
    two_peak_curve(time, base$amplitude[i], base$shape[i], base$phase[i])$f, numeric(length(time)))
  base$monthly <- base$latent + measurement_error
  standard <- function(x) as.numeric((x - mean(x)) / stats::sd(x))
  if (balanced)
    base$fields$geography <- standard(sin(pi * base$coords[, 1]) * cos(pi * base$coords[, 2]))
  base$fields$elastic <- standard(base$shape)
  g <- base$fields$geography; z <- base$fields$elastic
  base$fields$joint <- standard(g + z + 0.5 * g * z)
  base
}

shape_geometry_inputs <- function(config) {
  # YAML represents mixed integer/double arrays as lists; use a numeric column.
  parameters <- expand.grid(shape = as.numeric(unlist(config$geometry$shape, use.names = FALSE)),
    log_amplitude = config$geometry$log_amplitude, phase = config$geometry$phase,
    KEEP.OUT.ATTRS = FALSE)
  parameters$amplitude <- exp(parameters$log_amplitude)
  parameters$true_tv <- 4 * parameters$amplitude
  time <- seq(0, 1, length.out = config$geometry$grid_size)
  month <- seq(0, 1, length.out = config$simulation$monthly_points)
  evaluate <- function(t, what) vapply(seq_len(nrow(parameters)), function(i)
    two_peak_curve(t, parameters$amplitude[i], parameters$shape[i], parameters$phase[i])[[what]], numeric(length(t)))
  latent <- evaluate(month, "f")
  RNGkind("L'Ecuyer-CMRG")
  set.seed(task_seed(config$seed, nrow(parameters), config$geometry$replication))
  observed <- latent + matrix(stats::rnorm(length(latent), sd = config$simulation$measurement_sd), nrow(latent))
  list(parameters = parameters, monthly = observed, latent_monthly = latent,
    seed = task_seed(config$seed, nrow(parameters), config$geometry$replication),
    curves = list(analytic = list(time = time, f = evaluate(time, "f"), q = evaluate(time, "q")),
      smoothed = prepare_curves(latent, config$functional$spline_df, config$geometry$grid_size),
      noisy = prepare_curves(observed, config$functional$spline_df, config$geometry$grid_size)))
}

shape_geometry_tables <- function(input, distances) {
  p <- input$parameters
  ij <- which(upper.tri(matrix(0, nrow(p), nrow(p))), arr.ind = TRUE)
  i <- ij[, 1]; j <- ij[, 2]
  same_a <- p$amplitude[i] == p$amplitude[j]
  same_z <- p$shape[i] == p$shape[j]
  same_phase <- p$phase[i] == p$phase[j]
  kind <- ifelse(same_a & same_z & !same_phase, "phase_only",
    ifelse(same_a & same_phase & !same_z, "shape_only",
      ifelse(same_z & same_phase & !same_a, "amplitude_only", "mixed")))
  pairs <- do.call(rbind, lapply(names(distances), function(name) {
    tv <- simulation_tv_distance(input$curves[[name]])
    data.frame(representation = name, i = i, j = j, kind = kind,
      elastic = distances[[name]]$elastic[ij], identity_srsf = distances[[name]]$srsf[ij],
      curve_l2 = distances[[name]]$l2[ij], estimated_tv_distance = tv$distance[ij],
      true_tv_distance = abs(sqrt(p$true_tv[i]) - sqrt(p$true_tv[j])))
  }))
  features <- do.call(rbind, lapply(names(distances), function(name) {
    tv <- simulation_tv_distance(input$curves[[name]])
    cbind(representation = name, index = seq_len(nrow(p)), p,
          estimated_tv = tv$root_tv^2)
  }))
  summary <- do.call(rbind, lapply(split(pairs, pairs$representation), function(d) {
    phase <- d$elastic[d$kind == "phase_only"]
    shape <- d$elastic[d$kind == "shape_only"]
    data.frame(representation = d$representation[1], phase_pairs = length(phase), shape_pairs = length(shape),
      median_phase_distance = stats::median(phase), median_shape_distance = stats::median(shape),
      median_phase_less_than_shape = stats::median(phase) < stats::median(shape),
      max_elastic_minus_identity = max(d$elastic - d$identity_srsf))
  }))
  rownames(pairs) <- rownames(features) <- rownames(summary) <- NULL
  list(geometry_pairs = pairs, geometry_features = features, geometry_summary = summary)
}

shape_recovery <- function(base, response, distances, curves, validation, heartbeat) {
  maps <- full_local_maps(base$X, response$y, distances, base$coords, validation, heartbeat)
  for (method in c("GeoL2", "GeoSRSF", "GeoTV")) {
    de <- switch(method, GeoL2 = distances$l2, GeoSRSF = distances$srsf,
                  GeoTV = simulation_tv_distance(curves)$distance)
    ids <- seq_len(nrow(base$X))
    tuned <- tune_bandwidth(base$X, response$y, distances$geo, de, base$coords, ids,
                            "GEWR", validation, heartbeat)
    if (isTRUE(validation$target_ess_check))
      tuned <- target_supported_bandwidth(tuned, distances$geo, de, ids, ids,
        validation, ncol(base$X))
    fit <- predict_local(base$X, response$y, distances$geo, de, ids, ids, tuned$hg, tuned$he, validation)
    if (!tuned$valid) { fit$coefficients[,] <- NA_real_; fit$status[] <- "no_valid_bandwidth" }
    maps[[method]] <- list(fit = fit, tuning = tuned)
  }
  list(maps = maps, recovery = do.call(rbind, lapply(names(maps), function(method) {
    delta <- maps[[method]]$fit$coefficients - response$beta
    data.frame(method = method, term = c("all_coefficients", colnames(base$X)),
      coefficient_RMSE = c(sqrt(mean(delta^2)), sqrt(colMeans(delta^2))),
      failed_locations = sum(maps[[method]]$fit$status != "ok"))
  })))
}

shape_smoke_gate <- function(geometry_tables, values) {
  summary <- geometry_tables$geometry_summary
  passed <- all(summary$median_phase_less_than_shape[summary$representation %in% c("analytic", "smoothed")])
  cv <- if (length(values)) simulation_diagnostic_tables(values) else NULL
  failures <- if (length(values)) sum(cv$metrics$failures) else 0L
  invalid <- if (length(values)) sum(!cv$bandwidths$valid) else 0L
  map_failures <- if (length(values)) sum(vapply(values, function(v)
    sum(v$recovery$failed_locations[v$recovery$term == "all_coefficients"]), numeric(1))) else 0L
  list(complete = TRUE, geometry_gate = if (passed) "PASS" else "REVIEW_REQUIRED",
    smoke_96_executed = length(values) > 0L, expected_tasks = if (passed) 8L else 0L,
    validated_tasks = length(values), expected_predictions = if (passed) 96L * 7L * 8L else 0L,
    numerical_failures = failures, invalid_bandwidths = invalid, local_fit_failures = map_failures,
    technical_gate = if (failures + invalid + map_failures == 0L) "PASS" else "REVIEW_REQUIRED",
    performance_status = if (passed) "DESCRIPTIVE_ONLY_SINGLE_REPLICATION" else "NOT_FITTED_GEOMETRY_GATE",
    GEWR_joint_RMSE_lower_than_three = if (passed && length(values)) lapply(c("independent", "spatial"), function(e) {
      d <- cv$paired_comparisons
      d <- d[d$scenario == "joint" & d$error == e & d$comparator %in% c("OLS", "GWR", "Elastic"), ]
      list(error = e, lower_RMSE = nrow(d) == 3L && all(is.finite(d$RMSE_GEWR_minus_comparator) & d$RMSE_GEWR_minus_comparator < 0))
    }) else NULL)
}

shape_smoke_replication <- function(cfg) {
  repeat_protocol <- identical(cfg$protocol_version, "gewr-shape-smoke-repeat-v1")
  balanced_protocol <- identical(cfg$protocol_version, "gewr-shape-balanced-smoke-v1")
  assert((identical(cfg$protocol_version, "gewr-shape-smoke-v1") || repeat_protocol || balanced_protocol) &&
    identical(cfg$kind, "simulation_shape_smoke") && cfg$execution_mode == "smoke" &&
    identical(as.integer(cfg$simulation$sample_sizes), 96L) && cfg$simulation$replications == 1L &&
    cfg$functional$grid_size == 51L && cfg$runtime$workers == 1L,
    "This entry point is restricted to the approved 96-observation, one-replication smoke")
  id <- cfg$simulation$replication_id
  if (balanced_protocol) {
    assert(is.numeric(id) && length(id) == 1L && !is.na(id) && id %in% 4:8 &&
      identical(as.numeric(cfg$simulation$log_amplitude_range), c(-0.3, 0.3)) &&
      identical(as.numeric(cfg$geometry$log_amplitude), c(-0.3, 0.3)) &&
      identical(cfg$simulation$geography_pattern, "sin_pi_x_cos_pi_y") &&
      is.null(cfg$simulation$amplitude_correlation) &&
      isTRUE(cfg$validation$target_ess_check),
      "Balanced shape smoke settings differ from the approved profile")
    return(as.integer(id))
  }
  if (!repeat_protocol) {
    assert(is.null(id), "The historical v1 smoke uses replication 1")
    return(1L)
  }
  assert(is.numeric(id) && length(id) == 1L && !is.na(id) && id %in% c(2L, 3L),
    "The repeat smoke permits only prespecified replication IDs 2 and 3")
  as.integer(id)
}

shape_smoke_tasks <- function(cfg) {
  id <- shape_smoke_replication(cfg)
  tasks <- cbind(grid = "dense", simulation_tasks(cfg))
  tasks$replication <- id
  assert(nrow(tasks) == 8L, "Expected four scenarios and two error structures")
  tasks
}

run_shape_smoke <- function(config_path, output, resume = FALSE, verify = FALSE,
                            stop_after_chunks = Inf, stop_after_tasks = Inf) {
  cfg <- yaml::read_yaml(config_path)
  replication <- shape_smoke_replication(cfg)
  saved_config_protocol <- cfg$protocol_version %in%
    c("gewr-shape-smoke-repeat-v1", "gewr-shape-balanced-smoke-v1")
  for (count in list(stop_after_chunks, stop_after_tasks)) assert(length(count) == 1L &&
    !is.na(count) && count > 0 && (is.infinite(count) || count == floor(count)), "Invalid interruption count")
  assert(!dir.exists(output) || resume || verify, "Shape smoke exists; refusing overwrite")
  assert(!verify || file.exists(file.path(output, "COMPLETED")), "Shape smoke is incomplete")
  geometry <- shape_geometry_inputs(cfg)
  assert(nrow(geometry$parameters) == 12L, "Geometry must contain exactly 12 curves")
  stages <- names(geometry$curves)
  geometry_paths <- file.path(output, "geometry", paste0(stages, ".rds"))
  tasks <- shape_smoke_tasks(cfg)
  task_paths <- file.path(output, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  base <- simulate_shape_base(96L, replication, cfg)
  curves <- prepare_curves(base$monthly, cfg$functional$spline_df, cfg$functional$grid_size)
  outer <- spatial_blocks(base$coords, cfg$validation$outer_folds)
  methods <- c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF", "GeoTV")
  valid_task <- function(v, k) {
    if (!is.list(v) || !identical(v$task, tasks[k, , drop = FALSE]) ||
        !validate_cv_result(v, 96L, 7L) || !setequal(v$cv$metrics$method, methods) ||
        !identical(v$cv$outer_folds, outer) || !identical(v$seed, base$seed)) return(FALSE)
    p <- v$cv$predictions
    y <- simulation_response(base, tasks$scenario[k], tasks$error[k], cfg)$y
    all(p$observed == y[p$index]) && all(p$fold == outer[p$index]) &&
      nrow(v$recovery) == 7L * (ncol(base$X) + 1L) &&
      setequal(names(v$maps), methods) && all(vapply(v$maps, function(m)
        identical(dim(m$fit$coefficients), c(96L, ncol(base$X))), logical(1))) &&
      nrow(v$cv$bandwidths) == 7L * cfg$validation$outer_folds &&
      all(vapply(methods, function(method) {
        d <- v$cv$inner_folds[v$cv$inner_folds$method == method, ]
        expected <- do.call(rbind, lapply(sort(unique(outer)), function(f) {
          train <- which(outer != f)
          data.frame(outer_fold = f, index = train,
                     fold = spatial_blocks(base$coords[train, , drop = FALSE], cfg$validation$inner_folds))
        }))
        isTRUE(all.equal(d[, names(expected)], expected, check.attributes = FALSE))
      }, logical(1)))
  }
  read_values <- function(signature) lapply(seq_along(task_paths), function(k)
    read_shard(task_paths[k], signature, function(v) valid_task(v, k)))
  read_geometry <- function(signature) setNames(lapply(geometry_paths, function(p)
    read_shard(p, signature, function(d) validate_distances(d) && nrow(d$elastic) == 12L)), stages)
  collect_tables <- function(values, gt) {
    if (!length(values)) return(gt)
    tables <- simulation_diagnostic_tables(values)
    tables$coefficient_recovery <- do.call(rbind, lapply(values, function(v)
      cbind(v$task[rep(1L, nrow(v$recovery)), , drop = FALSE], v$recovery)))
    rownames(tables$coefficient_recovery) <- NULL
    c(gt, tables)
  }
  verify_done <- function() {
    verify_manifest(output)
    if (saved_config_protocol) assert(identical(yaml::read_yaml(file.path(output, "config.yml")), cfg),
      "Saved shape smoke configuration differs")
    meta <- jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)
    marker <- jsonlite::read_json(file.path(output, "COMPLETED"), simplifyVector = TRUE)
    assert(identical(marker$manifest_sha256, sha256(file.path(output, "manifest.csv"))) &&
      identical(meta$signature, object_hash(list(config = cfg, inputs = NULL, code = meta$code, software = meta$software))),
      "Shape smoke signature or completion marker differs")
    gd <- read_geometry(meta$signature)
    assert(all(!vapply(gd, is.null, logical(1))), "Geometry output is incomplete")
    gt <- shape_geometry_tables(geometry, gd)
    gate <- jsonlite::read_json(file.path(output, "validation.json"), simplifyVector = TRUE)
    values <- if (isTRUE(gate$smoke_96_executed)) read_values(meta$signature) else list()
    assert(all(!vapply(values, is.null, logical(1))) &&
      length(list.files(file.path(output, "tasks"), "[.]rds$")) == length(values), "Task inventory differs")
    expected_gate <- shape_smoke_gate(gt, values)
    assert(identical(jsonlite::toJSON(gate, auto_unbox = TRUE, null = "null"),
                     jsonlite::toJSON(expected_gate, auto_unbox = TRUE, null = "null")) &&
      gate$validated_tasks == gate$expected_tasks, "Shape smoke gate differs")
    for (name in names(collect_tables(values, gt))) {
      expected <- collect_tables(values, gt)[[name]]
      saved <- utils::read.csv(file.path(output, paste0(name, ".csv")))
      assert(shape_smoke_table_equal(saved, expected, name),
             paste("Shape smoke aggregate differs:", name))
    }
    if (identical(cfg$protocol_version, "gewr-shape-balanced-smoke-v1") && length(values)) {
      record <- read_shard(file.path(output, "base.rds"), meta$signature)
      design <- shape_design_diagnostics(record$base, record$distances, record$curves, outer)
      for (name in names(design)) {
        saved <- utils::read.csv(file.path(output, paste0("design_", name, ".csv")))
        assert(shape_smoke_table_equal(saved, design[[name]], name),
          paste("Balanced shape design diagnostic differs:", name))
      }
    }
    cat("Verified geometry and", length(values), "shape smoke tasks; geometry gate:",
         gate$geometry_gate, "; technical gate:", gate$technical_gate, "\n")
    invisible(gate)
  }
  if (verify || file.exists(file.path(output, "COMPLETED"))) {
    if (resume) assert(identical(scientific_signature(cfg),
      jsonlite::read_json(file.path(output, "run.json"))$signature), "Completed-run signature mismatch")
    return(verify_done())
  }
  run <- new_run(output, cfg, resume = resume)
  on.exit(close_run(run), add = TRUE)
  tryCatch({
    if (saved_config_protocol) {
      config_copy <- file.path(output, "config.yml")
      if (file.exists(config_copy)) assert(identical(yaml::read_yaml(config_copy), cfg),
        "Saved shape smoke configuration differs") else atomic_write(config_copy, function(p)
          assert(file.copy(config_path, p, overwrite = FALSE), "Could not save smoke configuration"))
    }
    gd <- read_geometry(run$signature)
    geometry_done <- sum(!vapply(gd, is.null, logical(1)))
    progress(run, "geometry", 3L, geometry_done, running = as.integer(geometry_done < 3L), eta_override = NA_real_)
    for (name in stages) {
      if (!is.null(gd[[name]])) next
      callback <- function(a, b) progress(run, "geometry", 3L, geometry_done, running = 1L,
        recent = paste0(name, ": ", a, "/", b, " pair chunks validated"), eta_override = NA_real_)
      gd[[name]] <- distance_matrices(geometry$curves[[name]], matrix(0, 12L, 12L), cfg,
        file.path(output, "geometry", "distance_chunks", name), run$signature, callback)
      save_shard(gd[[name]], file.path(output, "geometry", paste0(name, ".rds")), run$signature)
      geometry_done <- geometry_done + 1L
      progress(run, "geometry", 3L, geometry_done, recent = name, eta_override = NA_real_)
    }
    gt <- shape_geometry_tables(geometry, gd)
    geometry_gate <- shape_smoke_gate(gt, list())$geometry_gate
    report_shape_geometry(geometry, gt, output)
    values <- list()
    if (geometry_gate == "PASS") {
      cat("Geometry gate PASS; starting the approved 96-observation smoke, replication",
          replication, "seed", base$seed, "\n"); flush(stdout())
      pair_key <- paste(96L, replication, sep = "-")
      pair_dir <- file.path(output, "distance_chunks", pair_key)
      total_chunks <- ceiling(choose(96L, 2L) / cfg$functional$pair_chunk_size)
      # Inspect and validate existing envelopes once, before counting resumed work.
      cached <- list.files(pair_dir, "^pair-[0-9]{6}[.]rds$", full.names = TRUE)
      base_chunks <- length(cached)
      assert(identical(basename(cached), sprintf("pair-%06d.rds", seq_len(base_chunks))),
             "Existing shape pair chunks are not a consecutive prefix")
      pair_indices <- which(upper.tri(base$geo), arr.ind = TRUE)
      for (chunk in seq_along(cached)) {
        ids <- seq.int((chunk-1L)*cfg$functional$pair_chunk_size+1L,
          min(chunk*cfg$functional$pair_chunk_size, nrow(pair_indices)))
        expected_pairs <- pair_indices[ids, , drop = FALSE]
        read_shard(cached[chunk], run$signature, function(v)
          identical(v$pairs, expected_pairs) && is.matrix(v$values) &&
          identical(dim(v$values), c(length(ids), 4L)) &&
          all(is.finite(v$values)) && all(v$values >= 0))
      }
      stage_run <- run; stage_run$started <- Sys.time()
      callback <- function(a, b) {
        done <- max(a, base_chunks)
        progress(stage_run, "distances", b, done,
          running = as.integer(done < b), base_completed = base_chunks,
          recent = if (done) sprintf("%s/pair-%06d.rds", pair_key, done) else NA_character_)
      }
      callback(base_chunks, total_chunks)
      distances <- distance_matrices(curves, base$geo, cfg, pair_dir, run$signature, callback,
                                      stop_after = stop_after_chunks)
      base_path <- file.path(output, "base.rds")
      record <- list(base = base, curves = curves, distances = distances)
      if (file.exists(base_path)) assert(identical(read_shard(base_path, run$signature), record),
                                        "Shape base checkpoint differs") else save_shard(record, base_path, run$signature)
      values <- read_values(run$signature)
      completed <- sum(!vapply(values, is.null, logical(1))); initial <- completed
      recent <- if (completed) basename(task_paths[tail(which(!vapply(values, is.null, logical(1))), 1L)]) else NA_character_
      stage_run$started <- Sys.time(); last <- Sys.time()
      heartbeat <- function(force = FALSE) {
        if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= cfg$runtime$progress_seconds) {
          progress(stage_run, "shape_models", nrow(tasks), completed,
            running = as.integer(completed < nrow(tasks)), base_completed = initial,
            recent = recent)
          last <<- Sys.time()
        }
      }
      heartbeat(TRUE)
      for (k in seq_len(nrow(tasks))) {
        if (!is.null(values[[k]])) next
        response <- simulation_response(base, tasks$scenario[k], tasks$error[k], cfg)
        cv <- simulation_diagnostic_cv(base, response$y, distances, curves, cfg$validation, heartbeat)
        recovery <- shape_recovery(base, response, distances, curves, cfg$validation, heartbeat)
        value <- c(list(task = tasks[k, , drop = FALSE], seed = base$seed, cv = cv), recovery)
        assert(valid_task(value, k), "Shape smoke sample, folds or dimensions differ")
        save_shard(value, task_paths[k], run$signature)
        values[[k]] <- value; completed <- completed + 1L
        recent <- basename(task_paths[k])
        heartbeat(TRUE)
        if (completed - initial >= stop_after_tasks)
          stop("Intentional shape smoke interruption after validated task checkpoint", call. = FALSE)
      }
      tables <- simulation_diagnostic_tables(values)
      report_simulation_diagnostic(tables, output)
      report_shape_recovery(values, output)
      if (identical(cfg$protocol_version, "gewr-shape-balanced-smoke-v1")) {
        design <- shape_design_diagnostics(base, distances, curves, outer)
        for (name in names(design)) {
          write_csv(design[[name]], file.path(output, paste0("design_", name, ".csv")), replace=TRUE)
          write_table_html(design[[name]], file.path(output, paste0("design_", name, ".html")),
            paste("Balanced shape design diagnostic:", name, "(descriptive only)"))
        }
      }
    }
    for (name in names(collect_tables(values, gt)))
      write_csv(collect_tables(values, gt)[[name]], file.path(output, paste0(name, ".csv")), replace = TRUE)
    gate <- shape_smoke_gate(gt, values)
    write_json(gate, file.path(output, "validation.json"), replace = TRUE)
    progress(run, "shape_validation", 1L, 1L, status = "COMPLETED", eta_override = 0)
    write_manifest(output); verify_manifest(output)
    write_json(list(manifest_sha256 = sha256(file.path(output, "manifest.csv"))), file.path(output, "COMPLETED"))
    verify_done()
  }, error = function(e) {
    write_json(list(error = conditionMessage(e), utc = utc_now()),
      tempfile("failure-", tmpdir = output, fileext = ".json"))
    path <- file.path(output, "progress.json")
    if (file.exists(path)) {
      p <- jsonlite::read_json(path, simplifyVector = TRUE)
      progress(run, p$stage, p$total, p$completed, failed = as.integer(p$completed < p$total),
        recent = p$most_recent_unit, status = "FAILED", eta_override = NA_real_)
    }
    stop(e)
  })
}

read_shape_support_source <- function(path) {
  verify_manifest(path)
  meta <- jsonlite::read_json(file.path(path, "run.json"), simplifyVector=TRUE)
  marker <- jsonlite::read_json(file.path(path, "COMPLETED"), simplifyVector=TRUE)
  gate <- jsonlite::read_json(file.path(path, "validation.json"), simplifyVector=TRUE)
  cfg_path <- if (meta$config$protocol_version %in%
    c("gewr-shape-smoke-repeat-v1", "gewr-shape-balanced-smoke-v1"))
    file.path(path,"config.yml") else "config/simulation-shape-smoke-v1.yml"
  cfg <- yaml::read_yaml(cfg_path)
  id <- shape_smoke_replication(cfg)
  manifest_hash <- sha256(file.path(path,"manifest.csv"))
  assert(identical(marker$manifest_sha256,manifest_hash) &&
    identical(meta$signature,object_hash(list(config=cfg,inputs=NULL,
      code=meta$code,software=meta$software))) &&
    isTRUE(gate$complete) && identical(gate$geometry_gate,"PASS") &&
    gate$expected_tasks==8L && gate$validated_tasks==8L,
    "Shape support source is incomplete or signature differs")
  record <- read_shard(file.path(path,"base.rds"),meta$signature)
  assert(identical(record$base$seed,task_seed(cfg$seed,96L,id)) &&
    validate_distances(record$distances) && ncol(record$curves$q)==96L,
    "Shape support source data or seed differs")
  tasks <- shape_smoke_tasks(cfg)
  for (k in seq_len(nrow(tasks))) {
    v <- read_shard(file.path(path,"tasks",sprintf("task-%05d.rds",k)),meta$signature)
    assert(!is.null(v) && identical(v$task,tasks[k,,drop=FALSE]) &&
      validate_cv_result(v,96L,7L), "Shape support source task differs")
  }
  assert(length(list.files(file.path(path,"tasks"),"[.]rds$"))==8L,
    "Shape support source task inventory differs")
  geometry <- read.csv(file.path(path,"geometry_summary.csv"))
  assert(identical(gate$geometry_gate,
    shape_smoke_gate(list(geometry_summary=geometry),list())$geometry_gate),
    "Shape support source geometry gate differs")
  list(path=normalizePath(path),manifest_hash=manifest_hash,signature=meta$signature,
    cfg=cfg,tasks=tasks,record=record,geometry=geometry)
}

run_shape_support_replay <- function(source_path, output, resume=FALSE, verify=FALSE,
                                     stop_after_tasks=Inf) {
  source <- read_shape_support_source(source_path)
  cfg <- source$cfg
  cfg$protocol_version <- "gewr-shape-support-replay-v1"
  cfg$kind <- "simulation_shape_support_replay"
  cfg$validation$target_ess_check <- TRUE
  assert(length(stop_after_tasks)==1L && !is.na(stop_after_tasks) &&
    stop_after_tasks>0 && (is.infinite(stop_after_tasks) || stop_after_tasks==floor(stop_after_tasks)),
    "Invalid support replay interruption count")
  assert(!dir.exists(output) || resume || verify, "Support replay exists; refusing overwrite")
  assert(!verify || file.exists(file.path(output,"COMPLETED")), "Support replay is incomplete")
  inputs <- list(source_run=source$path,source_manifest_sha256=source$manifest_hash,
                 source_signature=source$signature)
  tasks <- source$tasks; tasks$grid <- "support"
  task_paths <- file.path(output,"tasks",sprintf("task-%05d.rds",seq_len(nrow(tasks))))
  base <- source$record$base; curves <- source$record$curves; distances <- source$record$distances
  outer <- spatial_blocks(base$coords,cfg$validation$outer_folds)
  methods <- c("OLS","GWR","Elastic","GEWR","GeoL2","GeoSRSF","GeoTV")
  valid <- function(v,k) {
    if (is.null(v) || !identical(v$task,tasks[k,,drop=FALSE]) ||
        !validate_cv_result(v,96L,7L) || !setequal(v$cv$metrics$method,methods) ||
        !identical(v$cv$outer_folds,outer) || !identical(v$seed,base$seed) ||
        nrow(v$cv$bandwidths)!=21L || nrow(v$recovery)!=28L ||
        !setequal(names(v$maps),methods)) return(FALSE)
    p <- v$cv$predictions
    response <- simulation_response(base,tasks$scenario[k],tasks$error[k],source$cfg)
    threshold <- max(cfg$validation$min_ess,
      cfg$validation$ess_per_parameter*ncol(base$X))
    all(p$observed==response$y[p$index]) && all(p$fold==outer[p$index]) &&
      all(v$cv$bandwidths$outer_min_ess+1e-10>=threshold) &&
      all(v$cv$bandwidths$outer_supported_candidates>=1L) &&
      all(vapply(methods,function(m) identical(dim(v$maps[[m]]$fit$coefficients),
        dim(response$beta)),logical(1)))
  }
  read_values <- function(signature) lapply(seq_along(task_paths),function(k)
    read_shard(task_paths[k],signature,function(v) valid(v,k)))
  collect <- function(values) {
    tables <- simulation_diagnostic_tables(values)
    tables$coefficient_recovery <- do.call(rbind,lapply(values,function(v)
      cbind(v$task[rep(1L,nrow(v$recovery)),,drop=FALSE],v$recovery)))
    rownames(tables$coefficient_recovery) <- NULL
    tables
  }
  verify_done <- function() {
    verify_manifest(output)
    meta <- jsonlite::read_json(file.path(output,"run.json"),simplifyVector=TRUE)
    marker <- jsonlite::read_json(file.path(output,"COMPLETED"),simplifyVector=TRUE)
    assert(identical(marker$manifest_sha256,sha256(file.path(output,"manifest.csv"))) &&
      identical(meta$signature,object_hash(list(config=cfg,inputs=inputs,
        code=meta$code,software=meta$software))), "Support replay signature or marker differs")
    values <- read_values(meta$signature)
    assert(all(!vapply(values,is.null,logical(1))) &&
      setequal(basename(task_paths),list.files(file.path(output,"tasks"),"[.]rds$")),
      "Support replay task inventory differs")
    tables <- collect(values)
    for (name in names(tables)) {
      saved <- read.csv(file.path(output,paste0(name,".csv")))
      assert(shape_smoke_table_equal(saved,tables[[name]],name),
        paste("Support replay aggregate differs:",name))
    }
    design <- shape_design_diagnostics(base,distances,curves,outer)
    for (name in names(design)) {
      saved <- read.csv(file.path(output,paste0("design_",name,".csv")))
      assert(shape_smoke_table_equal(saved,design[[name]],name),
        paste("Support replay design diagnostic differs:",name))
    }
    gate <- jsonlite::read_json(file.path(output,"validation.json"),simplifyVector=TRUE)
    expected <- shape_smoke_gate(list(geometry_summary=source$geometry),values)
    assert(identical(jsonlite::toJSON(gate,auto_unbox=TRUE,null="null"),
      jsonlite::toJSON(expected,auto_unbox=TRUE,null="null")), "Support replay gate differs")
    verify_manifest(source$path)
    assert(identical(sha256(file.path(source$path,"manifest.csv")),source$manifest_hash),
      "Shape support source changed")
    cat("Verified support replay of",length(values),"tasks; technical gate:",
      gate$technical_gate,"\n")
    invisible(gate)
  }
  if (verify || file.exists(file.path(output,"COMPLETED"))) {
    if (resume) assert(identical(scientific_signature(cfg,inputs),
      jsonlite::read_json(file.path(output,"run.json"))$signature),
      "Completed support replay signature mismatch")
    return(verify_done())
  }
  run <- new_run(output,cfg,inputs,resume)
  on.exit(close_run(run),add=TRUE)
  tryCatch({
    values <- read_values(run$signature)
    completed <- sum(!vapply(values,is.null,logical(1))); initial <- completed
    recent <- if (completed) basename(task_paths[tail(which(!vapply(values,is.null,logical(1))),1L)]) else NA_character_
    last <- Sys.time()
    heartbeat <- function(force=FALSE) {
      if (force || as.numeric(difftime(Sys.time(),last,units="secs"))>=cfg$runtime$progress_seconds) {
        progress(run,"support_replay",8L,completed,running=as.integer(completed<8L),
          base_completed=initial,recent=recent)
        last <<- Sys.time()
      }
    }
    heartbeat(TRUE)
    for (k in seq_len(nrow(tasks))) {
      if (!is.null(values[[k]])) next
      response <- simulation_response(base,tasks$scenario[k],tasks$error[k],source$cfg)
      cv <- simulation_diagnostic_cv(base,response$y,distances,curves,cfg$validation,heartbeat)
      recovery <- shape_recovery(base,response,distances,curves,cfg$validation,heartbeat)
      value <- c(list(task=tasks[k,,drop=FALSE],seed=base$seed,cv=cv),recovery)
      assert(valid(value,k), "Support replay task content differs")
      save_shard(value,task_paths[k],run$signature)
      values[[k]] <- value; completed <- completed+1L; recent <- basename(task_paths[k])
      heartbeat(TRUE)
      if (completed-initial>=stop_after_tasks)
        stop("Intentional support replay interruption after validated task checkpoint",call.=FALSE)
    }
    tables <- collect(values)
    report_simulation_diagnostic(tables,output)
    report_shape_recovery(values,output)
    design <- shape_design_diagnostics(base,distances,curves,outer)
    for (name in names(design)) {
      write_csv(design[[name]],file.path(output,paste0("design_",name,".csv")))
      write_table_html(design[[name]],file.path(output,paste0("design_",name,".html")),
        paste("Shape design diagnostic:",name,"(descriptive only)"))
    }
    for (name in names(tables)) write_csv(tables[[name]],
      file.path(output,paste0(name,".csv")),replace=TRUE)
    gate <- shape_smoke_gate(list(geometry_summary=source$geometry),values)
    write_json(gate,file.path(output,"validation.json"))
    progress(run,"support_validation",1L,1L,status="COMPLETED",eta_override=0)
    verify_manifest(source$path)
    assert(identical(sha256(file.path(source$path,"manifest.csv")),source$manifest_hash),
      "Shape support source changed")
    write_manifest(output); verify_manifest(output)
    write_json(list(manifest_sha256=sha256(file.path(output,"manifest.csv"))),
      file.path(output,"COMPLETED"))
    verify_done()
  },error=function(e) {
    write_json(list(error=conditionMessage(e),utc=utc_now()),
      tempfile("failure-",tmpdir=output,fileext=".json"))
    path <- file.path(output,"progress.json")
    if (file.exists(path)) {
      p <- jsonlite::read_json(path,simplifyVector=TRUE)
      progress(run,p$stage,p$total,p$completed,failed=as.integer(p$completed<p$total),
        recent=p$most_recent_unit,status="FAILED",eta_override=NA_real_)
    }
    stop(e)
  })
}
