# Conditional pilot orchestration. Estimation is delegated to the existing
# anova_bootstrap_pair(); this module never regenerates functional distances.
calibration_config <- function(cfg) {
  assert(identical(cfg$protocol_version, "gewr-anova-calibration-v1") &&
    cfg$execution_mode %in% c("smoke", "pilot") && cfg$seed == 20260926L &&
    identical(cfg$covariance, "known_simulation") && cfg$alpha == 0.05 &&
    cfg$runtime$workers == 1L && cfg$runtime$progress_seconds >= 1,
    "Invalid calibration protocol")
  smoke <- identical(cfg$execution_mode, "smoke")
  assert(identical(as.numeric(unlist(cfg$source_ids)), if (smoke) 5 else as.numeric(5:8)) &&
    cfg$response_repetitions == if (smoke) 1L else 5L,
    "Calibration source or response replication count differs")
  assert(cfg$bootstrap_draws == if (smoke) 9L else 99L,
    "Calibration bootstrap count differs")
  invisible(TRUE)
}

calibration_is_null <- function(scenario, reference) {
  assert(all(scenario %in% c("geography", "elastic", "joint", "neither")) &&
    all(reference %in% c("GWR", "Elastic")), "Invalid calibration hypothesis")
  scenario == "neither" | scenario == ifelse(reference == "GWR", "geography", "elastic")
}

calibration_stream_id <- function(case, draw) {
  # Reserve the entire approved pilot layout even in smoke mode. Observed
  # responses share a stream across references; plugin/oracle share each draw.
  context <- (((case$source_id - 5L) * 5L + case$response_rep - 1L) * 4L +
    match(case$scenario, c("geography", "elastic", "joint", "neither")) - 1L) * 2L +
    match(case$error, c("independent", "spatial")) - 1L
  as.integer(199L * context + ifelse(draw == 0L, 0L,
    99L * (match(case$reference, c("GWR", "Elastic")) - 1L) + draw) + 1L)
}

calibration_plan <- function(cfg) {
  calibration_config(cfg)
  cases <- expand.grid(source_id = as.integer(unlist(cfg$source_ids)),
    response_rep = seq_len(cfg$response_repetitions),
    scenario = c("geography", "elastic", "joint", "neither"),
    error = c("independent", "spatial"), reference = c("GWR", "Elastic"),
    stringsAsFactors = FALSE)
  cases$null <- calibration_is_null(cases$scenario, cases$reference)
  cases$case_id <- seq_len(nrow(cases))
  cases$observed_stream <- calibration_stream_id(cases, 0L)
  tasks <- do.call(rbind, lapply(seq_len(nrow(cases)), function(k) {
    modes <- c("plugin", if (cases$null[k]) "oracle")
    draws <- expand.grid(mean_mode = modes, draw = seq_len(cfg$bootstrap_draws),
      stringsAsFactors = FALSE)
    draws <- rbind(data.frame(mean_mode = "observed", draw = 0L), draws)
    cbind(case_id = k, draws, rng_stream = calibration_stream_id(cases[k, ], draws$draw))
  }))
  rownames(tasks) <- NULL
  tasks$task_id <- seq_len(nrow(tasks))
  assert(nrow(tasks) == if (cfg$execution_mode == "smoke") 232L else 47840L,
    "Calibration work inventory differs")
  list(cases = cases, tasks = tasks)
}

with_calibration_rng <- function(expr) {
  kind <- RNGkind(); had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) saved <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", saved, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  force(expr)
}

calibration_streams <- function(seed) with_calibration_rng({
  assert(anova_seed_valid(seed), "Invalid calibration seed")
  set.seed(seed)
  state <- get(".Random.seed", envir = .GlobalEnv)
  out <- matrix(0L, 31840L, 7L)
  for (i in seq_len(nrow(out))) {
    state <- parallel::nextRNGStream(state)
    out[i, ] <- state
  }
  assert(!anyDuplicated(as.data.frame(out)), "Duplicate RNG streams")
  colnames(out) <- paste0("state", seq_len(7L))
  out
})

calibration_noise <- function(state, covariance) {
  assert(is.integer(state) && length(state) == 7L && !anyNA(state) && state[1] == 10407L &&
    is.matrix(covariance) && anova_real(covariance) && nrow(covariance) > 0L &&
    nrow(covariance) == ncol(covariance) && isTRUE(isSymmetric(covariance)),
    "Invalid calibration RNG state or covariance")
  root <- tryCatch(chol(covariance), error = function(e)
    stop("Calibration covariance must be positive definite; no repair applied", call. = FALSE))
  with_calibration_rng({
    assign(".Random.seed", state, envir = .GlobalEnv)
    as.numeric(t(root) %*% stats::rnorm(nrow(covariance)))
  })
}

prepare_anova_calibration <- function(cfg) {
  plan <- calibration_plan(cfg)
  sources <- inputs <- list()
  for (id in as.integer(unlist(cfg$source_ids))) {
    entry <- cfg$sources[[as.character(id)]]
    assert(is.list(entry) && identical(sha256(file.path(entry$path, "manifest.csv")),
      entry$manifest_sha256), "Calibration source checksum differs")
    report <- read_shape_smoke_report(entry$path)
    meta <- jsonlite::read_json(file.path(entry$path, "run.json"), simplifyVector = TRUE)
    scfg <- yaml::read_yaml(file.path(entry$path, "config.yml"))
    record <- read_shard(file.path(entry$path, "base.rds"), meta$signature)
    assert(report$replication == id && scfg$seed == cfg$seed &&
      identical(scfg$protocol_version, "gewr-shape-balanced-smoke-v1") &&
      nrow(record$base$X) == 96L && nrow(record$base$monthly) == 36L &&
      isTRUE(scfg$validation$target_ess_check) && validate_distances(record$distances),
      "Invalid frozen calibration design")
    validate_anova_inputs(record$base$X, rep(0, 96), record$distances,
      scfg$validation, record$base$coords)
    sources[[as.character(id)]] <- list(base = record$base, distances = record$distances,
      validation = scfg$validation, config = scfg)
    inputs[[as.character(id)]] <- list(path = normalizePath(entry$path),
      manifest_sha256 = entry$manifest_sha256, signature = meta$signature,
      design_sha256 = object_hash(record))
  }
  v <- lapply(sources, function(s) s$validation)
  assert(all(vapply(v, identical, logical(1), v[[1]])), "Source CV settings differ")
  streams <- calibration_streams(cfg$seed)
  used <- sort(unique(plan$tasks$rng_stream))
  rng <- data.frame(rng_stream = used, streams[used, , drop = FALSE])
  list(cfg = cfg, cases = plan$cases, tasks = plan$tasks, sources = sources,
    streams = streams, rng = rng, inputs = list(sources = inputs,
      task_plan_sha256 = object_hash(plan), rng_sha256 = object_hash(rng)))
}

calibration_contract <- function(cfg) list(version = 1L,
  scope = "conditional_on_saved_designs_and_fitted_functional_distances",
  covariance = "known_simulation", statistic = "RSS_reference_minus_GEWR",
  plugin = "fitted_null_mean_in_all_scenarios",
  oracle = "true_mean_only_in_null_scenarios_no_oracle_power_claim",
  retuning = "both_models_every_response", alpha = cfg$alpha,
  bootstrap_draws = cfg$bootstrap_draws, response_repetitions_per_design = cfg$response_repetitions,
  RNG = "L_Ecuyer_CMRG_Inversion_Rejection_reserved_31840_streams_v1",
  inference_gate = if (cfg$execution_mode == "smoke") "NOT_EVALUATED" else "NOT_VALIDATED",
  scope_of_rejection_rates = "separate_tests_no_joint_or_familywise_claim")

calibration_read_table <- function(path, expected) {
  # All-NA numeric columns in the one-response smoke must remain numeric.
  utils::read.csv(path, colClasses = vapply(expected, function(x) class(x)[1], ""))
}

calibration_rates <- function(tails, cfg) {
  keys <- c("source_id", "scenario", "error", "reference", "null", "mean_mode")
  groups <- split(seq_len(nrow(tails)), interaction(tails[keys], drop = TRUE, lex.order = TRUE))
  by_design <- do.call(rbind, lapply(groups, function(ids) {
    d <- tails[ids, ]; m <- nrow(d); k <- sum(d$reject)
    assert(m == cfg$response_repetitions && !anyDuplicated(d$response_rep),
      "Incomplete or duplicated calibration response repetitions")
    interval <- stats::binom.test(k, m, conf.level = 0.95)$conf.int
    data.frame(d[1, keys], repetitions = m, rejections = k, rejection_rate = k / m,
      MCSE = if (m > 1L) sqrt((k / m) * (1 - k / m) / (m - 1L)) else NA_real_,
      lower_95 = interval[1], upper_95 = interval[2],
      interpretation = if (cfg$execution_mode == "smoke") "technical_only" else
        if (d$null[1]) "preliminary_type_I_rate" else "alternative_rejection_not_validated_power")
  }))
  rownames(by_design) <- NULL
  keys <- setdiff(keys, "source_id")
  groups <- split(seq_len(nrow(by_design)), interaction(by_design[keys], drop = TRUE, lex.order = TRUE))
  pooled <- do.call(rbind, lapply(groups, function(ids) {
    d <- by_design[ids, ]; j <- nrow(d)
    data.frame(d[1, keys], designs = j, repetitions = sum(d$repetitions),
      rejections = sum(d$rejections), mean_rate = mean(d$rejection_rate),
      stratified_MCSE = if (all(is.finite(d$MCSE))) sqrt(sum(d$MCSE^2)) / j else NA_real_,
      MCSE_may_be_zero_from_sparse_counts = any(d$rejections %in% c(0L, cfg$response_repetitions)),
      interpretation = if (cfg$execution_mode == "smoke") "technical_only" else
        "equal_weight_fixed_design_average_not_random_design_inference")
  }))
  rownames(pooled) <- NULL
  list(rates_by_design = by_design, rates_fixed_design_average = pooled)
}

run_anova_calibration <- function(config_path, output, resume = FALSE, verify = FALSE,
                                  stop_after_tasks = Inf, preflight = FALSE) {
  assert(length(stop_after_tasks) == 1L && !is.na(stop_after_tasks) &&
    stop_after_tasks > 0 && (is.infinite(stop_after_tasks) ||
      stop_after_tasks == floor(stop_after_tasks)), "Invalid interruption count")
  cfg <- yaml::read_yaml(config_path)
  p <- prepare_anova_calibration(cfg)
  contract <- calibration_contract(cfg)
  if (cfg$execution_mode == "pilot") {
    proof <- cfg$validated_smoke
    assert(is.character(proof) && length(proof) == 1L &&
      file.exists(file.path(proof, "COMPLETED")), "Validated calibration smoke required before pilot")
    verify_manifest(proof)
    sm <- jsonlite::read_json(file.path(proof, "run.json"), simplifyVector = TRUE)
    sg <- jsonlite::read_json(file.path(proof, "validation.json"), simplifyVector = TRUE)
    marker <- jsonlite::read_json(file.path(proof, "COMPLETED"), simplifyVector = TRUE)
    expected_code <- if (verify && file.exists(file.path(output, "run.json")))
      jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)$code else code_record()
    expected_software <- if (verify && file.exists(file.path(output, "run.json")))
      jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)$software else software_record()
    assert(identical(sm$config$execution_mode, "smoke") &&
      identical(sm$config$protocol_version, cfg$protocol_version) &&
      identical(sm$code, expected_code) && identical(sm$software, expected_software) && isTRUE(sg$complete) &&
      identical(sg$technical_gate, "PASS") && sg$expected_tasks == 232L &&
      identical(marker$manifest_sha256, sha256(file.path(proof, "manifest.csv"))) &&
      identical(sm$config$sources[["5"]], cfg$sources[["5"]]) &&
      identical(sm$signature, object_hash(list(config = sm$config, inputs = sm$inputs,
        code = sm$code, software = sm$software))), "Calibration smoke proof or code version differs")
    p$inputs$validated_smoke_sha256 <- marker$manifest_sha256
  }
  if (preflight) {
    cat("Preflight PASS:", nrow(p$cases), "cases;", nrow(p$tasks),
      "model-pair tasks;", nrow(p$rng), "RNG streams; no fitting\n")
    return(invisible(list(cases = nrow(p$cases), tasks = nrow(p$tasks),
      streams = nrow(p$rng), signature = scientific_signature(cfg, p$inputs))))
  }
  assert(!dir.exists(output) || resume || verify, "Calibration output exists; refusing overwrite")
  complete <- file.exists(file.path(output, "COMPLETED"))
  assert(!verify || complete, "Calibration run is incomplete")
  reading <- verify || complete
  if (reading) {
    assert(!dir.exists(file.path(output, ".lock")), "Calibration run is locked")
    verify_manifest(output)
    meta <- jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)
    marker <- jsonlite::read_json(file.path(output, "COMPLETED"), simplifyVector = TRUE)
    assert(identical(marker$manifest_sha256, sha256(file.path(output, "manifest.csv"))) &&
      identical(cfg, yaml::read_yaml(file.path(output, "config.yml"))) &&
      identical(meta$signature, object_hash(list(config = cfg, inputs = p$inputs,
        code = meta$code, software = meta$software))), "Calibration signature or marker differs")
    if (resume) assert(identical(meta$signature, scientific_signature(cfg, p$inputs)),
      "Calibration resume signature mismatch")
    signature <- meta$signature
  } else {
    run <- new_run(output, cfg, p$inputs, resume)
    on.exit(close_run(run), add = TRUE)
    signature <- run$signature
  }
  same_json <- function(a, b) identical(jsonlite::toJSON(a, auto_unbox = TRUE),
                                       jsonlite::toJSON(b, auto_unbox = TRUE))
  static <- list(case_plan = p$cases, task_plan = p$tasks, rng_streams = p$rng)
  for (name in names(static)) {
    path <- file.path(output, paste0(name, ".csv"))
    if (!reading && !file.exists(path)) write_csv(static[[name]], path)
    assert(file.exists(path) && shape_smoke_table_equal(
      calibration_read_table(path, static[[name]]), static[[name]], name),
      paste("Calibration plan differs:", name))
  }
  path <- file.path(output, "inference_contract.json")
  if (!reading && !file.exists(path)) write_json(contract, path)
  assert(file.exists(path) && same_json(contract, jsonlite::read_json(path, simplifyVector = TRUE)),
    "Calibration inference contract differs")
  path <- file.path(output, "config.yml")
  if (!reading && !file.exists(path)) atomic_write(path, function(f) yaml::write_yaml(cfg, f))
  assert(identical(cfg, yaml::read_yaml(path)), "Calibration saved config differs")
  paths <- file.path(output, "tasks", sprintf("task-%05d.rds", p$tasks$task_id))
  existing <- list.files(file.path(output, "tasks"), "[.]rds$")
  assert(all(existing %in% basename(paths)), "Unexpected calibration task shard")
  completed <- reused <- 0L; recent <- NA_character_; last <- Sys.time()
  stage <- "calibration_pairs"
  heartbeat <- function(force = FALSE) {
    if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= cfg$runtime$progress_seconds) {
      if (reading) cat("Verify calibration:", completed, "/", nrow(p$tasks), "validated\n")
      else progress(run, "calibration_pairs", nrow(p$tasks), completed,
        running = as.integer(completed < nrow(p$tasks)), base_completed = reused, recent = recent)
      flush(stdout()); last <<- Sys.time()
    }
  }
  # At most one case's fits are resident; only compact rows survive each case.
  walk <- function() {
    all_draws <- all_tails <- all_diagnostics <- vector("list", nrow(p$cases))
    heartbeat(TRUE)
    for (k in seq_len(nrow(p$cases))) {
      case <- p$cases[k, ]; src <- p$sources[[as.character(case$source_id)]]
      base <- src$base; d <- src$distances
      mu <- rowSums(base$X * simulation_response(base, case$scenario, case$error, src$config)$beta)
      Sigma <- anova_bootstrap_covariance(base, src$config$simulation, case$error)
      observed_y <- mu + calibration_noise(p$streams[case$observed_stream, ], Sigma)
      observed <- NULL
      ids <- which(p$tasks$case_id == k)
      statistics <- numeric(length(ids)); diagnostic <- vector("list", length(ids))
      for (j in seq_along(ids)) {
        i <- ids[j]; task <- p$tasks[i, , drop = FALSE]
        if (task$mean_mode == "observed") y <- observed_y else {
          assert(!is.null(observed), "Missing observed calibration fit")
          assert(task$mean_mode != "oracle" || case$null, "Oracle requested under alternative")
          center <- if (task$mean_mode == "oracle") mu else
            observed$pair$fits[[case$reference]]$diagnostics$fit$prediction
          y <- as.numeric(center + calibration_noise(p$streams[task$rng_stream, ], Sigma))
        }
        valid <- function(v) {
          assert(identical(v$task, task) && identical(v$y, y),
            "Calibration task or response differs")
          validate_anova_bootstrap_pair(v$pair, base$X, y, d, base$coords,
            src$validation, case$reference)
        }
        value <- read_shard(paths[i], signature, valid)
        if (is.null(value)) {
          assert(!reading, "Missing calibration task")
          value <- list(task = task, y = y, pair = anova_bootstrap_pair(base$X, y, d,
            base$coords, src$validation, case$reference, heartbeat))
          assert(valid(value), "Invalid calibration result")
          save_shard(value, paths[i], signature)
        } else reused <<- reused + 1L
        if (task$mean_mode == "observed") observed <- value
        statistics[j] <- value$pair$statistic
        diagnostic[[j]] <- do.call(rbind, lapply(names(value$pair$fits), function(method) {
          f <- value$pair$fits[[method]]; h <- f$tuning; z <- f$diagnostics
          data.frame(task_id = i, case_id = k, method = method, hg = h$hg, he = h$he,
            inner_MSE = h$score, RSS = z$RSS, residual_df = z$residual_df,
            min_ESS = min(z$fit$ess), max_condition = max(z$fit$condition),
            cv_candidates = nrow(h$surface), invalid_cv_candidates = sum(!is.finite(h$surface$MSE)))
        }))
        completed <<- completed + 1L; recent <<- basename(paths[i])
        heartbeat()
        if (!reading && completed - reused >= stop_after_tasks)
          stop("Intentional ANOVA interruption after validated task checkpoint", call. = FALSE)
      }
      t <- p$tasks[ids, ]; all_draws[[k]] <- cbind(t, RSS_reduction = statistics)
      all_diagnostics[[k]] <- do.call(rbind, diagnostic)
      all_tails[[k]] <- do.call(rbind, lapply(c("plugin", if (case$null) "oracle"), function(mode) {
        simulated <- statistics[t$mean_mode == mode]
        assert(length(simulated) == cfg$bootstrap_draws, "Incomplete calibration draws")
        tail_count <- sum(simulated >= statistics[1])
        pv <- anova_bootstrap_tail(statistics[1], simulated)
        data.frame(case, mean_mode = mode, B = length(simulated), observed_RSS_reduction = statistics[1],
          tail_count = tail_count, p_diagnostic = pv, reject = pv <= cfg$alpha,
          p_resolution = 1 / (length(simulated) + 1))
      }))
      heartbeat()
    }
    tails <- do.call(rbind, all_tails)
    tables <- c(list(draw_statistics = do.call(rbind, all_draws), tails = tails,
      local_diagnostics = do.call(rbind, all_diagnostics)), calibration_rates(tails, cfg))
    lapply(tables, function(d) { rownames(d) <- NULL; d })
  }
  gate <- list(complete = TRUE, technical_gate = "PASS", inference_gate = contract$inference_gate,
    expected_tasks = nrow(p$tasks), expected_cases = nrow(p$cases),
    expected_model_diagnostics = 2L * nrow(p$tasks), failures = 0L,
    expected_tail_rows = 24L * length(cfg$source_ids) * cfg$response_repetitions)
  tryCatch({
    tables <- walk()
    assert(completed == nrow(p$tasks) && nrow(tables$tails) == gate$expected_tail_rows &&
      nrow(tables$local_diagnostics) == gate$expected_model_diagnostics,
      "Calibration output dimensions differ")
    heartbeat(TRUE)
    stage <- "calibration_aggregation"
    if (!reading) progress(run, stage, 1L, 0L, running = 1L)
    for (name in names(tables)) {
      path <- file.path(output, paste0(name, ".csv"))
      if (!reading) write_csv(tables[[name]], path, replace = TRUE)
      assert(shape_smoke_table_equal(calibration_read_table(path, tables[[name]]), tables[[name]], name),
        paste("Calibration aggregate differs:", name))
    }
    if (reading) assert(same_json(gate, jsonlite::read_json(file.path(output, "validation.json"),
      simplifyVector = TRUE)), "Calibration gate differs") else {
      write_table_html(tables$rates_by_design, file.path(output, "rates_by_design.html"),
        "Conditional pilot rates: known covariance; no validated significance or power claim")
      write_json(gate, file.path(output, "validation.json"), replace = TRUE)
      for (entry in cfg$sources[as.character(unlist(cfg$source_ids))]) {
        verify_manifest(entry$path)
        assert(identical(sha256(file.path(entry$path, "manifest.csv")), entry$manifest_sha256),
          "Calibration source changed")
      }
      progress(run, "calibration_aggregation", 1L, 1L, status = "COMPLETED", eta_override = 0)
      write_manifest(output); verify_manifest(output)
      write_json(list(manifest_sha256 = sha256(file.path(output, "manifest.csv"))),
        file.path(output, "COMPLETED"))
    }
    cat("Verified", completed, "calibration tasks; technical gate: PASS; inference:", gate$inference_gate, "\n")
    invisible(gate)
  }, error = function(e) {
    if (!reading) {
      write_json(list(error = conditionMessage(e), utc = utc_now(), stage = stage, recent = recent),
        tempfile("failure-", tmpdir = output, fileext = ".json"))
      if (stage == "calibration_pairs") progress(run, stage, nrow(p$tasks), completed,
        failed = as.integer(completed < nrow(p$tasks)), recent = recent, status = "FAILED", eta_override = NA_real_)
      else progress(run, stage, 1L, 0L, failed = 1L, status = "FAILED", eta_override = NA_real_)
    }
    stop(e)
  })
}
