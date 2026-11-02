# Portable, null-only orchestration. All estimators and diagnostic rules are v1.
null_v2_config <- function(cfg) {
  smoke <- identical(cfg$execution_mode, "smoke")
  assert(identical(cfg$protocol_version, "gewr-anova-null-v2") &&
    cfg$execution_mode %in% c("smoke", "pilot") && cfg$seed == 20260926L &&
    identical(cfg$covariance, "known_simulation") && cfg$alpha == .05 &&
    identical(as.integer(unlist(cfg$source_ids)), if (smoke) 5L else 5:8) &&
    cfg$response_repetitions == if (smoke) 1L else 25L,
    "Invalid null v2 design")
  assert(cfg$bootstrap_draws == if (smoke) 9L else 99L,
    "Invalid null v2 bootstrap count")
  assert(cfg$runtime$progress_seconds >= 1 && cfg$runtime$workers >= 1 &&
    cfg$runtime$workers <= 56 && cfg$runtime$workers == floor(cfg$runtime$workers),
    "Invalid null v2 runtime")
  invisible(TRUE)
}

null_v2_stream_id <- function(case, draw) {
  # New disjoint reservation after all 31,840 v1 streams. Always reserve 25
  # repeats, four scenarios and 99 draws/reference, including in technical smoke.
  context <- (((case$source_id - 5L) * 25L + case$response_rep - 1L) * 4L +
    match(case$scenario, c("geography", "elastic", "joint", "neither")) - 1L) * 2L +
    match(case$error, c("independent", "spatial")) - 1L
  as.integer(31840L + 199L * context + ifelse(draw == 0L, 0L,
    99L * (match(case$reference, c("GWR", "Elastic")) - 1L) + draw) + 1L)
}

null_v2_plan <- function(cfg) {
  null_v2_config(cfg)
  cases <- expand.grid(source_id = as.integer(unlist(cfg$source_ids)),
    response_rep = seq_len(cfg$response_repetitions),
    scenario = c("geography", "elastic", "neither"),
    error = c("independent", "spatial"), reference = c("GWR", "Elastic"),
    stringsAsFactors = FALSE)
  cases <- cases[calibration_is_null(cases$scenario, cases$reference), ]
  rownames(cases) <- NULL
  cases$null <- TRUE; cases$case_id <- seq_len(nrow(cases))
  cases$observed_stream <- null_v2_stream_id(cases, 0L)
  tasks <- do.call(rbind, lapply(seq_len(nrow(cases)), function(k) {
    draws <- expand.grid(mean_mode = c("plugin", "oracle"), draw = seq_len(cfg$bootstrap_draws),
      stringsAsFactors = FALSE)
    draws <- rbind(data.frame(mean_mode = "observed", draw = 0L), draws)
    cbind(case_id = k, draws, rng_stream = null_v2_stream_id(cases[k, ], draws$draw))
  }))
  rownames(tasks) <- NULL; tasks$task_id <- seq_len(nrow(tasks))
  assert(nrow(tasks) == if (cfg$execution_mode == "smoke") 152L else 159200L,
    "Null v2 inventory differs")
  list(cases = cases, tasks = tasks)
}

null_v2_streams <- function(seed) with_calibration_rng({
  assert(seed == 20260926L, "Null v2 seed differs")
  set.seed(seed); state <- .Random.seed
  out <- matrix(0L, 191040L, 7L)
  for (i in seq_len(nrow(out))) {
    state <- parallel::nextRNGStream(state); out[i, ] <- state
  }
  colnames(out) <- paste0("state", 1:7)
  out
})

null_v2_hash <- function(x) {
  canonical <- function(v) {
    if (is.list(v)) {
      if (!is.null(names(v))) v <- v[order(names(v), method = "radix")]
      v <- lapply(v, canonical)
    }
    v
  }
  digest::digest(jsonlite::toJSON(canonical(x), auto_unbox = TRUE, digits = 17,
    null = "null", na = "null"), algo = "sha256", serialize = FALSE)
}

null_v2_code <- function() {
  extra <- sort(c(list.files("truba", "[.]slurm$", full.names = TRUE),
    list.files("tests/testthat", "^test-anova.*[.]R$", full.names = TRUE)), method = "radix")
  c(code_record(), setNames(lapply(extra, sha256), extra))
}

null_v2_identity <- function(cfg) {
  null_v2_config(cfg)
  list(protocol = cfg$protocol_version, seed = cfg$seed, execution_mode = cfg$execution_mode,
    source_ids = unlist(cfg$source_ids), response_repetitions = cfg$response_repetitions,
    bootstrap_draws = cfg$bootstrap_draws, covariance = cfg$covariance, alpha = cfg$alpha,
    input_sha256 = cfg$input_sha256, code = null_v2_code(),
    RNG = "L_Ecuyer_CMRG_Inversion_Rejection_streams_31841_to_191040")
}

null_v2_inputs <- function(cfg) {
  assert(file.exists(cfg$input) && identical(sha256(cfg$input), cfg$input_sha256),
    "Null v2 input checksum differs")
  inputs <- readRDS(cfg$input)
  assert(identical(inputs$schema, "gewr-fixed-design-transfer-v2") &&
    identical(names(inputs$sources), as.character(5:8)), "Invalid portable designs")
  for (s in inputs$sources) {
    assert(nrow(s$base$X) == 96L && nrow(s$base$monthly) == 36L &&
      isTRUE(s$validation$target_ess_check), "Portable design dimensions differ")
    validate_anova_inputs(s$base$X, rep(0, 96), s$distances, s$validation, s$base$coords)
  }
  invisible(inputs)
}

null_v2_release <- function(cfg) {
  receipt <- jsonlite::read_json(cfg$release_receipt, simplifyVector = FALSE)
  required <- c("unit", "serial_parallel_pairs", "serial_parallel_tables", "interruption_resume",
    "immutable_checkpoint", "wrong_signature_rejected", "overwrite_rejected", "incomplete_rejected",
    "input_checksum_rejected", "completed_resume_immutable", "independent_replay", "progress", "portable_identity")
  assert(isTRUE(receipt$accepted) && identical(receipt$protocol, cfg$protocol_version) &&
    identical(receipt$input_sha256, cfg$input_sha256) &&
    identical(receipt$code_sha256, null_v2_hash(null_v2_code())) &&
    setequal(names(receipt$checks), required) && all(unlist(receipt$checks)),
    "Local acceptance receipt differs or failed")
  invisible(receipt)
}

null_v2_slurm_terminal <- function(active, accounting) {
  terminal <- c("COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED")
  length(active) == 0L && length(accounting) == 1L && accounting %in% terminal
}

recover_null_v2_lock <- function(path) {
  lock <- file.path(path,".lock")
  if (!dir.exists(lock)) return(invisible(NULL))
  owner <- jsonlite::read_json(file.path(lock,"owner.json"),simplifyVector=TRUE)
  job <- owner$slurm_job_id
  if (is.null(job) || identical(job,"local")) return(recover_lock(path))
  assert(length(job)==1L && grepl("^[0-9]+$",job), "Invalid lock SLURM job id")
  query <- function(cmd,args) {
    assert(nzchar(Sys.which(cmd)),paste("Missing scheduler command:",cmd))
    result <- system2(cmd,args,stdout=TRUE,stderr=TRUE)
    assert(is.null(attr(result,"status")),paste("Scheduler query failed:",cmd))
    trimws(result[nzchar(trimws(result))])
  }
  active <- query("squeue",c("--noheader",paste0("--jobs=",job),"--format=%T"))
  accounting <- query("sacct",c("--noheader","--parsable2",paste0("--jobs=",job),"--format=JobIDRaw,State%40"))
  fields <- strsplit(accounting,"|",fixed=TRUE)
  exact <- Filter(function(x) length(x)>=2 && identical(x[1],job),fields)
  states <- vapply(exact,function(x) strsplit(x[2]," ",fixed=TRUE)[[1]][1],"")
  assert(null_v2_slurm_terminal(active,states),
    "Old SLURM job is active or terminal state cannot be proved; lock retained")
  archive <- file.path(path,paste0("recovered-lock-",format(Sys.time(),"%Y%m%dT%H%M%S"),".json"))
  write_json(list(owner=owner,checked_utc=utc_now(),active=active,accounting=accounting),archive)
  unlink(lock,recursive=TRUE)
}

null_v2_case <- function(case, tasks, src, streams, cfg, output, signature,
                         verify = FALSE, stop_after_tasks = Inf, attempt = "", notify = function() NULL) {
  path <- file.path(output, "cases", sprintf("case-%04d", case$case_id))
  if (!verify) dir.create(file.path(path, "tasks"), recursive = TRUE, showWarnings = FALSE)
  expected <- sprintf("task-%06d.rds", tasks$task_id)
  assert(all(list.files(file.path(path, "tasks"), "[.]rds$") %in% expected),
    "Unexpected null v2 task file")
  base <- src$base; d <- src$distances
  mu <- rowSums(base$X * simulation_response(base, case$scenario, case$error, src$config)$beta)
  Sigma <- anova_bootstrap_covariance(base, src$config$simulation, case$error)
  observed_y <- mu + calibration_noise(streams[case$observed_stream, ], Sigma)
  observed <- NULL; completed <- reused <- 0L; fresh_seconds <- 0
  start <- last <- Sys.time(); recent <- NA_character_
  emit <- function(status = "RUNNING", force = FALSE) {
    if (!verify && (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= 5)) {
      write_json(list(case_id = case$case_id, attempt = attempt, completed = completed, reused = reused,
        fresh = completed - reused, fresh_seconds = fresh_seconds, status = status,
        elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs")),
        heartbeat_utc = utc_now(), recent = recent), file.path(path, "state.json"), replace = TRUE)
      last <<- Sys.time()
      notify()
    }
  }
  diagnostic <- vector("list", nrow(tasks)); statistics <- numeric(nrow(tasks))
  tryCatch({
    emit(force = TRUE)
    for (j in seq_len(nrow(tasks))) {
      task <- tasks[j, , drop = FALSE]
      y <- if (task$mean_mode == "observed") observed_y else {
        assert(!is.null(observed), "Missing observed null v2 pair")
        center <- if (task$mean_mode == "oracle") mu else
          observed$pair$fits[[case$reference]]$diagnostics$fit$prediction
        as.numeric(center + calibration_noise(streams[task$rng_stream, ], Sigma))
      }
      valid <- function(v) {
        assert(identical(v$task, task) && identical(v$y, y), "Null v2 task or response differs")
        validate_anova_bootstrap_pair(v$pair, base$X, y, d, base$coords, src$validation, case$reference)
      }
      target <- file.path(path, "tasks", expected[j])
      value <- read_shard(target, signature, valid)
      if (is.null(value)) {
        assert(!verify, "Missing null v2 task")
        begun <- Sys.time()
        value <- list(task = task, y = y, pair = anova_bootstrap_pair(base$X, y, d,
          base$coords, src$validation, case$reference, function() emit()))
        assert(valid(value), "Invalid null v2 result")
        save_shard(value, target, signature)
        fresh_seconds <- fresh_seconds + as.numeric(difftime(Sys.time(), begun, units = "secs"))
      } else reused <- reused + 1L
      if (task$mean_mode == "observed") observed <- value
      statistics[j] <- value$pair$statistic
      diagnostic[[j]] <- do.call(rbind, lapply(names(value$pair$fits), function(method) {
        f <- value$pair$fits[[method]]; h <- f$tuning; z <- f$diagnostics
        data.frame(task_id = task$task_id, case_id = case$case_id, method = method,
          hg = h$hg, he = h$he, inner_MSE = h$score, RSS = z$RSS,
          residual_df = z$residual_df, min_ESS = min(z$fit$ess),
          max_condition = max(z$fit$condition), cv_candidates = nrow(h$surface),
          invalid_cv_candidates = sum(!is.finite(h$surface$MSE)))
      }))
      completed <- completed + 1L; recent <- expected[j]; emit()
      if (completed - reused >= stop_after_tasks)
        stop("Intentional null v2 interruption after validated task checkpoint", call. = FALSE)
    }
    tails <- do.call(rbind, lapply(c("plugin", "oracle"), function(mode) {
      simulated <- statistics[tasks$mean_mode == mode]
      pv <- anova_bootstrap_tail(statistics[1], simulated)
      data.frame(case, mean_mode = mode, B = length(simulated),
        observed_RSS_reduction = statistics[1], tail_count = sum(simulated >= statistics[1]),
        p_diagnostic = pv, reject = pv <= cfg$alpha, p_resolution = 1 / (length(simulated) + 1))
    }))
    result <- list(draw_statistics = cbind(tasks, RSS_reduction = statistics),
      local_diagnostics = do.call(rbind, diagnostic), tails = tails)
    target <- file.path(path, "summary.rds")
    if (file.exists(target)) assert(identical(read_shard(target, signature), result),
      "Null v2 case summary differs") else {
      assert(!verify, "Missing null v2 case summary"); save_shard(result, target, signature)
    }
    emit("COMPLETED", TRUE)
    list(ok = TRUE, case_id = case$case_id, result = result)
  }, error = function(e) {
    emit("FAILED", TRUE)
    if (!verify) write_json(list(case_id = case$case_id, error = conditionMessage(e), utc = utc_now()),
      tempfile("failure-", tmpdir = path, fileext = ".json"))
    list(ok = FALSE, case_id = case$case_id, error = conditionMessage(e))
  })
}

null_v2_progress <- function(output, states, total, active, failed, started, stage = "calibration_pairs",
                             status = "RUNNING", verify = FALSE, final = FALSE) {
  get_sum <- function(key) sum(vapply(states, function(s) as.numeric(s[[key]]), 0))
  done <- get_sum("completed"); reused <- get_sum("reused"); fresh <- get_sum("fresh")
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  rate <- if (elapsed > 0 && fresh >= 2) fresh / elapsed else NA_real_
  remaining <- if (is.finite(rate)) (total - done) / rate else NA_real_
  # On verification, throughput counts newly revalidated units in this invocation.
  if (verify && done >= 2 && elapsed > 0) {
    rate <- done / elapsed; remaining <- (total - done) / rate
  }
  if (final) remaining <- 0
  end <- suppressWarnings(as.numeric(Sys.getenv("SLURM_JOB_END_TIME", "")))
  snapshot <- list(run_id = basename(output), slurm_job_id = Sys.getenv("SLURM_JOB_ID", "local"),
    stage = stage, work_unit = "validated model pair", status = status, total = total,
    completed = done, reused = reused, running = active, failed = failed,
    pending = max(0, total - done - active - failed), percent_completed = 100 * done / total,
    elapsed_seconds = elapsed, throughput_units_per_second = rate,
    eta_seconds = remaining, eta_utc = if (is.finite(remaining))
      format(Sys.time() + remaining, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC") else "estimating",
    eta_scope = "current pair stage; aggregation and final manifest validation excluded",
    throughput_scope = if (verify) "revalidated tasks in this invocation" else
      "newly fitted tasks in this invocation; reused tasks excluded",
    slurm_walltime_remaining_seconds = if (is.finite(end)) max(0, end - as.numeric(Sys.time())) else NA_real_,
    heartbeat_utc = utc_now(), most_recent_unit = if (length(states))
      states[[which.max(vapply(states, function(s) s$sequence, 0))]]$recent else NA_character_)
  if (!verify) {
    write_json(snapshot, file.path(output, "progress.json"), replace = TRUE)
    row <- as.data.frame(snapshot, stringsAsFactors = FALSE)
    history <- file.path(output, "progress.tsv")
    utils::write.table(row, history, sep = "\t", row.names = FALSE,
      col.names = !file.exists(history), append = file.exists(history), quote = FALSE, na = "unknown")
  }
  cat(sprintf("[%s] %s %d/%d (%.1f%%), running=%d failed=%d ETA=%s\n",
    utc_now(), stage, done, total, snapshot$percent_completed, active, failed, snapshot$eta_utc))
  flush(stdout()); invisible(snapshot)
}

run_anova_null_v2 <- function(config_path, output = NULL, resume = FALSE, verify = FALSE,
                              preflight = FALSE, workers = NULL, stop_after_tasks = Inf) {
  cfg <- yaml::read_yaml(config_path); plan <- null_v2_plan(cfg)
  input <- null_v2_inputs(cfg); identity <- null_v2_identity(cfg); signature <- null_v2_hash(identity)
  if (cfg$execution_mode == "pilot") null_v2_release(cfg)
  if (preflight) {
    cat("Null v2 preflight PASS:", nrow(plan$cases), "cases;", nrow(plan$tasks), "pairs; no fitting\n")
    return(invisible(list(technical_gate = "PASS", scientific_signature = signature)))
  }
  workers <- if (is.null(workers)) cfg$runtime$workers else workers
  assert(length(workers) == 1L && is.finite(workers) && workers == floor(workers) &&
    workers >= 1 && workers <= 56 && .Platform$OS.type == "unix", "Invalid worker count or OS")
  assert(length(stop_after_tasks) == 1 && !is.na(stop_after_tasks) && stop_after_tasks > 0 &&
    (is.infinite(stop_after_tasks) || (cfg$execution_mode == "smoke" && workers == 1)),
    "Interruption probe is serial smoke only")
  assert(!is.null(output) && (!dir.exists(output) || resume || verify), "Output exists; refusing overwrite")
  complete <- file.exists(file.path(output, "COMPLETED"))
  assert(!verify || complete, "Null v2 run is incomplete")
  reading <- verify || complete
  environment <- software_record()
  assert(all(unlist(environment$thread_environment) == "1"), "Set all BLAS/OpenMP thread variables to 1")
  if (dir.exists(output)) {
    meta <- jsonlite::read_json(file.path(output, "run.json"), simplifyVector = FALSE)
    assert(identical(meta$signature, signature), "Null v2 scientific signature mismatch")
    if (resume && !reading) assert(identical(meta$environment_sha256, null_v2_hash(environment)),
      "Null v2 resume environment mismatch")
  } else {
    dir.create(output, recursive = TRUE)
    write_json(list(signature = signature, identity = identity, environment = environment,
      environment_sha256 = null_v2_hash(environment), created_utc = utc_now()), file.path(output, "run.json"))
    atomic_write(file.path(output, "config.yml"), function(p) yaml::write_yaml(cfg, p))
    capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
  }
  if (reading) {
    assert(!dir.exists(file.path(output, ".lock")), "Null v2 run is locked")
    verify_manifest(output)
    marker <- jsonlite::read_json(file.path(output, "COMPLETED"))
    assert(identical(marker$manifest_sha256, sha256(file.path(output, "manifest.csv"))), "Marker differs")
  } else {
    lock <- file.path(output, ".lock")
    assert(dir.create(lock, showWarnings = FALSE), "Null v2 run is locked")
    write_json(list(pid = Sys.getpid(), host = Sys.info()[["nodename"]], utc = utc_now(),
      slurm_job_id = Sys.getenv("SLURM_JOB_ID","local")), file.path(lock, "owner.json"))
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  }
  streams <- null_v2_streams(cfg$seed)
  used <- sort(unique(plan$tasks$rng_stream))
  static <- c(plan, list(rng_streams = data.frame(rng_stream = used, streams[used, , drop = FALSE])))
  for (name in names(static)) {
    target <- file.path(output, paste0(name, ".csv"))
    if (!file.exists(target)) { assert(!reading, "Missing static table"); write_csv(static[[name]], target) }
    assert(shape_smoke_table_equal(calibration_read_table(target, static[[name]]), static[[name]], name),
      "Static null v2 table differs")
  }
  cases <- plan$cases; results <- vector("list", nrow(cases)); states <- list()
  active <- list(); next_case <- 1L; failed <- 0L; sequence <- 0L; serial_running <- 0L
  started <- last <- Sys.time()
  run_finished <- FALSE
  attempt <- paste(Sys.getpid(), format(started, "%Y%m%d%H%M%OS6"), sep = "-")
  emit <- function(force = FALSE) {
    if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= cfg$runtime$progress_seconds) {
      null_v2_progress(output, states, nrow(plan$tasks), length(active) + serial_running, failed, started,
        status = if (failed) "FAILED" else "RUNNING", verify = reading)
      last <<- Sys.time()
    }
  }
  refresh <- function(k) {
    key <- as.character(k)
    path <- file.path(output, "cases", sprintf("case-%04d", k), "state.json")
    if (!reading && file.exists(path)) {
      state <- jsonlite::read_json(path)
      if (identical(state$attempt, attempt)) {
        if (is.null(states[[key]]) || !identical(state$recent, states[[key]]$recent)) sequence <<- sequence + 1L
        state$sequence <- sequence; states[[key]] <<- state
      }
    }
    emit()
  }
  execute <- function(k) tryCatch(null_v2_case(cases[k, ], plan$tasks[plan$tasks$case_id == k, , drop = FALSE],
    input$sources[[as.character(cases$source_id[k])]], streams, cfg, output, signature,
    verify = reading, stop_after_tasks = stop_after_tasks, attempt = attempt,
    notify = if (workers == 1L) function() refresh(k) else function() NULL),
    error = function(e) list(ok=FALSE,case_id=k,error=conditionMessage(e)))
  accept <- function(value, k) {
    assert(is.list(value) && !inherits(value, "try-error") && !is.null(value$ok), "Worker process failed")
    sequence <<- sequence + 1L
    if (reading) states[[as.character(k)]] <<- list(completed = if (isTRUE(value$ok)) sum(plan$tasks$case_id == k) else 0,
      reused = 0, fresh = 0, sequence = sequence, recent = paste0("case-", k)) else {
      state_path <- file.path(output, "cases", sprintf("case-%04d", k), "state.json")
      state <- if (file.exists(state_path)) jsonlite::read_json(state_path) else
        list(completed=0,reused=0,fresh=0,recent=paste0("case-",k))
      state$sequence <- sequence; states[[as.character(k)]] <<- state
    }
    if (!isTRUE(value$ok)) {
      if (!reading) write_json(list(error=value$error,case_id=k,utc=utc_now()),
        tempfile("failure-",tmpdir=output,fileext=".json"))
      failed <<- failed + 1L; emit(TRUE); stop(value$error, call. = FALSE)
    }
    results[[k]] <<- value$result; emit()
  }
  # Parent owns global progress; each worker owns one case and its atomic shards.
  on.exit({
    if (!reading && !run_finished) try(null_v2_progress(output, states, nrow(plan$tasks),
      0, max(1L,failed), started, status="FAILED"),silent=TRUE)
  },add=TRUE,after=FALSE)
  on.exit({
    if (length(active)) {
      for (job in active) try(tools::pskill(job$pid), silent = TRUE)
      try(parallel::mccollect(active), silent = TRUE)
    }
  }, add = TRUE, after = FALSE)
  emit(TRUE)
  if (workers == 1L) for (k in seq_len(nrow(cases))) {
    serial_running <- 1L; value <- execute(k); serial_running <- 0L; accept(value, k)
  } else {
    while (next_case <= nrow(cases) || length(active)) {
      while (next_case <= nrow(cases) && length(active) < workers) {
        k <- next_case; active[[as.character(k)]] <- parallel::mcparallel(execute(k), mc.set.seed = FALSE)
        next_case <- next_case + 1L
      }
      finished <- parallel::mccollect(active, wait = FALSE)
      if (length(finished)) for (pid in names(finished)) {
        key <- names(active)[vapply(active, function(j) as.character(j$pid) == pid, logical(1))]
        assert(length(key) == 1, "Unknown worker PID")
        active[[key]] <- NULL; accept(finished[[pid]], as.integer(key))
      }
      if (!reading) for (key in names(active)) refresh(as.integer(key))
      emit(); if (length(active)) Sys.sleep(.2)
    }
  }
  tables <- lapply(names(results[[1]]), function(name) {
    d <- do.call(rbind, lapply(results, `[[`, name)); rownames(d) <- NULL; d
  }); names(tables) <- names(results[[1]])
  tables <- c(tables, calibration_rates(tables$tails, cfg))
  gate <- list(complete = TRUE, technical_gate = "PASS", inference_gate = "NOT_VALIDATED",
    expected_tasks = nrow(plan$tasks), expected_cases = nrow(cases),
    expected_model_diagnostics = 2L * nrow(plan$tasks), expected_tail_rows = 2L * nrow(cases), failures = 0L)
  assert(nrow(tables$local_diagnostics) == gate$expected_model_diagnostics &&
    nrow(tables$tails) == gate$expected_tail_rows, "Null v2 dimensions differ")
  null_v2_progress(output, states, nrow(plan$tasks), 0, 0, started,
    stage = "aggregation_and_validation", verify = reading)
  for (name in names(tables)) {
    target <- file.path(output, paste0(name, ".csv"))
    if (!reading) write_csv(tables[[name]], target, replace = TRUE)
    assert(shape_smoke_table_equal(calibration_read_table(target, tables[[name]]), tables[[name]], name),
      paste("Null v2 aggregate differs:", name))
  }
  if (reading) assert(identical(null_v2_hash(gate), null_v2_hash(jsonlite::read_json(
    file.path(output, "validation.json")))), "Null v2 gate differs") else {
    write_json(gate, file.path(output, "validation.json"), replace = TRUE)
    write_table_html(tables$rates_by_design, file.path(output, "rates_by_design.html"),
      "Conditional null calibration; test validity not established")
    html <- file.path(output,"rates_by_design.html")
    writeLines(sub("Smoke results are descriptive only; no inferential claims.",
      "Conditional null calibration; no validated test-size claim.",
      readLines(html,warn=FALSE),fixed=TRUE),html)
    null_v2_progress(output, states, nrow(plan$tasks), 0, 0, started,
      stage = "aggregation_and_validation", status = "COMPLETED", final = TRUE)
    write_manifest(output); verify_manifest(output)
    write_json(list(manifest_sha256 = sha256(file.path(output, "manifest.csv"))), file.path(output, "COMPLETED"))
  }
  run_finished <- TRUE
  cat("Verified", nrow(plan$tasks), "null v2 tasks; technical gate: PASS; inference: NOT_VALIDATED\n")
  invisible(gate)
}
