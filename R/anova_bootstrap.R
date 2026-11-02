# Internal simulation-only calibration prototype. No asymptotic F law is used.
anova_bootstrap_pair <- function(X, y, distances, coords, validation, reference,
                                 heartbeat = function() NULL) {
  validate_anova_inputs(X, y, distances, validation, coords)
  assert(length(reference) == 1L && reference %in% c("GWR", "Elastic"),
    "Unknown ANOVA reference")
  ids <- seq_len(nrow(X))
  fits <- setNames(lapply(c(reference, "GEWR"), function(method) {
    h <- tune_bandwidth(X, y, distances$geo, distances$elastic, coords,
                        ids, method, validation, heartbeat)
    assert(isTRUE(h$valid), "ANOVA bootstrap has no valid bandwidth")
    h <- target_supported_bandwidth(h, distances$geo, distances$elastic,
                                    ids, ids, validation, ncol(X))
    d <- smoother_diagnostics(X, y, distances, h$hg, h$he, validation)
    list(tuning = h, diagnostics = d)
  }), c(reference, "GEWR"))
  list(fits = fits, statistic = fits[[reference]]$diagnostics$RSS -
         fits$GEWR$diagnostics$RSS)
}

anova_bootstrap_covariance <- function(base, simulation, error) {
  assert(is.list(base) && is.matrix(base$X) && anova_real(base$X) &&
    nrow(base$X) > 0L && ncol(base$X) > 0L && is.list(simulation) &&
    length(error) == 1L && error %in% c("independent", "spatial") &&
    anova_real(simulation$noise_sd) && length(simulation$noise_sd) == 1L &&
    simulation$noise_sd > 0,
    "Invalid known simulation error specification")
  n <- nrow(base$X)
  correlation <- diag(n)
  if (error == "spatial") {
    assert(anova_real(simulation$spatial_error_range) &&
      length(simulation$spatial_error_range) == 1L &&
      simulation$spatial_error_range > 0, "Invalid spatial error range")
    assert(anova_distance_valid(base$geo, n), "Invalid spatial covariance distances")
    # Preserve the original DGP's numerical nugget and coordinate distance units.
    correlation <- exp(-base$geo / simulation$spatial_error_range) + diag(1e-10, n)
  }
  covariance <- simulation$noise_sd^2 * correlation
  assert(anova_real(covariance), "Invalid simulation covariance")
  covariance
}

anova_seed_valid <- function(seed) {
  anova_real(seed) && length(seed) == 1L && seed > 0 &&
    seed <= .Machine$integer.max && seed == floor(seed)
}

anova_bootstrap_seed <- function(seed, replication, reference, error, draw) {
  assert(all(vapply(list(seed, replication, draw), anova_seed_valid, logical(1))) &&
    length(reference) == 1L && reference %in% c("GWR", "Elastic") &&
    length(error) == 1L && error %in% c("independent", "spatial"),
    "Invalid bootstrap seed key")
  key <- list(domain = "gewr-anova-bootstrap-v1", seed = as.integer(seed),
    replication = as.integer(replication), reference = reference,
    error = error, draw = as.integer(draw))
  as.integer(strtoi(substr(object_hash(key), 1, 7), base = 16L) + 1L)
}

anova_bootstrap_noise <- function(seed, covariance) {
  assert(anova_seed_valid(seed) && is.matrix(covariance) && anova_real(covariance) &&
    nrow(covariance) > 0L && nrow(covariance) == ncol(covariance) &&
    isTRUE(isSymmetric(covariance)),
    "Invalid bootstrap seed or covariance")
  root <- tryCatch(chol(covariance), error = function(e)
    stop("Bootstrap covariance must be positive definite; no repair applied", call. = FALSE))
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  as.numeric(t(root) %*% stats::rnorm(nrow(covariance)))
}

anova_bootstrap_tail <- function(observed, simulated) {
  assert(anova_real(observed) && length(observed) == 1L && is.null(dim(observed)) &&
    anova_real(simulated) && length(simulated) > 0L && is.null(dim(simulated)),
    "Invalid ANOVA bootstrap statistics")
  # Inclusive ties; no truncation of negative RSS changes; never reports zero.
  (1 + sum(simulated >= observed)) / (length(simulated) + 1)
}

validate_anova_bootstrap_pair <- function(pair, X, y, distances, coords, validation, reference) {
  validate_anova_inputs(X, y, distances, validation, coords)
  assert(length(reference) == 1L && reference %in% c("GWR", "Elastic"),
    "Unknown ANOVA reference")
  assert(identical(names(pair$fits), c(reference, "GEWR")), "ANOVA model inventory differs")
  expected_folds <- data.frame(index = seq_len(nrow(X)),
    fold = spatial_blocks(coords, validation$inner_folds))
  for (method in names(pair$fits)) {
    f <- pair$fits[[method]]; h <- f$tuning; d <- f$diagnostics
    assert(isTRUE(h$valid) && is.finite(h$score) &&
      identical(h$inner_folds, expected_folds), "ANOVA tuning or folds differ")
    validate_anova_bandwidths(h$hg, h$he, method)
    s <- h$surface
    assert(is.data.frame(s) && nrow(s) > 0L &&
      all(c("hg", "he", "MSE") %in% names(s)), "Invalid ANOVA CV surface")
    for (k in seq_len(nrow(s))) validate_anova_bandwidths(s$hg[k], s$he[k], method)
    eligible <- which(is.finite(s$MSE))
    if (isTRUE(validation$target_ess_check)) {
      supported <- target_supported_bandwidth(h, distances$geo, distances$elastic,
        seq_len(nrow(X)), seq_len(nrow(X)), validation, ncol(X))
      assert(isTRUE(all.equal(h$target_support, supported$target_support)) &&
        isTRUE(all.equal(s$outer_min_ess, supported$surface$outer_min_ess)) &&
        identical(s$outer_supported, supported$surface$outer_supported),
        "ANOVA saved target-support diagnostics differ")
      eligible <- eligible[s$outer_supported[eligible]]
    }
    assert(length(eligible) > 0L, "No supported ANOVA bandwidth")
    best <- eligible[order(s$MSE[eligible],
      -(is.infinite(s$hg[eligible]) + is.infinite(s$he[eligible])),
      -s$hg[eligible], -s$he[eligible])][1L]
    assert(identical(c(h$hg, h$he, h$score), unname(unlist(s[best, c("hg", "he", "MSE")]))),
      "ANOVA selected bandwidth disagrees with saved CV surface")
    expected <- smoother_diagnostics(X, y, distances, h$hg, h$he, validation)
    assert(isTRUE(all.equal(d, expected, tolerance = 1e-10)),
      "ANOVA saved smoother diagnostics differ")
    threshold <- max(validation$min_ess, validation$ess_per_parameter * ncol(X))
    assert(all(d$fit$ess + 1e-10 >= threshold) && all(is.finite(d$fit$condition)),
      "ANOVA local support or condition failed")
  }
  assert(isTRUE(all.equal(pair$statistic,
    pair$fits[[reference]]$diagnostics$RSS - pair$fits$GEWR$diagnostics$RSS,
    tolerance = 1e-12)), "ANOVA RSS statistic differs")
  TRUE
}

# Stored separately so existing numerical tables and historical runs stay readable.
anova_inference_contract <- function() list(
  version = 1L, statistic = "full_sample_RSS_reference_minus_GEWR",
  conditional = "fixed_bandwidth_smoother_diagnostics_no_F_reference",
  oracle = "fully_specified_Gaussian_null_mean_and_covariance",
  plugin = "fitted_null_mean_known_covariance_requires_size_calibration",
  selection = "retune_reference_and_GEWR_for_every_generated_response",
  covariance = "known_simulation_not_estimated_from_data",
  tail = "inclusive_ties_plus_one_no_truncation_of_negative_RSS_changes",
  inference_gate = "NOT_EVALUATED", significance_decision = FALSE,
  bootstrap_draws_per_case_and_mean = 9L, minimum_p = 0.1)

run_anova_bootstrap_smoke <- function(config_path, output, resume = FALSE,
                                      verify = FALSE, stop_after_tasks = Inf) {
  cfg <- yaml::read_yaml(config_path)
  assert(identical(cfg$protocol_version, "gewr-anova-bootstrap-smoke-v1") &&
    identical(cfg$execution_mode, "smoke") && cfg$seed == 20260926L &&
    cfg$source_replication == 5L && cfg$bootstrap$replicates == 9L &&
    identical(cfg$bootstrap$null_means, c("plugin", "oracle")) &&
    identical(cfg$bootstrap$covariance, "known_simulation") &&
    identical(cfg$bootstrap$statistic, "RSS_reduction") && cfg$runtime$workers == 1L &&
    cfg$runtime$progress_seconds >= 1, "Configuration differs from approved ANOVA smoke")
  assert(length(stop_after_tasks) == 1L && !is.na(stop_after_tasks) &&
    stop_after_tasks > 0 && (is.infinite(stop_after_tasks) || stop_after_tasks == floor(stop_after_tasks)),
    "Invalid ANOVA interruption count")
  assert(!dir.exists(output) || resume || verify, "ANOVA output exists; refusing overwrite")
  assert(!verify || file.exists(file.path(output, "COMPLETED")), "ANOVA smoke is incomplete")
  if (verify) assert(!dir.exists(file.path(output, ".lock")), "ANOVA run is locked")
  source_report <- read_shape_smoke_report(cfg$source_run)
  meta <- jsonlite::read_json(file.path(cfg$source_run, "run.json"), simplifyVector = TRUE)
  source_cfg <- yaml::read_yaml(file.path(cfg$source_run, "config.yml"))
  source_hash <- sha256(file.path(cfg$source_run, "manifest.csv"))
  assert(identical(source_hash, cfg$source_manifest_sha256) &&
    source_report$replication == cfg$source_replication && source_cfg$seed == cfg$seed &&
    isTRUE(source_cfg$validation$target_ess_check), "ANOVA source differs from frozen input")
  record <- read_shard(file.path(cfg$source_run, "base.rds"), meta$signature)
  base <- record$base; distances <- record$distances; validation <- source_cfg$validation
  assert(nrow(base$X) == 96L && validate_distances(distances), "Invalid ANOVA design")
  cases <- expand.grid(reference = c("GWR", "Elastic"), error = c("independent", "spatial"),
                        stringsAsFactors = FALSE)
  cases$scenario <- ifelse(cases$reference == "GWR", "geography", "elastic")
  cases$case_id <- seq_len(nrow(cases))
  contexts <- lapply(seq_len(nrow(cases)), function(k) {
    r <- simulation_response(base, cases$scenario[k], cases$error[k], source_cfg)
    list(y = r$y, oracle = rowSums(base$X * r$beta),
      covariance = anova_bootstrap_covariance(base, source_cfg$simulation, cases$error[k]))
  })
  tasks <- do.call(rbind, lapply(seq_len(nrow(cases)), function(k) {
    draws <- expand.grid(mean_mode = cfg$bootstrap$null_means,
      draw = seq_len(cfg$bootstrap$replicates), stringsAsFactors = FALSE)
    draws$seed <- vapply(draws$draw, function(b) anova_bootstrap_seed(cfg$seed,
      cfg$source_replication, cases$reference[k], cases$error[k], b), integer(1))
    cbind(case_id = k, rbind(data.frame(mean_mode = "observed", draw = 0L,
                                       seed = NA_integer_), draws))
  }))
  rownames(tasks) <- NULL
  seeds <- tasks[tasks$mean_mode == "plugin", c("case_id", "draw", "seed")]
  assert(!anyDuplicated(seeds$seed), "ANOVA bootstrap seed collision")
  inputs <- list(source_run = normalizePath(cfg$source_run), source_manifest_sha256 = source_hash,
    source_signature = meta$signature, source_validation = validation,
    design_sha256 = object_hash(list(X = base$X, coords = base$coords, distances = distances)))
  contract_path <- file.path(output, "inference_contract.json")
  metadata_path <- file.path(output, "run.json")
  # Historical runs lack this field. New signatures require the contract file.
  contract_version <- if (file.exists(metadata_path))
    jsonlite::read_json(metadata_path)$inputs$inference_contract_version else 1L
  if (!is.null(contract_version)) {
    assert(identical(contract_version, 1L), "Unknown ANOVA inference contract")
    inputs$inference_contract_version <- contract_version
  }
  paths <- file.path(output, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  observed_indices <- which(tasks$mean_mode == "observed")
  expected_y <- function(k, values) {
    task <- tasks[k, ]; ctx <- contexts[[task$case_id]]
    if (task$mean_mode == "observed") return(ctx$y)
    obs <- values[[observed_indices[task$case_id]]]
    assert(!is.null(obs), "Bootstrap checkpoint lacks its observed fit")
    mu <- if (task$mean_mode == "oracle") ctx$oracle else
      obs$pair$fits[[cases$reference[task$case_id]]]$diagnostics$fit$prediction
    as.numeric(mu + anova_bootstrap_noise(task$seed, ctx$covariance))
  }
  valid <- function(v, k, values) {
    assert(identical(v$task, tasks[k, , drop = FALSE]) &&
      identical(v$y, expected_y(k, values)), "ANOVA task or generated response differs")
    validate_anova_bootstrap_pair(v$pair, base$X, v$y, distances, base$coords,
                                  validation, cases$reference[tasks$case_id[k]])
  }
  read_values <- function(signature) {
    values <- vector("list", nrow(tasks))
    for (k in seq_along(paths)) values[k] <- list(read_shard(paths[k], signature,
      function(v) valid(v, k, values)))
    assert(setequal(list.files(file.path(output, "tasks"), "[.]rds$"),
      basename(paths[!vapply(values, is.null, logical(1))])), "Unexpected ANOVA task shard")
    values
  }
  collect <- function(values) {
    statistics <- vapply(values, function(v) v$pair$statistic, numeric(1))
    draws <- cbind(tasks, cases[tasks$case_id, c("reference", "error", "scenario")],
                   RSS_reduction = statistics)
    rownames(draws) <- NULL
    summary <- do.call(rbind, lapply(seq_len(nrow(cases)), function(k)
      do.call(rbind, lapply(cfg$bootstrap$null_means, function(mode) {
        t <- statistics[tasks$case_id == k & tasks$mean_mode == mode]
        observed <- statistics[observed_indices[k]]
        data.frame(cases[k, ], mean_mode = mode, B = length(t),
          observed_RSS_reduction = observed, null_mean_RSS_reduction = mean(t),
          null_sd_RSS_reduction = stats::sd(t), tail_count = sum(t >= observed),
          p_diagnostic = anova_bootstrap_tail(observed, t),
          p_resolution = 1 / (length(t) + 1), interpretation = "technical_smoke_no_inference")
      }))))
    diagnostics <- do.call(rbind, lapply(seq_along(values), function(k)
      do.call(rbind, lapply(names(values[[k]]$pair$fits), function(method) {
        f <- values[[k]]$pair$fits[[method]]; d <- f$diagnostics
        data.frame(tasks[k, ], method = method, hg = f$tuning$hg, he = f$tuning$he,
          inner_MSE = f$tuning$score, RSS = d$RSS, residual_df = d$residual_df,
          min_ESS = min(d$fit$ess), max_condition = max(d$fit$condition),
          cv_candidates = nrow(f$tuning$surface),
          invalid_cv_candidates = sum(!is.finite(f$tuning$surface$MSE)))
      }))))
    rownames(summary) <- rownames(diagnostics) <- NULL
    list(draw_statistics = draws, calibration_summary = summary, local_diagnostics = diagnostics)
  }
  gate <- list(complete = TRUE, technical_gate = "PASS", inference_gate = "NOT_EVALUATED",
    n = 96L, cases = 4L, expected_tasks = nrow(tasks), bootstrap_pairs = 72L,
    draws_per_case_and_mean = 9L, minimum_p = 0.1, known_covariance = TRUE)
  verify_done <- function() {
    verify_manifest(output)
    if (!is.null(contract_version)) assert(file.exists(contract_path) && identical(
      jsonlite::toJSON(anova_inference_contract(), auto_unbox = TRUE),
      jsonlite::toJSON(jsonlite::read_json(contract_path, simplifyVector = TRUE), auto_unbox = TRUE)),
      "ANOVA inference contract differs")
    m <- jsonlite::read_json(file.path(output, "run.json"), simplifyVector = TRUE)
    marker <- jsonlite::read_json(file.path(output, "COMPLETED"), simplifyVector = TRUE)
    assert(identical(marker$manifest_sha256, sha256(file.path(output, "manifest.csv"))) &&
      identical(m$signature, object_hash(list(config = cfg, inputs = inputs,
        code = m$code, software = m$software))) &&
      identical(cfg, yaml::read_yaml(file.path(output, "config.yml"))),
      "ANOVA manifest marker, config or signature differs")
    values <- read_values(m$signature)
    assert(all(!vapply(values, is.null, logical(1))), "Missing ANOVA task")
    tables <- collect(values)
    for (name in names(tables)) assert(shape_smoke_table_equal(
      read.csv(file.path(output, paste0(name, ".csv"))), tables[[name]], name),
      paste("ANOVA aggregate differs:", name))
    saved_gate <- jsonlite::read_json(file.path(output, "validation.json"), simplifyVector = TRUE)
    assert(identical(jsonlite::toJSON(gate, auto_unbox = TRUE),
      jsonlite::toJSON(saved_gate, auto_unbox = TRUE)), "ANOVA gate differs")
    cat("Verified", nrow(tasks), "ANOVA tasks; technical gate: PASS; inference: NOT_EVALUATED\n")
    invisible(gate)
  }
  if (verify || file.exists(file.path(output, "COMPLETED"))) {
    if (resume) assert(identical(scientific_signature(cfg, inputs),
      jsonlite::read_json(file.path(output, "run.json"))$signature), "ANOVA resume signature mismatch")
    return(verify_done())
  }
  run <- new_run(output, cfg, inputs, resume)
  on.exit(close_run(run), add = TRUE)
  completed <- initial <- 0L; recent <- NA_character_; last <- Sys.time()
  heartbeat <- function(force = FALSE) {
    if (force || as.numeric(difftime(Sys.time(), last, units = "secs")) >= cfg$runtime$progress_seconds) {
      progress(run, "anova_pairs", nrow(tasks), completed,
        running = as.integer(completed < nrow(tasks)), base_completed = initial, recent = recent)
      last <<- Sys.time()
    }
  }
  tryCatch({
    config_copy <- file.path(output, "config.yml")
    if (!file.exists(config_copy)) atomic_write(config_copy, function(p) yaml::write_yaml(cfg, p))
    assert(identical(cfg, yaml::read_yaml(config_copy)), "ANOVA saved configuration differs")
    if (!is.null(contract_version) && !file.exists(contract_path))
      write_json(anova_inference_contract(), contract_path)
    values <- read_values(run$signature)
    completed <- sum(!vapply(values, is.null, logical(1))); initial <- completed
    heartbeat(TRUE)
    for (k in seq_along(paths)) {
      if (!is.null(values[[k]])) next
      y <- expected_y(k, values)
      pair <- anova_bootstrap_pair(base$X, y, distances, base$coords, validation,
                                   cases$reference[tasks$case_id[k]], heartbeat)
      value <- list(task = tasks[k, , drop = FALSE], y = y, pair = pair)
      assert(valid(value, k, values), "Invalid ANOVA result")
      if (tasks$mean_mode[k] == "observed") {
        case <- cases[tasks$case_id[k], ]
        original <- Filter(function(v) v$task$scenario == case$scenario &&
          v$task$error == case$error, source_report$values)[[1L]]
        for (method in names(pair$fits)) assert(isTRUE(all.equal(
          pair$fits[[method]]$diagnostics$fit$prediction,
          as.numeric(original$maps[[method]]$fit$prediction), tolerance = 1e-9)),
          "Observed ANOVA refit differs from the saved source")
      }
      save_shard(value, paths[k], run$signature)
      values[[k]] <- value; completed <- completed + 1L; recent <- basename(paths[k])
      heartbeat(TRUE)
      if (completed - initial >= stop_after_tasks)
        stop("Intentional ANOVA interruption after validated task checkpoint", call. = FALSE)
    }
    tables <- collect(values)
    for (name in names(tables)) write_csv(tables[[name]],
      file.path(output, paste0(name, ".csv")), replace = TRUE)
    write_table_html(tables$calibration_summary, file.path(output, "calibration_summary.html"),
      "ANOVA technical smoke: B=9, known covariance; diagnostic tails, no inferential decision")
    write_csv(seeds, file.path(output, "seeds.csv"), replace = TRUE)
    write_json(gate, file.path(output, "validation.json"), replace = TRUE)
    verify_manifest(cfg$source_run)
    assert(identical(source_hash, sha256(file.path(cfg$source_run, "manifest.csv"))),
      "ANOVA source changed")
    progress(run, "anova_validation", 1L, 1L, status = "COMPLETED", eta_override = 0)
    write_manifest(output); verify_manifest(output)
    write_json(list(manifest_sha256 = sha256(file.path(output, "manifest.csv"))),
      file.path(output, "COMPLETED"))
    verify_done()
  }, error = function(e) {
    write_json(list(error = conditionMessage(e), utc = utc_now()),
      tempfile("failure-", tmpdir = output, fileext = ".json"))
    progress(run, "anova_pairs", nrow(tasks), completed,
      failed = as.integer(completed < nrow(tasks)), recent = recent,
      status = "FAILED", eta_override = NA_real_)
    stop(e)
  })
}
