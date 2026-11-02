utc_now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
object_hash <- function(x) digest::digest(x, algo = "sha256", serialize = TRUE)

atomic_write <- function(path, writer, replace = FALSE) {
  assert(replace || !file.exists(path), paste("Refusing overwrite:", path))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".partial-", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  writer(tmp)
  assert(file.rename(tmp, path), paste("Atomic rename failed:", path))
  invisible(path)
}
write_json <- function(x, path, replace = FALSE) atomic_write(path, function(p)
  jsonlite::write_json(x, p, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), replace)
write_rds <- function(x, path, replace = FALSE) atomic_write(path, function(p) saveRDS(x, p), replace)
write_csv <- function(x, path, replace = FALSE) atomic_write(path, function(p)
  utils::write.csv(x, p, row.names = FALSE, na = ""), replace)

software_record <- function() {
  packages <- c("Rcpp", "RcppArmadillo", "fdasrvf", "data.table", "digest", "geosphere", "ggplot2", "httr2",
                "jsonlite", "sf", "yaml", "testthat", "knitr", "kableExtra")
  versions <- setNames(lapply(packages, function(p) as.character(utils::packageVersion(p))), packages)
  list(R = R.version.string, platform = R.version$platform, libraries = .libPaths(), packages = versions,
       external_software = as.list(extSoftVersion()),
       thread_environment = as.list(Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
         "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"))))
}

code_record <- function() {
  paths <- sort(c("DESCRIPTION", "NAMESPACE", ".Rbuildignore", "renv.lock",
    "src/Makevars", "src/Makevars.win", "inst/config/study.yml",
    list.files("R", "[.]R$", full.names = TRUE),
    list.files("scripts", "[.](R|sh)$", full.names = TRUE),
    list.files("config", "[.]yml$", full.names = TRUE),
    list.files("src", "[.]cpp$", full.names = TRUE),
    list.files("protocol", "[.]md$", full.names = TRUE)), method = "radix")
  setNames(lapply(paths, sha256), paths)
}

scientific_signature <- function(config, inputs = NULL) {
  object_hash(list(config = config, inputs = inputs, code = code_record(), software = software_record()))
}

new_run <- function(path, config, inputs = NULL, resume = FALSE) {
  signature <- scientific_signature(config, inputs)
  if (dir.exists(path)) {
    assert(resume, paste("Run exists; use --resume:", path))
    meta <- jsonlite::read_json(file.path(path, "run.json"), simplifyVector = TRUE)
    assert(identical(meta$signature, signature), "Resume signature mismatch: code, config, input or software changed")
  } else {
    dir.create(path, recursive = TRUE)
    write_json(list(signature = signature, created_utc = utc_now(), config = config,
      inputs = inputs, code = code_record(), software = software_record()), file.path(path, "run.json"))
    capture.output(sessionInfo(), file = file.path(path, "sessionInfo.txt"))
  }
  # Single-writer lock. A stale lock requires explicit --recover-lock after checking the PID.
  lock <- file.path(path, ".lock")
  assert(dir.create(lock, showWarnings = FALSE), paste("Run locked:", lock))
  write_json(list(pid = Sys.getpid(), host = Sys.info()[["nodename"]], utc = utc_now()), file.path(lock, "owner.json"))
  list(path = path, signature = signature, started = Sys.time(), lock = lock)
}

close_run <- function(run) unlink(run$lock, recursive = TRUE)

save_shard <- function(value, path, signature) {
  assert(!file.exists(path), "Refusing to replace shard")
  write_rds(list(signature = signature, payload_sha256 = object_hash(value), value = value), path)
}

read_shard <- function(path, signature, validator = function(x) TRUE) {
  if (!file.exists(path)) return(NULL)
  envelope <- readRDS(path)
  assert(identical(envelope$signature, signature) &&
           identical(envelope$payload_sha256, object_hash(envelope$value)), paste("Invalid shard:", path))
  value <- envelope$value
  assert(validator(value), paste("Shard content validation failed:", path))
  value
}

progress <- function(run, stage, total, completed, running = 0L, failed = 0L,
                     recent = NA_character_, base_completed = 0L, status = "RUNNING", eta_override = NULL) {
  elapsed <- as.numeric(difftime(Sys.time(), run$started, units = "secs"))
  fresh <- completed - base_completed
  throughput <- if (elapsed > 0 && fresh >= 2) fresh / elapsed else NA_real_
  remaining <- if (is.finite(throughput) && throughput > 0) (total - completed) / throughput else NA_real_
  if (!is.null(eta_override)) remaining <- eta_override
  end_time <- suppressWarnings(as.numeric(Sys.getenv("SLURM_JOB_END_TIME", "")))
  snapshot <- list(run_id = basename(run$path), slurm_job_id = Sys.getenv("SLURM_JOB_ID", "local"),
    stage = stage, work_unit = if (stage == "distances") "pair chunk" else "validated task",
    status = status, total = total, completed = completed, running = running, failed = failed,
    pending = max(0L, total - completed - running - failed), percent_completed = 100 * completed / max(1, total),
    elapsed_seconds = elapsed, throughput_units_per_second = throughput,
    eta_seconds = remaining, eta_utc = if (is.finite(remaining))
      format(Sys.time() + remaining, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC") else "estimating",
    eta_scope = "current stage only; later aggregation and validation excluded",
    slurm_walltime_remaining_seconds = if (is.finite(end_time)) max(0, end_time - as.numeric(Sys.time())) else NA_real_,
    heartbeat_utc = utc_now(), most_recent_unit = recent)
  write_json(snapshot, file.path(run$path, "progress.json"), replace = TRUE)
  history <- file.path(run$path, "progress.tsv")
  row <- as.data.frame(snapshot, stringsAsFactors = FALSE)
  utils::write.table(row, history, sep = "\t", row.names = FALSE, col.names = !file.exists(history),
                     append = file.exists(history), quote = FALSE, na = "unknown")
  cat(sprintf("[%s] %s %d/%d (%.1f%%), running=%d failed=%d ETA=%s\n",
              utc_now(), stage, completed, total, snapshot$percent_completed, running, failed, snapshot$eta_utc))
  flush(stdout())
  invisible(snapshot)
}

write_manifest <- function(path) {
  files <- sort(list.files(path, recursive = TRUE, full.names = TRUE, all.files = FALSE))
  files <- files[!dir.exists(files) & !basename(files) %in% c("manifest.csv", "COMPLETED")]
  manifest <- data.frame(path = substring(files, nchar(path) + 2L), bytes = file.info(files)$size,
                         sha256 = vapply(files, sha256, character(1)))
  write_csv(manifest, file.path(path, "manifest.csv"), replace = TRUE)
  invisible(manifest)
}

verify_manifest <- function(path) {
  m <- utils::read.csv(file.path(path, "manifest.csv"), stringsAsFactors = FALSE)
  assert(nrow(m) > 0 && !anyDuplicated(m$path) && !any(grepl("(^/|[.][.])", m$path)), "Invalid manifest paths")
  for (i in seq_len(nrow(m))) {
    f <- file.path(path, m$path[i])
    assert(file.exists(f) && file.info(f)$size == m$bytes[i] && identical(sha256(f), m$sha256[i]),
           paste("Manifest mismatch:", f))
  }
  invisible(TRUE)
}

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  output <- list()
  for (a in args) {
    assert(startsWith(a, "--"), paste("Expected --key=value:", a))
    parts <- strsplit(substring(a, 3), "=", fixed = TRUE)[[1]]
    output[[parts[1]]] <- if (length(parts) == 1L) TRUE else paste(parts[-1], collapse = "=")
  }
  output
}

recover_lock <- function(path) {
  lock <- file.path(path, ".lock")
  if (!dir.exists(lock)) return(invisible(NULL))
  owner <- jsonlite::read_json(file.path(lock, "owner.json"), simplifyVector = TRUE)
  assert(identical(owner$host, Sys.info()[["nodename"]]), "Lock is from another host; inspect manually")
  assert(!isTRUE(tools::pskill(owner$pid, signal = 0L)), "Owner process is still alive")
  archive <- file.path(path, paste0("recovered-lock-", format(Sys.time(), "%Y%m%dT%H%M%S"), ".json"))
  assert(file.copy(file.path(lock, "owner.json"), archive, overwrite = FALSE), "Could not preserve lock owner")
  unlink(lock, recursive = TRUE)
}
