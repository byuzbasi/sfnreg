validate_distances <- function(d) {
  all(vapply(d[c("geo", "elastic", "l2", "srsf")], function(m)
    is.matrix(m) && nrow(m) == ncol(m) && all(is.finite(m)) && all(m >= 0) &&
      max(abs(m - t(m))) < 1e-10 && all(diag(m) == 0), logical(1)))
}

distance_matrices <- function(curves, geo, config, checkpoint_dir = NULL, signature = NULL,
                              heartbeat = function(completed, total) NULL, stop_after = Inf) {
  n <- ncol(curves$q)
  assert(all(dim(geo) == c(n, n)), "Geographic dimension mismatch")
  workers <- config$runtime$workers
  assert(is.numeric(workers) && length(workers) == 1L && is.finite(workers) &&
           workers >= 1 && workers == floor(workers) && workers <= .Machine$integer.max,
         "runtime$workers must be a positive whole number")
  workers <- as.integer(workers)
  assert(workers == 1L || .Platform$OS.type != "windows",
         "Parallel pair processing requires a Unix-like platform")
  # Pair IDs and small row chunks avoid retaining millions of alignment functions.
  pairs <- which(upper.tri(geo), arr.ind = TRUE)
  chunk_size <- config$functional$pair_chunk_size
  chunks <- split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / chunk_size))
  elastic <- l2 <- srsf <- matrix(0, n, n)
  asymmetry <- numeric(length(chunks)); done <- 0L; fresh <- 0L
  compute_rows <- function(row_ids, pulse = NULL) {
    values <- matrix(0, length(row_ids), 4L)
    last_heartbeat <- Sys.time()
    for (p in seq_along(row_ids)) {
      i <- pairs[row_ids[p], 1]; j <- pairs[row_ids[p], 2]
      e <- elastic_pair(curves$q[, i], curves$q[, j], curves$time,
                        method = config$functional$alignment_method, return_warp = TRUE)
      values[p, ] <- c(e$distance,
                       sqrt(trapz(curves$time, (curves$f[, i] - curves$f[, j])^2)),
                       elastic_score(curves$q[, i], curves$q[, j], curves$time,
                                     curves$time), e$asymmetry)
      if (!is.null(pulse) &&
          as.numeric(difftime(Sys.time(), last_heartbeat, units = "secs")) >=
            config$runtime$progress_seconds) {
        pulse()
        last_heartbeat <- Sys.time()
      }
    }
    values
  }
  for (chunk in seq_along(chunks)) {
    ids <- chunks[[chunk]]; ij <- pairs[ids, , drop = FALSE]
    path <- if (!is.null(checkpoint_dir)) file.path(checkpoint_dir, sprintf("pair-%06d.rds", chunk)) else NULL
    valid <- function(x) is.list(x) && identical(x$pairs, ij) &&
      all(dim(x$values) == c(nrow(ij), 4L)) && all(is.finite(x$values)) && all(x$values >= 0)
    result <- if (!is.null(path)) read_shard(path, signature, valid) else NULL
    if (is.null(result)) {
      if (workers == 1L) {
        values <- compute_rows(ids, function() heartbeat(done, length(chunks)))
      } else {
        values <- matrix(0, length(ids), 4L)
        # Small batches let the parent report progress while preserving the
        # configured checkpoint chunk and its single-writer atomic save.
        grain <- max(1L, min(50L, ceiling(length(ids) / workers)))
        positions <- split(seq_along(ids), ceiling(seq_along(ids) / grain))
        batches <- split(seq_along(positions),
                         ceiling(seq_along(positions) / workers))
        for (batch in batches) {
          parts <- positions[batch]
          block_values <- if (length(parts) == 1L) {
            list(compute_rows(ids[parts[[1]]]))
          } else {
            parallel::mclapply(parts, function(part) compute_rows(ids[part]),
                               mc.cores = min(workers, length(parts)),
                               mc.preschedule = TRUE, mc.set.seed = FALSE)
          }
          for (b in seq_along(parts)) {
            value <- block_values[[b]]
            assert(is.matrix(value) &&
                     identical(dim(value), c(length(parts[[b]]), 4L)) &&
                     all(is.finite(value)) && all(value >= 0),
                   paste("Parallel pair block failed in chunk", chunk,
                         "; no checkpoint was written"))
            values[parts[[b]], ] <- value
          }
          heartbeat(done, length(chunks))
        }
      }
      result <- list(pairs = ij, values = values)
      assert(valid(result), "Invalid pair chunk")
      if (!is.null(path)) save_shard(result, path, signature)
      fresh <- fresh + 1L
    }
    elastic[ij] <- result$values[, 1]; l2[ij] <- result$values[, 2]; srsf[ij] <- result$values[, 3]
    asymmetry[chunk] <- max(result$values[, 4])
    done <- done + 1L; heartbeat(done, length(chunks))
    if (fresh >= stop_after) stop("Intentional smoke interruption after validated pair chunk", call. = FALSE)
  }
  result <- list(geo = geo, elastic = elastic + t(elastic), l2 = l2 + t(l2), srsf = srsf + t(srsf),
                 max_directional_discrepancy = max(asymmetry, 0))
  assert(validate_distances(result), "Distance matrix validation failed")
  result
}
