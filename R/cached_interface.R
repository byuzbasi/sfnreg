# Explicit convenience interface over the validated internal cache backend.
# Legacy functions and defaults are deliberately untouched.
prepare_gewr_cache <- function(X, dg, de, train, folds, grid, validation,
                               targets = train, memory_mb = 512) {
  n <- nrow(X)
  assert(is.matrix(X) && is.numeric(X) && n > 0L && ncol(X) > 0L &&
    all(is.finite(X)), "X must be a complete numeric design matrix")
  assert(is.matrix(dg) && is.matrix(de) && is.numeric(dg) && is.numeric(de) &&
    identical(dim(dg), c(n, n)) && identical(dim(de), c(n, n)) &&
    all(is.finite(dg)) && all(is.finite(de)) && all(dg >= 0) && all(de >= 0),
    "Distances must be finite nonnegative n by n matrices")
  .batch_indices(train, n); .batch_indices(targets, n)
  train <- as.integer(train); targets <- as.integer(targets)
  assert(length(folds) == length(train) && is.atomic(folds) && !anyNA(folds) &&
    length(unique(folds)) >= 2L, "Supply at least two nonmissing training-fold labels")
  fold_order <- sort(unique(folds))
  assert(is.data.frame(grid) && all(c("hg", "he") %in% names(grid)) &&
    nrow(grid) > 0L && all(vapply(grid[c("hg", "he")], is.numeric, TRUE)) &&
    !anyNA(grid[c("hg", "he")]) && all(grid$hg > 0) && all(grid$he > 0) &&
    !anyDuplicated(grid[c("hg", "he")]), "Supply distinct positive bandwidth pairs, allowing Inf")
  grid <- grid[c("hg", "he")]; rownames(grid) <- NULL
  assert(is.list(validation) && all(c("min_ess", "ess_per_parameter",
    "rank_tolerance", "buffer_km") %in% names(validation)), "Incomplete validation settings")
  settings <- unlist(validation[c("min_ess", "ess_per_parameter", "rank_tolerance", "buffer_km")])
  assert(length(settings) == 4L && is.numeric(settings) && all(is.finite(settings)) &&
    validation$min_ess >= 0 && validation$ess_per_parameter >= 0 &&
    validation$rank_tolerance > 0 && validation$rank_tolerance < 1 &&
    validation$buffer_km >= 0, "Invalid ESS, rank or buffer settings")
  assert(is.numeric(memory_mb) && length(memory_mb) == 1L &&
    is.finite(memory_mb) && memory_mb > 0, "memory_mb must be positive")
  hold <- lapply(fold_order, function(f) train[folds == f])
  fit <- lapply(hold, function(ids) {
    z <- setdiff(train, ids)
    if (validation$buffer_km > 0)
      z <- z[apply(dg[z, ids, drop = FALSE], 1L, min) > validation$buffer_km]
    assert(length(z) >= ncol(X), "A buffered fold has fewer training rows than design columns")
    z
  })
  threshold <- max(validation$min_ess, validation$ess_per_parameter * ncol(X))
  K <- length(hold); G <- nrow(grid)
  bank <- .batch_cache_create(X, dg, de, (K + 1L) * G, memory_mb * 1024^2)
  slots <- matrix(seq_len(K * G) - 1L, nrow = K, ncol = G)
  selected <- K * G + seq_len(G) - 1L
  for (g in seq_len(G)) {
    for (k in seq_len(K))
      .batch_cache_prepare(bank, slots[k, g], fit[[k]], hold[[k]],
        grid$hg[g], grid$he[g], threshold, validation$rank_tolerance)
    .batch_cache_prepare(bank, selected[g], train, targets,
      grid$hg[g], grid$he[g], threshold, validation$rank_tolerance)
  }
  e <- new.env(parent = emptyenv())
  e$bank <- bank; e$slots <- slots; e$selected <- selected
  e$train <- train; e$targets <- targets; e$hold <- hold
  e$folds <- folds; e$grid <- grid; e$validation <- validation
  class(e) <- "gewr_prepared_cache"
  lockEnvironment(e, bindings = TRUE)
  e
}

.check_prepared_cache <- function(cache, y = NULL) {
  assert(is.environment(cache) && inherits(cache, "gewr_prepared_cache"),
    "Supply a cache created in this R session by prepare_gewr_cache")
  .batch_cache_check(cache$bank)
  # Validate the native pointer even for metadata access after serialization.
  gewr_batch_info_cpp(cache$bank$pointer)
  if (!is.null(y)) assert(is.numeric(y) && is.null(dim(y)) &&
    length(y) == nrow(cache$bank$X) && all(is.finite(y)),
    "y must contain one finite response per design row")
  invisible(TRUE)
}

tune_bandwidth_cached <- function(cache, y, heartbeat = function() NULL) {
  .check_prepared_cache(cache, y)
  surface <- .batch_cv_surface(cache$bank, cache$slots, cache$hold, y,
    cache$train, cache$grid, heartbeat)
  best <- surface[order(surface$MSE,
    -(is.infinite(surface$hg) + is.infinite(surface$he)),
    -surface$hg, -surface$he), ][1L, ]
  list(hg = best$hg, he = best$he, score = best$MSE,
    valid = is.finite(best$MSE), surface = surface,
    inner_folds = data.frame(index = cache$train, fold = cache$folds))
}

predict_gewr_cached <- function(cache, y, tuning) {
  .check_prepared_cache(cache, y)
  assert(is.list(tuning) && all(c("hg", "he", "valid") %in% names(tuning)),
    "Supply the returned tuning result")
  g <- which(cache$grid$hg == tuning$hg & cache$grid$he == tuning$he)
  assert(length(g) == 1L, "Selected bandwidth is not in this cache")
  fit <- .batch_cache_predict(cache$bank, cache$selected[g], y)
  if (!isTRUE(tuning$valid)) {
    fit$prediction[] <- NA_real_; fit$coefficients[,] <- NA_real_
    fit$status[] <- "no_valid_bandwidth"
  }
  fit
}

gewr_cache_info <- function(cache) {
  .check_prepared_cache(cache)
  c(gewr_batch_info_cpp(cache$bank$pointer),
    list(training_rows = length(cache$train), target_rows = length(cache$targets),
      bandwidth_pairs = nrow(cache$grid), inner_folds = length(cache$hold),
      process_local = TRUE))
}
