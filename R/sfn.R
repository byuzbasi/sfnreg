# Fixed trial axes, independent of responses. See Eq. (7) of the SFN study.
.sfn_axis <- function(d) {
  base <- bandwidth_grid(d, list(grid_quantiles = c(.05, .95), grid_size = 8L))
  finite <- base[is.finite(base)]
  if (!length(finite)) return(Inf)
  sort(unique(c(min(finite) / 4, min(finite) / 2, finite,
                max(finite) * 2, max(finite) * 4, Inf)))
}

.sfn_best <- function(surface) {
  keys <- c("hg", "he", "MSE", "outer_supported")
  assert(is.data.frame(surface) && nrow(surface) > 0L &&
           all(keys %in% names(surface)) && !anyDuplicated(names(surface)) &&
           all(vapply(surface[keys[1:3]], is.numeric, TRUE)) &&
           is.logical(surface$outer_supported) && !anyNA(surface[keys]) &&
           all(surface$hg > 0 & surface$he > 0 & surface$MSE >= 0) &&
           !anyDuplicated(surface[c("hg","he")]), "Invalid SFN score surface")
  ids <- which(is.finite(surface$MSE) & surface$outer_supported)
  assert(length(ids) > 0L, "No inner-valid pair supports every target")
  g <- surface$hg[ids]
  f <- surface$he[ids]
  ids[order(surface$MSE[ids], -(is.infinite(g) + is.infinite(f)), -g, -f)[1L]]
}

# Keep selection independent of y, test losses, predictions and coefficients.
sfn_select <- function(l2, elastic) {
  i <- .sfn_best(l2)
  j <- .sfn_best(elastic)
  same_axis <- function(a,b) length(a)==length(b) && all(a==b | abs(a-b)<=1e-10)
  assert(same_axis(sort(unique(l2$hg)), sort(unique(elastic$hg))),
         "The two grids must have the same geographic axis")
  l <- l2[i, ]
  e <- elastic[j, ]
  shared <- is.infinite(l$he) && is.infinite(e$he) && same_axis(l$hg, e$hg)
  if (shared) {
    assert(abs(l$MSE - e$MSE) <= 1e-10, "Inconsistent common boundary scores")
  } else {
    assert(l$MSE != e$MSE, "Exact tie outside the common boundary. Check full precision.")
  }
  used <- if (e$MSE < l$MSE) "elastic" else "l2"
  list(choice = if (shared) "shared" else used, used = used,
       index = c(l2 = i, elastic = j), scores = c(l2 = l$MSE, elastic = e$MSE))
}

.sfn_distances <- function(n, method, coords, curves, distances, ids) {
  required <- switch(method, auto = c("l2","elastic"), method)
  if (is.null(distances)) {
    assert(is.matrix(coords) && is.numeric(coords) && nrow(coords) == n &&
             ncol(coords) == 2L && is.matrix(curves) && is.numeric(curves) &&
             ncol(curves) == n && nrow(curves) >= 4L,
           "Provide longitude/latitude rows and a matrix of regularly sampled curve columns")
    for (labels in list(rownames(coords), colnames(curves)))
      if (!is.null(ids) && !is.null(labels)) assert(identical(labels, ids), "Site order mismatch")
    geo <- geographic_distance(coords)
    prepared <- prepare_curves(curves, df = 10, grid_size = 51L)
    if (method == "l2") {
      d <- matrix(0, n, n)
      for (i in seq_len(n - 1L)) for (j in (i+1L):n)
        d[i,j] <- sqrt(trapz(prepared$time, (prepared$f[,i]-prepared$f[,j])^2))
      distances <- list(geo = geo, l2 = d + t(d))
    } else {
      cfg <- list(runtime = list(workers = 1L, progress_seconds = 60),
                  functional = list(pair_chunk_size = 32L, alignment_method = "DP"))
      distances <- distance_matrices(prepared, geo, cfg)
    }
  } else {
    assert(is.null(coords) && is.null(curves) && is.list(distances),
           "Supply saved distances or raw curves and coordinates, never both")
  }
  wanted <- c("geo", required)
  assert(!anyDuplicated(names(distances)) && all(wanted %in% names(distances)),
         "Missing or duplicated distance fields")
  for (d in distances[wanted]) {
    assert(is.matrix(d) && is.numeric(d) && identical(dim(d), c(n,n)) &&
             all(is.finite(d)) && all(d >= 0) && all(diag(d) == 0) &&
             max(abs(d - t(d))) < 1e-10, "Invalid or asymmetric distance matrix")
    for (labels in dimnames(d))
      if (!is.null(ids) && !is.null(labels)) assert(identical(labels, ids), "Distance row order mismatch")
  }
  distances[wanted]
}

# Reduced to one pass over each distinct pair. Shared limits are scored in L.
.sfn_bank <- function(X, geo, d, train, targets, folds, grid, settings, memory_mb) {
  if (!nrow(grid)) return(NULL)
  cache <- prepare_gewr_cache(X, geo, d, train, folds, grid, settings, targets, memory_mb)
  info <- gewr_cache_info(cache)
  assert(info$numeric_payload_bytes + 32 * nrow(X) * nrow(grid) <= info$numeric_cap_bytes,
         "Insufficient cache budget for score matrix")
  support <- vapply(seq_len(nrow(grid)), function(g) {
    min(vapply(targets, function(i) {
      w <- kernel_weights(geo[i,train], d[i,train], grid$hg[g], grid$he[g])
      sum(w)^2 / sum(w^2)
    }, 0.0))
  }, 0.0)
  list(cache = cache, support = support, slots = matrix(as.integer(cache$slots), nrow = nrow(cache$slots)),
       hold = lapply(cache$hold, .batch_indices, n = nrow(X)))
}

sfn_prepare <- function(X, coords = NULL, curves = NULL, folds, min_ess,
                        method = c("auto", "l2", "elastic"), distances = NULL,
                        train = seq_len(nrow(X)), targets = train, memory_mb = 512) {
  method <- match.arg(method)
  assert(is.matrix(X) && is.numeric(X) && ncol(X) > 0 && nrow(X) > 1 &&
           all(is.finite(X)) && !anyDuplicated(rownames(X)), "Invalid design matrix or site IDs")
  for (x in list(min_ess, memory_mb))
    assert(is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0, "Positive ESS and memory budget required")
  n <- nrow(X)
  train <- .batch_indices(train, n) + 1L
  targets <- .batch_indices(targets, n) + 1L
  assert(identical(train, targets) || !length(intersect(train, targets)),
         "Supply disjoint prediction sites or the identical training rows for a map")
  assert(is.atomic(folds) && is.null(dim(folds)) && length(folds) == length(train) &&
           !anyNA(folds) && length(unique(folds)) >= 2L, "Supply one inner fold per training row")
  assert(min(length(train) - as.numeric(table(folds))) >= max(ncol(X), min_ess),
         "Inner training count cannot meet support or rank requirements")
  d <- .sfn_distances(n, method, coords, curves, distances, rownames(X))
  settings <- list(min_ess = min_ess, ess_per_parameter = 0, rank_tolerance = 1e-10,
                   buffer_km = 0, target_ess_check = TRUE)
  axis <- function(a) .sfn_axis(a[train,train,drop=FALSE])
  hg <- axis(d$geo)
  reps <- setdiff(names(d), "geo")
  banks <- setNames(lapply(reps, function(m) {
    he <- axis(d[[m]])
    if (m == "elastic" && method == "auto") he <- he[is.finite(he)]
    .sfn_bank(X, d$geo, d[[m]], train, targets, folds, expand.grid(hg = hg, he = he),
              settings, memory_mb / length(reps))
  }), reps)
  e <- new.env(parent = emptyenv())
  e$X <- X; e$train <- train; e$targets <- targets; e$method <- method
  e$banks <- banks; e$validation <- settings; e$folds <- folds; e$distances <- d
  class(e) <- "sfn_prepared"
  lockEnvironment(e, bindings = TRUE)
  e
}

# Objects are built and locked together. No unverified external slot or grid
# can enter the batched scorer. Native code checks target and fold incidence.
.sfn_surface <- function(bank, y) {
  if (is.null(bank)) return(NULL)
  k <- bank$cache
  .check_prepared_cache(k, y)
  raw <- gewr_batch_cv_cpp(k$bank$pointer, bank$slots, bank$hold, y)
  pred <- raw$prediction[k$train,,drop = FALSE]
  fails <- colSums(!is.finite(pred))
  mse <- colMeans((pred - y[k$train])^2)
  mse[fails > 0L] <- Inf
  data.frame(k$grid, MSE = mse, failures = fails,
             outer_min_ess = bank$support, outer_supported = bank$support + 1e-10 >= k$validation$min_ess)
}

sfn_fit <- function(y, X = NULL, coords = NULL, curves = NULL, method = c("auto","l2","elastic"),
                    folds = NULL, min_ess = NULL, distances = NULL, train = NULL,
                    targets = NULL, memory_mb = 512, prepared = NULL) {
  if (is.null(prepared)) {
    if (is.null(train)) train <- seq_len(nrow(X))
    if (is.null(targets)) targets <- train
    prepared <- sfn_prepare(X, coords, curves, folds, min_ess, match.arg(method),
                            distances, train, targets, memory_mb)
  } else {
    assert(inherits(prepared, "sfn_prepared") && is.environment(prepared) &&
           environmentIsLocked(prepared) && missing(method) && missing(memory_mb) &&
           all(vapply(list(X, coords, curves, distances, folds, min_ess, train, targets),
                      is.null, TRUE)), "Supply only y and the original prepared SFN object")
  }
  p <- prepared
  n <- nrow(p$X)
  assert(is.numeric(y) && is.null(dim(y)) && length(y) == n && all(is.finite(y[p$train])),
         "Provide one response slot per row and finite training responses")
  if (!is.null(names(y)) && !is.null(rownames(p$X)))
    assert(identical(names(y), rownames(p$X)), "Response row order mismatch")
  # The native API requires a finite full-length vector. Mask unused rows
  # unconditionally. No held-out response enters scoring or prediction.
  response <- numeric(n)
  response[p$train] <- y[p$train]
  surfaces <- lapply(p$banks, .sfn_surface, y = response)
  if (p$method == "auto") {
    boundary <- surfaces$l2[is.infinite(surfaces$l2$he), , drop = FALSE]
    surfaces$elastic <- rbind(surfaces$elastic, boundary)
    pick <- sfn_select(surfaces$l2, surfaces$elastic)
  } else {
    m <- p$method
    j <- .sfn_best(surfaces[[m]])
    pick <- list(choice = m, used = m, index = setNames(j,m),
                 scores = setNames(surfaces[[m]]$MSE[j],m))
  }
  m <- pick$used
  pair <- surfaces[[m]][pick$index[[m]], , drop = FALSE]
  source <- if (p$method == "auto" && is.infinite(pair$he)) "l2" else m
  fit <- predict_gewr_cached(p$banks[[source]]$cache, response,
                             list(hg = pair$hg, he = pair$he, valid = TRUE))
  assert(all(fit$status == "ok") && all(is.finite(fit$prediction)) &&
           all(is.finite(fit$coefficients)) && all(is.finite(fit$condition)),
         "Selected target failed numerical checks. No fallback fit was used.")
  colnames(fit$coefficients) <- colnames(p$X)
  rownames(fit$coefficients) <- rownames(p$X)[p$targets]
  names(fit$prediction) <- rownames(fit$coefficients)
  structure(c(fit, list(method = p$method, selection = pick, bandwidth = pair,
    surfaces = surfaces, min_ess = p$validation$min_ess, train = p$train, targets = p$targets,
    folds = p$folds, training_X = p$X[p$train,,drop=FALSE], training_y = response[p$train],
    cache = lapply(p$banks, function(b) if (!is.null(b)) gewr_cache_info(b$cache)))),
    class = "sfn_fit")
}
