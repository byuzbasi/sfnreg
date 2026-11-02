# Deterministic geographic recursive bisection: contiguous rectangular blocks,
# approximately equal counts, constructed without y or functional observations.
spatial_blocks <- function(coords, k) {
  assert(k >= 2 && nrow(coords) >= 2 * k, "Too few observations for spatial blocks")
  groups <- rep(1L, nrow(coords))
  while (max(groups) < k) {
    sizes <- table(groups)
    target <- as.integer(names(sizes)[which.max(sizes)])
    ids <- which(groups == target)
    axis <- which.max(apply(coords[ids, , drop = FALSE], 2, function(x) diff(range(x))))
    order_ids <- ids[order(coords[ids, axis], coords[ids, 3 - axis], ids)]
    groups[tail(order_ids, length(ids) %/% 2)] <- max(groups) + 1L
  }
  groups
}

bandwidth_grid <- function(d, validation) {
  vals <- d[upper.tri(d) & is.finite(d) & d > 1e-12]
  if (!length(vals)) return(Inf)
  endpoints <- as.numeric(stats::quantile(vals, validation$grid_quantiles, names = FALSE))
  unique(c(exp(seq(log(endpoints[1]), log(endpoints[2]), length.out = validation$grid_size)), Inf))
}

candidate_grid <- function(dg, de, method, validation) {
  hg <- if (method %in% c("OLS", "Elastic")) Inf else bandwidth_grid(dg, validation)
  he <- if (method %in% c("OLS", "GWR")) Inf else bandwidth_grid(de, validation)
  expand.grid(hg = hg, he = he)
}

tune_bandwidth <- function(X, y, dg, de, coords, train, method, validation, heartbeat = function() NULL) {
  inner <- spatial_blocks(coords[train, , drop = FALSE], validation$inner_folds)
  # Both bandwidth candidate ranges and scoring use outer-training observations only.
  grid <- candidate_grid(dg[train, train], de[train, train], method, validation)
  evaluate <- function(grid) {
    rows <- lapply(seq_len(nrow(grid)), function(g) {
      pred <- rep(NA_real_, length(train))
      status <- rep("insufficient_training", length(train))
      ess <- rep(NA_real_, length(train))
      training_n <- integer(length(train))
      for (fold in sort(unique(inner))) {
        hold <- which(inner == fold)
        fitids <- train[inner != fold]
        if (validation$buffer_km > 0) {
          fitids <- fitids[apply(dg[fitids, train[hold], drop = FALSE], 1, min) > validation$buffer_km]
        }
        training_n[hold] <- length(fitids)
        if (length(fitids) >= ncol(X)) {
          fit <- predict_local(X, y, dg, de, fitids, train[hold],
                               grid$hg[g], grid$he[g], validation)
          pred[hold] <- fit$prediction
          status[hold] <- as.character(fit$status)
          ess[hold] <- fit$ess
        }
      }
      heartbeat()
      failed <- !is.finite(pred)
      known <- c("low_ess", "rank_deficient", "insufficient_training", "invalid_weights")
      # Counts refer to failed held-out predictions, with mutually exclusive reasons.
      # These diagnostics do not enter MSE calculation or bandwidth selection.
      data.frame(hg = grid$hg[g], he = grid$he[g],
        MSE = if (all(is.finite(pred))) mean((y[train] - pred)^2) else Inf,
        failures = sum(failed),
        failure_low_ess = sum(failed & status == "low_ess"),
        failure_rank_deficient = sum(failed & status == "rank_deficient"),
        failure_insufficient_training = sum(failed & status == "insufficient_training"),
        failure_invalid_weights = sum(failed & status == "invalid_weights"),
        failure_other = sum(failed & !status %in% known),
        min_training_n = min(training_n),
        min_ess = if (any(is.finite(ess))) min(ess[is.finite(ess)]) else NA_real_)
    })
    do.call(rbind, rows)
  }
  surface <- evaluate(grid)
  choose <- function(s) {
    # Exact ties prefer less localization; no forced finite GEWR bandwidths.
    s[order(s$MSE, -(is.infinite(s$hg) + is.infinite(s$he)), -s$hg, -s$he), ][1, ]
  }
  for (iteration in seq_len(validation$grid_expansions)) {
    best <- choose(surface)
    extra_g <- extra_e <- numeric()
    for (dim in c("hg", "he")) {
      finite <- sort(unique(surface[[dim]][is.finite(surface[[dim]])]))
      b <- best[[dim]]
      extra <- if (length(finite) && is.finite(b)) {
        c(if (b == min(finite)) b / 2, if (b == max(finite)) b * 2)
      } else numeric()
      if (dim == "hg") extra_g <- extra else extra_e <- extra
    }
    if (!length(extra_g) && !length(extra_e)) break
    added <- rbind(if (length(extra_g)) expand.grid(hg = extra_g, he = unique(surface$he)),
                   if (length(extra_e)) expand.grid(hg = unique(surface$hg), he = extra_e))
    surface <- rbind(surface, evaluate(added))
  }
  best <- choose(surface)
  list(hg = best$hg, he = best$he, score = best$MSE, valid = is.finite(best$MSE), surface = surface,
       inner_folds = data.frame(index = train, fold = inner))
}

target_supported_bandwidth <- function(tuned, dg, de, train, targets, validation, p) {
  if (!isTRUE(validation$target_ess_check)) return(tuned)
  assert(length(train) > 0L && length(targets) > 0L &&
    all(dim(dg) == dim(de)) && nrow(dg) >= max(c(train, targets)),
    "Invalid target-support distances or indices")
  assert(length(p) == 1L && is.finite(p) && p > 0, "Invalid design width for target support")
  threshold <- max(validation$min_ess, validation$ess_per_parameter * p)
  surface <- tuned$surface
  outer_min <- rep(NA_real_, nrow(surface))
  eligible <- rep(FALSE, nrow(surface))
  for (k in which(is.finite(surface$MSE))) {
    local_ess <- vapply(targets, function(i) {
      w <- kernel_weights(dg[i, train], de[i, train], surface$hg[k], surface$he[k])
      squared <- sum(w^2)
      if (!is.finite(squared) || squared <= 0) return(0)
      sum(w)^2 / squared
    }, numeric(1))
    outer_min[k] <- min(local_ess)
    eligible[k] <- all(local_ess + 1e-10 >= threshold)
  }
  assert(any(eligible), "No inner-valid bandwidth supports every held-out target at the ESS threshold")
  choices <- which(eligible)
  best <- choices[order(surface$MSE[choices],
    -(is.infinite(surface$hg[choices]) + is.infinite(surface$he[choices])),
    -surface$hg[choices], -surface$he[choices])][1L]
  tuned$hg <- surface$hg[best]; tuned$he <- surface$he[best]
  tuned$score <- surface$MSE[best]; tuned$valid <- TRUE
  tuned$surface$outer_min_ess <- outer_min
  tuned$surface$outer_supported <- eligible
  tuned$target_support <- list(threshold=threshold, inner_valid=sum(is.finite(surface$MSE)),
    outer_supported=sum(eligible), selected_min_ess=outer_min[best])
  tuned
}

nested_cv <- function(X, y, distances, coords, validation, heartbeat = function() NULL,
                      methods = c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF")) {
  outer <- spatial_blocks(coords, validation$outer_folds)
  results <- list(); surfaces <- list(); bands <- list(); inner_records <- list()
  for (method in methods) {
    de <- switch(method, GeoL2 = distances$l2, GeoSRSF = distances$srsf, distances$elastic)
    tuning_method <- if (method %in% c("GeoL2", "GeoSRSF")) "GEWR" else method
    for (fold in sort(unique(outer))) {
      test <- which(outer == fold); train <- which(outer != fold)
      if (validation$buffer_km > 0) train <- train[apply(distances$geo[train, test, drop = FALSE], 1, min) > validation$buffer_km]
      assert(length(train) >= 2 * validation$inner_folds, "Buffer leaves too few training counties")
      tuned <- tune_bandwidth(X, y, distances$geo, de, coords, train, tuning_method, validation, heartbeat)
      if (isTRUE(validation$target_ess_check))
        tuned <- target_supported_bandwidth(tuned, distances$geo, de, train, test, validation, ncol(X))
      fit <- predict_local(X, y, distances$geo, de, train, test, tuned$hg, tuned$he, validation)
      if (!tuned$valid) { fit$prediction[] <- NA_real_; fit$status[] <- "no_valid_bandwidth" }
      label <- paste(method, fold, sep = "_")
      results[[label]] <- data.frame(index = test, method = method, fold = fold, observed = y[test],
        prediction = fit$prediction, ess = fit$ess, condition = fit$condition, status = fit$status)
      surfaces[[label]] <- cbind(method = method, fold = fold, tuned$surface)
      bands[[label]] <- data.frame(method = method, fold = fold, hg = tuned$hg, he = tuned$he,
        inner_MSE = tuned$score, training_n = length(train), test_n = length(test), valid = tuned$valid)
      if (isTRUE(validation$target_ess_check))
        bands[[label]] <- cbind(bands[[label]],
          outer_min_ess=tuned$target_support$selected_min_ess,
          outer_supported_candidates=tuned$target_support$outer_supported,
          inner_valid_candidates=tuned$target_support$inner_valid)
      inner_records[[label]] <- cbind(method = method, outer_fold = fold, tuned$inner_folds)
      heartbeat()
    }
  }
  predictions <- do.call(rbind, results)
  metrics <- do.call(rbind, lapply(split(predictions, predictions$method), function(d)
    cbind(method = d$method[1], prediction_metrics(d$observed, d$prediction))))
  list(predictions = predictions, metrics = metrics, bandwidths = do.call(rbind, bands),
       surfaces = do.call(rbind, surfaces), inner_folds = do.call(rbind, inner_records), outer_folds = outer)
}

full_local_maps <- function(X, y, distances, coords, validation, heartbeat = function() NULL) {
  results <- list()
  for (method in c("OLS", "GWR", "Elastic", "GEWR")) {
    ids <- seq_len(nrow(X))
    tuned <- tune_bandwidth(X, y, distances$geo, distances$elastic, coords, ids, method, validation, heartbeat)
    if (isTRUE(validation$target_ess_check))
      tuned <- target_supported_bandwidth(tuned, distances$geo, distances$elastic,
        ids, ids, validation, ncol(X))
    fit <- predict_local(X, y, distances$geo, distances$elastic, ids, ids, tuned$hg, tuned$he, validation)
    if (!tuned$valid) { fit$coefficients[,] <- NA_real_; fit$status[] <- "no_valid_bandwidth" }
    results[[method]] <- list(fit = fit, tuning = tuned)
  }
  results
}
