# Internal boundary checks; never reorder, repair, or drop observations.
anova_real <- function(x) is.numeric(x) && !is.complex(x) && all(is.finite(x))

anova_distance_valid <- function(d, n) {
  is.matrix(d) && anova_real(d) && identical(dim(d), c(n, n)) &&
    all(d >= 0) && all(diag(d) == 0) && max(abs(d - t(d))) < 1e-10
}

validate_anova_inputs <- function(X, y, distances, validation, coords = NULL) {
  assert(is.matrix(X) && anova_real(X) && nrow(X) > 0L && ncol(X) > 0L &&
    anova_real(y) && is.null(dim(y)) && length(y) == nrow(X) &&
    is.list(distances) && all(c("geo", "elastic") %in% names(distances)),
    "Invalid ANOVA inputs: require a complete real design and response vector")
  n <- nrow(X)
  assert(all(vapply(distances[c("geo", "elastic")], anova_distance_valid,
    logical(1), n = n)), "Invalid ANOVA distance dimensions, symmetry or values")
  if (!is.null(coords)) assert(is.matrix(coords) && anova_real(coords) &&
    identical(dim(coords), c(n, 2L)), "Invalid ANOVA coordinates")
  labels <- Filter(Negate(is.null), c(list(rownames(X), names(y), rownames(coords)),
    lapply(distances[c("geo", "elastic")], rownames),
    lapply(distances[c("geo", "elastic")], colnames)))
  if (length(labels)) assert(all(vapply(labels, function(ids)
    !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids) &&
      identical(ids, labels[[1L]]), logical(1))), "ANOVA observation labels/order differ")
  assert(is.list(validation) && all(vapply(
    validation[c("min_ess", "ess_per_parameter", "rank_tolerance")],
    function(z) anova_real(z) && length(z) == 1L && z >= 0, logical(1))) &&
    length(validation$rank_tolerance) == 1L && validation$rank_tolerance > 0 &&
    validation$rank_tolerance < 1,
    "Invalid ANOVA support or rank controls")
  invisible(TRUE)
}

validate_anova_bandwidths <- function(hg, he, method = "GEWR") {
  valid <- function(h) is.numeric(h) && !is.complex(h) && length(h) == 1L &&
    !is.na(h) && h > 0
  assert(valid(hg) && valid(he), "Invalid ANOVA bandwidths")
  assert(length(method) == 1L && method %in% c("OLS", "GWR", "Elastic", "GEWR"),
    "Unknown ANOVA method")
  assert(!(method %in% c("OLS", "Elastic")) || is.infinite(hg),
    paste(method, "requires infinite geographic bandwidth"))
  assert(!(method %in% c("OLS", "GWR")) || is.infinite(he),
    paste(method, "requires infinite elastic bandwidth"))
  invisible(TRUE)
}

# Conditional smoother diagnostics for a completed full-sample fit. Bandwidth
# selection is not included in these effective degrees of freedom.
smoother_diagnostics <- function(X, y, distances, hg, he, validation) {
  validate_anova_inputs(X, y, distances, validation)
  validate_anova_bandwidths(hg, he)
  threshold <- max(validation$min_ess, validation$ess_per_parameter * ncol(X))
  fit <- gewr_smoother_cpp(X, y, distances$geo, distances$elastic,
                           hg, he, threshold, validation$rank_tolerance)
  for (name in c("prediction", "leverage", "row_ss", "ess", "condition"))
    fit[[name]] <- as.numeric(fit[[name]])
  assert(all(fit$status == "ok") && all(is.finite(fit$prediction)) &&
           all(is.finite(fit$leverage)) && all(is.finite(fit$row_ss)),
         "ANOVA requires every full-sample local fit to pass")
  n <- nrow(X)
  residual_df <- n - 2 * fit$trS + fit$trStS
  assert(is.finite(residual_df) && residual_df > 0,
         "Invalid conditional residual degrees of freedom")
  rss <- sum((y - fit$prediction)^2)
  list(fit = fit, RSS = rss, trS = fit$trS, trStS = fit$trStS,
       residual_df = residual_df, model_edf = n - residual_df,
       MS = rss / residual_df)
}

# ANOVA components on one identical sample, with response-selected bandwidths
# held fixed. These are descriptive; no F reference distribution is assumed.
anova_diagnostics <- function(X, y, distances, maps, validation) {
  methods <- c("OLS", "GWR", "Elastic", "GEWR")
  validate_anova_inputs(X, y, distances, validation)
  assert(all(methods %in% names(maps)), "Missing full-sample model maps")
  rows <- point_rows <- vector("list", length(methods))
  for (k in seq_along(methods)) {
    method <- methods[k]
    recorded <- maps[[method]]
    assert(isTRUE(recorded$tuning$valid) &&
             length(recorded$fit$prediction) == nrow(X) &&
             all(is.finite(recorded$fit$prediction)) &&
             length(recorded$fit$status) == nrow(X) &&
             all(recorded$fit$status == "ok"),
           paste("Invalid saved full-sample fit:", method))
    h <- recorded$tuning
    validate_anova_bandwidths(h$hg, h$he, method)
    out <- smoother_diagnostics(X, y, distances, h$hg, h$he, validation)
    assert(all(abs(out$fit$prediction - recorded$fit$prediction) <=
                 1e-9 * pmax(1, abs(recorded$fit$prediction))),
           paste("Smoother and saved predictions disagree:", method))
    rows[[k]] <- data.frame(method = method, n = nrow(X),
      hg = h$hg, he = h$he, RSS = out$RSS,
      trS = out$trS, trStS = out$trStS,
      model_edf = out$model_edf, residual_df = out$residual_df,
      MS = out$MS, median_ESS = stats::median(out$fit$ess),
      median_condition = stats::median(out$fit$condition))
    point_rows[[k]] <- data.frame(index = seq_len(nrow(X)), method = method,
      observed = y, fitted = out$fit$prediction,
      leverage = out$fit$leverage, smoother_row_ss = out$fit$row_ss,
      ess = out$fit$ess, condition = out$fit$condition)
  }
  models <- do.call(rbind, rows)
  comparisons <- data.frame(
    reference = c("OLS", "OLS", "OLS", "GWR", "Elastic"),
    candidate = c("GWR", "Elastic", "GEWR", "GEWR", "GEWR"))
  a <- match(comparisons$reference, models$method)
  b <- match(comparisons$candidate, models$method)
  comparisons$reference_RSS <- models$RSS[a]
  comparisons$candidate_RSS <- models$RSS[b]
  comparisons$RSS_reduction <- models$RSS[a] - models$RSS[b]
  comparisons$model_edf_increment <- models$model_edf[b] - models$model_edf[a]
  comparisons$MS_increment <- ifelse(comparisons$model_edf_increment > 0,
    comparisons$RSS_reduction / comparisons$model_edf_increment, NA_real_)
  comparisons$candidate_MS <- models$MS[b]
  list(models = models, comparisons = comparisons,
       points = do.call(rbind, point_rows))
}
