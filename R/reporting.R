report_method_dictionary <- function() {
  data.frame(
    method_id = c("OLS", "GWR", "Elastic", "GEWR", "GeoL2", "GeoSRSF", "GeoTV"),
    label = c("Global OLS", "GWR", "Elastic-only weighted regression", "GEWR - proposed method",
      "Geography + curve-L2 - control", "Geography + unaligned SRSF-L2 - control", "Geography + sqrt-TV - control"),
    plot_label = c("Global OLS", "GWR", "Elastic-only", "GEWR\n(proposed)",
      "Geography +\ncurve-L2\n(control)", "Geography +\nunaligned SRSF-L2\n(control)",
      "Geography +\nsqrt-TV\n(control)"),
    role = c(rep("Primary comparator", 3), "Proposed method", rep("Study-defined control", 3)),
    functional_distance = c("None", "None", rep("Elastic amplitude distance between aligned, unnormalized SRSFs", 2),
      "L2 distance between smoothed curves", "L2 distance between SRSFs without alignment",
      "Absolute difference of sampled-SRSF norms; approximates sqrt(total variation) difference"),
    he_meaning = c("Unused (infinity)", "Unused (infinity)", "Elastic-distance bandwidth", "Elastic-distance bandwidth",
      "Curve-L2 bandwidth", "Unaligned SRSF-L2 bandwidth", "sqrt-TV summary-distance bandwidth"),
    stringsAsFactors = FALSE)
}

report_method_labels <- function(ids, plot = FALSE, strict = TRUE) {
  dictionary <- report_method_dictionary()
  at <- match(as.character(ids), dictionary$method_id)
  if (strict) assert(all(!is.na(at)), "Unknown report method identifier")
  out <- as.character(ids)
  out[!is.na(at)] <- dictionary[[if (plot) "plot_label" else "label"]][at[!is.na(at)]]
  out
}

report_method_table <- function(data) {
  # Render a copy; machine-readable columns and stored method IDs are unchanged.
  if (all(c("method", "he") %in% names(data)))
    data$he_meaning <- report_method_dictionary()$he_meaning[match(data$method, report_method_dictionary()$method_id)]
  for (name in intersect(c("method", "comparator"), names(data)))
    data[[name]] <- report_method_labels(data[[name]], strict = FALSE)
  data
}

shape_design_diagnostics <- function(base, distances, curves, outer_folds) {
  n <- nrow(base$X)
  assert(length(outer_folds)==n && all(dim(distances$geo)==c(n,n)) &&
    all(dim(distances$elastic)==c(n,n)), "Shape design diagnostic dimensions differ")
  pairs <- upper.tri(distances$geo)
  g <- base$fields$geography; e <- base$fields$elastic
  gap <- function(x) as.matrix(stats::dist(x))[pairs]
  tv <- simulation_tv_distance(curves)$distance[pairs]
  spearman <- function(a,b) stats::cor(a,b,method="spearman")
  associations <- data.frame(
    diagnostic=c("geographic_distance_vs_geographic_field_gap",
      "elastic_distance_vs_shape_field_gap", "elastic_distance_vs_root_tv_gap",
      "elastic_distance_vs_log_amplitude_gap",
      "geographic_distance_vs_shape_field_gap", "elastic_distance_vs_geographic_field_gap",
      "geographic_field_vs_shape_field"),
    value=c(spearman(distances$geo[pairs],gap(g)),
      spearman(distances$elastic[pairs],gap(e)),
      spearman(distances$elastic[pairs],tv),
      spearman(distances$elastic[pairs],gap(log(base$amplitude))),
      spearman(distances$geo[pairs],gap(e)),
      spearman(distances$elastic[pairs],gap(g)),
      stats::cor(g,e)),
    units=c(rep("dependent county pairs",6L),"counties"),
    n=c(rep(sum(pairs),6L),n))
  raw <- g+e+0.5*g*e
  components <- data.frame(component=c("geography","shape","interaction","joint"),
    sd=c(stats::sd(g/stats::sd(raw)),stats::sd(e/stats::sd(raw)),
      stats::sd(0.5*g*e/stats::sd(raw)),stats::sd(base$fields$joint)))
  folds <- do.call(rbind,lapply(sort(unique(outer_folds)),function(f) {
    test <- which(outer_folds==f); train <- which(outer_folds!=f)
    nearest <- apply(distances$geo[test,train,drop=FALSE],1,min)
    data.frame(fold=f,test_n=length(test),training_n=length(train),
      min_nearest_geo=min(nearest),median_nearest_geo=stats::median(nearest),
      max_nearest_geo=max(nearest),
      train_geographic_field_min=min(g[train]),train_geographic_field_max=max(g[train]),
      test_geographic_field_min=min(g[test]),test_geographic_field_max=max(g[test]),
      train_shape_field_min=min(e[train]),train_shape_field_max=max(e[train]),
      test_shape_field_min=min(e[test]),test_shape_field_max=max(e[test]))
  }))
  list(associations=associations,components=components,folds=folds)
}

report_plot <- function(plot, path, width=8, height=5) {
  ggplot2::ggsave(path,plot,width=width,height=height,dpi=160,bg="white")
}

write_table_html <- function(data, path, caption) {
  data <- report_method_table(data)
  table<-knitr::kable(data,format="html",digits=4,caption=caption,escape=TRUE,row.names=FALSE)
  table<-kableExtra::kable_styling(table,bootstrap_options=c("striped","condensed"),full_width=FALSE)
  writeLines(paste0("<!doctype html><html><meta charset='utf-8'><title>",caption,
    "</title><body><p>Generated from a checksum-verified run. Smoke results are descriptive only; no inferential claims.</p>",
    as.character(table),"</body></html>"),path)
}

report_simulation <- function(run_path, output) {
  meta<-jsonlite::read_json(file.path(run_path,"run.json"),simplifyVector=TRUE)
  label<-if(meta$config$execution_mode=="smoke") "SMOKE TEST: execution check; no scientific inference" else "Spatially blocked outer validation"
  metrics<-utils::read.csv(file.path(run_path,"simulation_metrics.csv"))
  groups<-split(metrics,interaction(metrics$n,metrics$scenario,metrics$error,metrics$method,drop=TRUE))
  summary<-do.call(rbind,lapply(groups,function(d) {
    data.frame(n=d$n[1],scenario=d$scenario[1],error=d$error[1],method=d$method[1],
      replications=nrow(d),failed_replications=sum(d$failures>0),
      mean_RMSE=if(all(is.finite(d$RMSE))) mean(d$RMSE) else NA_real_,
      MCSE_RMSE=if(nrow(d)>1 && all(is.finite(d$RMSE))) stats::sd(d$RMSE)/sqrt(nrow(d)) else NA_real_,
      mean_MAE=if(all(is.finite(d$MAE))) mean(d$MAE) else NA_real_,
      mean_R2=if(all(is.finite(d$R2))) mean(d$R2) else NA_real_)
  }))
  write_csv(summary,file.path(output,"simulation_summary.csv"))
  write_table_html(summary,file.path(output,"simulation_summary.html"),"Simulation performance and Monte Carlo uncertainty")
  reference<-metrics[metrics$method=="GEWR",c("n","replication","scenario","error","RMSE")]
  names(reference)[5]<-"GEWR_RMSE"
  paired<-merge(metrics,reference,by=c("n","replication","scenario","error"))
  paired$RMSE_GEWR_minus_comparator<-paired$GEWR_RMSE-paired$RMSE
  write_csv(paired,file.path(output,"paired_comparisons.csv"))
  paired_summary<-do.call(rbind,lapply(split(paired,interaction(paired$n,paired$scenario,paired$error,paired$method,drop=TRUE)),function(d) {
    x<-d$RMSE_GEWR_minus_comparator
    data.frame(n=d$n[1],scenario=d$scenario[1],error=d$error[1],comparator=d$method[1],
      mean_difference=if(all(is.finite(x)))mean(x) else NA_real_,
      MCSE=if(length(x)>1 && all(is.finite(x)))sd(x)/sqrt(length(x)) else NA_real_,
      valid_pairs=sum(is.finite(x)),expected_pairs=length(x))
  }))
  write_csv(paired_summary,file.path(output,"paired_summary.csv"))
  p<-ggplot2::ggplot(summary,ggplot2::aes(y=method,x=mean_RMSE,colour=method))+
    ggplot2::scale_y_discrete(labels=function(x) report_method_labels(x, plot=TRUE))+
    ggplot2::geom_point()+ggplot2::facet_grid(error+n~scenario,scales="free_x")+
    ggplot2::theme_bw()+ggplot2::theme(legend.position="none")+
    ggplot2::labs(y=NULL,x="Mean outer-block RMSE",title="GEWR simulation",subtitle=label)
  report_plot(p,file.path(output,"simulation_rmse.png"),12,7)
}

simulation_diagnostic_tables <- function(values) {
  bind <- function(name) do.call(rbind, lapply(values, function(v) {
    d <- v$cv[[name]]
    d <- d[, setdiff(names(d), names(v$task)), drop = FALSE]
    cbind(v$task[rep(1L, nrow(d)), , drop = FALSE], d)
  }))
  tables <- setNames(lapply(c("metrics", "predictions", "bandwidths", "surfaces", "inner_folds"),
                           bind), c("metrics", "predictions", "bandwidths", "surfaces", "inner_folds"))
  keys <- c("grid", "n", "replication", "scenario", "error")
  metrics <- tables$metrics
  ref <- metrics[metrics$method == "GEWR", c(keys, "RMSE", "MAE")]
  names(ref)[match(c("RMSE", "MAE"), names(ref))] <- c("GEWR_RMSE", "GEWR_MAE")
  paired <- merge(metrics, ref, by = keys)
  paired$RMSE_GEWR_minus_comparator <- paired$GEWR_RMSE - paired$RMSE
  paired$MAE_GEWR_minus_comparator <- paired$GEWR_MAE - paired$MAE
  names(paired)[names(paired) == "method"] <- "comparator"
  tables$paired_comparisons <- paired
  group_cols <- c(keys, "method", "fold")
  surface <- unique(tables$surfaces)
  groups <- do.call(interaction, c(surface[group_cols], list(drop = TRUE)))
  tables$candidate_diagnostics <- do.call(rbind, lapply(split(surface, groups), function(d) {
    cbind(d[1, group_cols], data.frame(candidates = nrow(d), valid_candidates = sum(is.finite(d$MSE)),
      invalid_fraction = mean(!is.finite(d$MSE)),
      low_ess_candidates = sum(d$failure_low_ess > 0),
      rank_deficient_candidates = sum(d$failure_rank_deficient > 0),
      insufficient_training_candidates = sum(d$failure_insufficient_training > 0),
      other_failure_candidates = sum(d$failure_invalid_weights + d$failure_other > 0),
      min_inner_training_n = min(d$min_training_n)))
  }))
  pred <- tables$predictions
  groups <- do.call(interaction, c(pred[group_cols], list(drop = TRUE)))
  tables$selected_neighbourhoods <- do.call(rbind, lapply(split(pred, groups), function(d) {
    cbind(d[1, group_cols], data.frame(test_n = nrow(d), min_ess = min(d$ess),
      median_ess = stats::median(d$ess), max_condition = max(d$condition),
      failed_predictions = sum(!is.finite(d$prediction))))
  }))
  tables$outer_folds <- do.call(rbind, lapply(values, function(v)
    cbind(v$task[rep(1L, length(v$cv$outer_folds)), , drop = FALSE],
          index = seq_along(v$cv$outer_folds), fold = v$cv$outer_folds)))
  lapply(tables, function(d) { rownames(d) <- NULL; d })
}

report_simulation_diagnostic <- function(tables, output) {
  for (name in names(tables)) write_csv(tables[[name]], file.path(output, paste0(name, ".csv")), replace = TRUE)
  write_table_html(tables$metrics, file.path(output, "metrics.html"),
                   "Fixed-data SMOKE diagnostic: one replication; no inference")
  write_table_html(tables$paired_comparisons, file.path(output, "paired_comparisons.html"),
                   "GEWR minus comparator: negative error differences favour GEWR")
  write_table_html(tables$candidate_diagnostics, file.path(output, "candidate_diagnostics.html"),
                   "Inner-CV candidate failures; numerical thresholds unchanged")
  write_table_html(merge(tables$bandwidths, tables$selected_neighbourhoods,
                         by = c("grid", "n", "replication", "scenario", "error", "method", "fold", "test_n")),
                   file.path(output, "selected_neighbourhoods.html"),
                   "Selected bandwidths and held-out neighbourhood diagnostics")
  metrics <- tables$metrics
  metrics$method <- factor(metrics$method, rev(report_method_dictionary()$method_id))
  p <- ggplot2::ggplot(metrics, ggplot2::aes(RMSE, method, colour = grid, shape = grid)) +
    ggplot2::scale_y_discrete(labels=function(x) report_method_labels(x, plot=TRUE)) +
    ggplot2::geom_point() +
    ggplot2::facet_grid(error ~ scenario, scales = "free_x") + ggplot2::theme_bw() +
    ggplot2::labs(y = NULL, x = "Pooled outer-block RMSE", colour = "Bandwidth grid", shape = "Bandwidth grid",
      title = "Fixed-data smoke comparison",
      subtitle = sprintf("n = %d; one replication; identical spatial folds", unique(metrics$n)),
      caption = if (all(metrics$grid == "dense"))
        "Dense: 8 finite values, up to 2 boundary expansions, plus infinity."
      else "Coarse: 2 finite values, no expansion. Dense: 8 finite values, up to 2 boundary expansions. Both include infinity.")
  report_plot(p, file.path(output, "rmse_comparison.png"), 16, 8)
  pairs <- tables$paired_comparisons
  pairs <- pairs[pairs$comparator != "GEWR", ]
  pairs$comparator <- factor(pairs$comparator,rev(report_method_dictionary()$method_id))
  p <- ggplot2::ggplot(pairs, ggplot2::aes(RMSE_GEWR_minus_comparator, comparator, colour = grid, shape = grid)) +
    ggplot2::scale_y_discrete(labels=function(x) report_method_labels(x, plot=TRUE)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50") +
    ggplot2::geom_point() +
    ggplot2::facet_grid(error ~ scenario, scales = "free_x") + ggplot2::theme_bw() +
    ggplot2::labs(y = NULL, x = "GEWR RMSE minus comparator RMSE", title = "Predictive differences in one smoke dataset",
      subtitle = "Negative values favour GEWR; no confidence intervals or significance claims")
  report_plot(p, file.path(output, "paired_rmse.png"), 16, 8)
  surface <- tables$surfaces[tables$surfaces$method %in% c("GEWR", "GeoTV"), ]
  surface <- unique(surface)
  groups <- split(surface, interaction(surface$scenario, surface$error, drop = TRUE))
  for (d in groups) {
    label <- function(x) factor(x, levels = sort(unique(x)),
                                labels = format(signif(sort(unique(x)), 3), trim = TRUE))
    d$hg_label <- label(d$hg); d$he_label <- label(d$he)
    d$score <- ifelse(is.finite(d$MSE), d$MSE, NA_real_)
    d$failure <- ifelse(d$failure_rank_deficient > 0, "Rank deficiency",
      ifelse(d$failure_low_ess > 0, "Low ESS", "Other failure"))
    p <- ggplot2::ggplot(d, ggplot2::aes(hg_label, he_label)) +
      ggplot2::geom_tile(ggplot2::aes(fill = score)) +
      ggplot2::geom_point(data = d[!is.finite(d$MSE), ], ggplot2::aes(shape = failure), size = 1.2) +
      ggplot2::facet_wrap(~ grid + method + fold, scales = "free", ncol = 3,
        labeller=ggplot2::labeller(method=function(x) report_method_labels(x, plot=TRUE))) +
      ggplot2::scale_fill_viridis_c(na.value = "grey85") +
      ggplot2::scale_shape_manual(values = c("Low ESS" = 4, "Rank deficiency" = 8, "Other failure" = 3)) +
      ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, size = 6),
                                        axis.text.y = ggplot2::element_text(size = 6)) +
      ggplot2::labs(x = "Geographic bandwidth (unit-square distance)", y = "Functional bandwidth: elastic distance or sqrt-TV summary",
        fill = "Inner MSE", shape = "Invalid candidate", title = paste("Smoke CV surfaces:", d$scenario[1], d$error[1]),
        subtitle = "Discrete candidate axes include infinity; panels are separate outer training folds",
        caption = "Gray crosses: candidates rejected at the unchanged ESS threshold. Empty cells: combinations not evaluated.")
    report_plot(p, file.path(output, paste0("cv_surface-", d$scenario[1], "-", d$error[1], ".png")), 13, 12)
  }
}

report_shape_geometry <- function(input, tables, output) {
  for (name in names(tables)) write_csv(tables[[name]], file.path(output, paste0(name, ".csv")), replace = TRUE)
  write_table_html(tables$geometry_summary, file.path(output, "geometry_summary.html"),
                   "Shape geometry: phase-only versus shape-only distances in 12 fixed curves")
  write_table_html(tables$geometry_features, file.path(output, "geometry_features.html"),
                   "True total variation and SRSF-based estimated total variation")
  curves <- do.call(rbind, lapply(names(input$curves), function(name) {
    x <- input$curves[[name]]
    do.call(rbind, lapply(seq_len(ncol(x$f)), function(i)
      data.frame(representation = name, index = i, time = x$time, f = x$f[, i], q = x$q[, i],
        shape = input$parameters$shape[i], amplitude = input$parameters$amplitude[i],
        phase = input$parameters$phase[i])))
  }))
  write_csv(curves, file.path(output, "geometry_curves.csv"), replace = TRUE)
  monthly <- data.frame(index = rep(seq_len(ncol(input$monthly)), each = nrow(input$monthly)),
    month = rep(seq_len(nrow(input$monthly)), ncol(input$monthly)),
    latent = as.vector(input$latent_monthly), observed = as.vector(input$monthly))
  write_csv(monthly, file.path(output, "geometry_monthly.csv"), replace = TRUE)
  p <- ggplot2::ggplot(curves, ggplot2::aes(time, f, colour = factor(shape), group = index)) +
    ggplot2::geom_line() + ggplot2::facet_grid(representation ~ amplitude + phase, labeller = "label_both") +
    ggplot2::theme_bw() + ggplot2::labs(x = "Normalized time", y = "Curve value", colour = "Shape parameter",
      title = "Two-peak shape control", subtitle = "Same amplitude: equal true total variation, different relative peak heights",
      caption = "Analytic, smoothed noiseless and smoothed noisy representations; 36 monthly observations, 101-point diagnostic grid.")
  report_plot(p, file.path(output, "geometry_curves.png"), 13, 8)
  pairs <- tables$geometry_pairs
  pairs <- pairs[pairs$kind %in% c("phase_only", "shape_only"), ]
  pairs$position <- ave(seq_len(nrow(pairs)), interaction(pairs$representation, pairs$kind),
                        FUN = function(x) seq(-0.12, 0.12, length.out = length(x))) +
    ifelse(pairs$kind == "phase_only", 1, 2)
  p <- ggplot2::ggplot(pairs, ggplot2::aes(position, elastic, colour = kind)) +
    ggplot2::geom_point() + ggplot2::facet_wrap(~ representation) + ggplot2::theme_bw() +
    ggplot2::scale_x_continuous(breaks = 1:2, labels = c("Phase only", "Shape only")) +
    ggplot2::labs(x = NULL, y = "Elastic distance", colour = "Pair type",
      title = "Does elastic alignment separate timing from shape?",
      subtitle = "Gate: phase-only median < shape-only median for analytic and smoothed noiseless curves",
      caption = "6 phase-only and 12 shape-only pairs per representation; pairs are dependent. No significance test.")
  report_plot(p, file.path(output, "geometry_separation.png"), 11, 5)
}

report_shape_recovery <- function(values, output) {
  recovery <- do.call(rbind, lapply(values, function(v)
    cbind(v$task[rep(1L, nrow(v$recovery)), , drop = FALSE], v$recovery)))
  write_table_html(recovery, file.path(output, "coefficient_recovery.html"),
                   "Descriptive full-sample coefficient recovery: one shape-smoke replication")
  recovery$method <- factor(recovery$method,rev(report_method_dictionary()$method_id))
  p <- ggplot2::ggplot(recovery[recovery$term == "x1", ],
    ggplot2::aes(coefficient_RMSE, method)) + ggplot2::geom_point() +
    ggplot2::scale_y_discrete(labels=function(x) report_method_labels(x, plot=TRUE)) +
    ggplot2::facet_grid(error ~ scenario, scales = "free_x") + ggplot2::theme_bw() +
    ggplot2::labs(y = NULL, x = "Slope x1 recovery RMSE", title = "Coefficient recovery in the shape smoke",
      subtitle = "n = 96; one replication; coefficients fitted on all observations with blocked bandwidth selection")
  report_plot(p, file.path(output, "coefficient_recovery.png"), 16, 8)
}

shape_smoke_table_equal <- function(saved, expected, name) {
  # interaction()/split() order method names differently under C and C.UTF-8.
  # Only align the two grouped diagnostics; values and group inventories must match.
  if (name %in% c("candidate_diagnostics", "selected_neighbourhoods")) {
    keys <- c("grid", "n", "replication", "scenario", "error", "method", "fold")
    if (!all(keys %in% names(saved)) || !all(keys %in% names(expected)) ||
        nrow(saved) != nrow(expected)) return(FALSE)
    key <- function(d) do.call(paste, c(d[keys], list(sep="\r")))
    left <- key(saved); right <- key(expected)
    if (anyDuplicated(left) || anyDuplicated(right) || !setequal(left, right)) return(FALSE)
    saved <- saved[match(right, left), , drop=FALSE]
  }
  isTRUE(all.equal(saved, expected, tolerance=1e-9, check.attributes=FALSE))
}

read_shape_smoke_report <- function(run_path) {
  verify_manifest(run_path)
  meta <- jsonlite::read_json(file.path(run_path, "run.json"), simplifyVector=TRUE)
  marker <- jsonlite::read_json(file.path(run_path, "COMPLETED"), simplifyVector=TRUE)
  gate <- jsonlite::read_json(file.path(run_path, "validation.json"), simplifyVector=TRUE)
  config_path <- if (meta$config$protocol_version %in%
    c("gewr-shape-smoke-repeat-v1", "gewr-shape-balanced-smoke-v1"))
    file.path(run_path, "config.yml") else "config/simulation-shape-smoke-v1.yml"
  cfg <- yaml::read_yaml(config_path)
  assert(identical(meta$config$kind, "simulation_shape_smoke") &&
    identical(meta$signature, object_hash(list(config=cfg, inputs=NULL, code=meta$code, software=meta$software))) &&
    identical(marker$manifest_sha256, sha256(file.path(run_path, "manifest.csv"))), "Shape report source signature mismatch")
  assert(isTRUE(gate$complete) && isTRUE(gate$smoke_96_executed) &&
    identical(gate$geometry_gate, "PASS") && identical(gate$technical_gate, "PASS"), "Shape report gates did not pass")
  tasks <- shape_smoke_tasks(cfg)
  paths <- file.path(run_path, "tasks", sprintf("task-%05d.rds", seq_len(nrow(tasks))))
  assert(nrow(tasks)==8L && length(list.files(file.path(run_path,"tasks"),"[.]rds$"))==8L,
    "Shape report task inventory mismatch")
  base <- read_shard(file.path(run_path,"base.rds"), meta$signature)$base
  assert(identical(base$seed, task_seed(cfg$seed, 96L, shape_smoke_replication(cfg))),
    "Shape report replication seed mismatch")
  methods <- report_method_dictionary()$method_id
  values <- lapply(seq_along(paths), function(k) {
    v <- read_shard(paths[k], meta$signature)
    assert(!is.null(v) && identical(v$task, tasks[k,,drop=FALSE]) && validate_cv_result(v,96L,7L) &&
      setequal(v$cv$metrics$method, methods) && setequal(names(v$maps), methods) &&
      identical(v$seed,base$seed), "Shape report task content mismatch")
    response <- simulation_response(base, v$task$scenario, v$task$error, cfg)
    for (method in methods) {
      p <- v$cv$predictions[v$cv$predictions$method==method,]
      assert(nrow(p)==96L && all(p$observed==response$y[p$index]) &&
        all(p$fold==v$cv$outer_folds[p$index]), "Shape report prediction rows mismatch")
      calculated <- prediction_metrics(p$observed,p$prediction)
      recorded <- v$cv$metrics[v$cv$metrics$method==method,names(calculated)]
      assert(isTRUE(all.equal(calculated,recorded,tolerance=1e-10,check.attributes=FALSE)), "Shape report prediction metrics mismatch")
      fit <- v$maps[[method]]$fit
      assert(identical(dim(fit$coefficients),dim(response$beta)), "Shape report coefficient dimensions mismatch")
      delta <- fit$coefficients-response$beta
      expected <- c(sqrt(mean(delta^2)),sqrt(colMeans(delta^2)))
      r <- v$recovery[v$recovery$method==method,]
      assert(identical(r$term,c("all_coefficients",colnames(base$X))) &&
        isTRUE(all.equal(r$coefficient_RMSE,unname(expected),tolerance=1e-10)) &&
        all(r$failed_locations==sum(fit$status!="ok")), "Shape report coefficient recovery mismatch")
    }
    v
  })
  tables <- simulation_diagnostic_tables(values)
  tables$coefficient_recovery <- do.call(rbind,lapply(values,function(v)
    cbind(v$task[rep(1L,nrow(v$recovery)),,drop=FALSE],v$recovery)))
  for (name in names(tables)) {
    saved <- utils::read.csv(file.path(run_path,paste0(name,".csv")))
    assert(shape_smoke_table_equal(saved, tables[[name]], name),
      paste("Shape report aggregate mismatch:",name))
  }
  geometry <- list(geometry_summary=utils::read.csv(file.path(run_path,"geometry_summary.csv")))
  expected_gate <- shape_smoke_gate(geometry, values)
  assert(identical(jsonlite::toJSON(gate,auto_unbox=TRUE,null="null"),
    jsonlite::toJSON(expected_gate,auto_unbox=TRUE,null="null")), "Shape report gate content mismatch")
  list(values=values,tables=tables,geometry=geometry,gate=gate,
       replication=shape_smoke_replication(cfg),seed=base$seed)
}

report_shape_smoke <- function(source, output) {
  tables <- source$tables
  report_simulation_diagnostic(tables,output)
  report_shape_recovery(source$values,output)
  dictionary <- report_method_dictionary()
  write_csv(dictionary,file.path(output,"method_dictionary.csv"))
  write_table_html(dictionary[,setdiff(names(dictionary),"plot_label")],file.path(output,"method_dictionary.html"),
    "Method IDs, report names and distance meanings; controls are study-defined")
  m <- tables$metrics
  summary <- do.call(rbind,lapply(split(m,interaction(m$scenario,m$error,drop=TRUE)),function(d) {
    best <- function(column, maximum=FALSE) {
      target <- if (maximum) max(d[[column]]) else min(d[[column]])
      paste(report_method_labels(d$method[d[[column]]==target]),collapse="; ")
    }
    data.frame(scenario=d$scenario[1],error=d$error[1],lowest_RMSE_method=best("RMSE"),
      lowest_RMSE=min(d$RMSE),lowest_MAE_method=best("MAE"),lowest_MAE=min(d$MAE),
      highest_R2_method=best("R2",TRUE),highest_R2=max(d$R2))
  }))
  b <- tables$bandwidths[tables$bandwidths$method=="GEWR",]
  usage <- do.call(rbind,lapply(split(b,interaction(b$scenario,b$error,drop=TRUE)),function(d)
    data.frame(scenario=d$scenario[1],error=d$error[1],outer_folds=nrow(d),
      both_finite=sum(is.finite(d$hg)&is.finite(d$he)),
      geographic_only=sum(is.finite(d$hg)&is.infinite(d$he)),
      elastic_only=sum(is.infinite(d$hg)&is.finite(d$he)),
      global=sum(is.infinite(d$hg)&is.infinite(d$he)))))
  for (name in c("scenario_summary","bandwidth_usage")) {
    d <- if(name=="scenario_summary") summary else usage
    write_csv(d,file.path(output,paste0(name,".csv")))
    write_table_html(d,file.path(output,paste0(name,".html")),
      if(name=="scenario_summary") "Descriptive minima/maxima in one replication; ties retained" else
        "GEWR bandwidth choices; finite bandwidths indicate active weighting, not effect significance")
  }
  # Every interpretation refers to the saved eight cells; no refitting or new inference.
  joint <- m[m$scenario=="joint",c("error","method","RMSE","MAE","R2")]
  comparisons <- tables$paired_comparisons
  controls <- comparisons[comparisons$comparator %in% c("GeoTV","GeoL2","GeoSRSF"),
    c("scenario","error","comparator","RMSE_GEWR_minus_comparator","MAE_GEWR_minus_comparator")]
  rows <- function(d) c(as.character(knitr::kable(report_method_table(d),format="pipe",digits=6,row.names=FALSE)),"")
  joint_notes <- vapply(c("independent","spatial"),function(e) {
    d <- m[m$scenario=="joint" & m$error==e,]
    g <- d$RMSE[d$method=="GEWR"]
    primary <- d[d$method %in% c("OLS","GWR","Elastic"),]
    sprintf("%s hata: en d\u00fc\u015f\u00fck RMSE %.6f (%s). GEWR RMSE %.6f; GEWR'nin \u00fc\u00e7 temel kar\u015f\u0131la\u015ft\u0131rmadan da d\u00fc\u015f\u00fck RMSE vermesi: %s. Elastic-only MAE %.6f, GEWR MAE %.6f.",
      e,min(d$RMSE),paste(report_method_labels(d$method[d$RMSE==min(d$RMSE)]),collapse="; "),
      g,if(all(g<primary$RMSE)) "evet" else "hay\u0131r",d$MAE[d$method=="Elastic"],d$MAE[d$method=="GEWR"])
  },character(1))
  candidates <- tables$candidate_diagnostics[tables$candidate_diagnostics$method=="GEWR",]
  neighbourhoods <- tables$selected_neighbourhoods[tables$selected_neighbourhoods$method=="GEWR",]
  writeLines(c("# GEWR smoke sonu\u00e7lar\u0131n\u0131n yeniden de\u011ferlendirilmesi", "",
    "96 g\u00f6zlem, tek tekrar, d\u00f6rt katsay\u0131 senaryosu ve iki hata yap\u0131s\u0131. 8 imzal\u0131 g\u00f6rev, 56 metrik k\u00fcmesi ve 5.376 d\u0131\u015f mek\u00e2nsal do\u011frulama tahmini kontrol edildi. Rapor yaln\u0131z kay\u0131tl\u0131 sonu\u00e7lar\u0131 kullan\u0131r.", "",
    sprintf("Tekrar kimli\u011fi: %d; veri \u00fcretim tohumu: %d. Ayr\u0131 tekrarlar bu raporda birle\u015ftirilmez.",
      source$replication, source$seed), "",
    "## \u0130simlendirme", "",
    "GeoTV, GeoL2 ve GeoSRSF eski dosyalardaki sabit y\u00f6ntem kodlar\u0131d\u0131r. A\u015fa\u011f\u0131daki kontrol adlar\u0131 yay\u0131mlanm\u0131\u015f ayr\u0131 y\u00f6ntem adlar\u0131 veya SGWR'nin birebir uygulamalar\u0131 de\u011fildir. GEWR \u00f6nerilen y\u00f6ntemdir; di\u011fer \u00fc\u00e7 temel kar\u015f\u0131la\u015ft\u0131rma Global OLS, GWR ve Elastic-only weighted regression olarak adland\u0131r\u0131l\u0131r.", "",
    rows(dictionary[,c("method_id","label","role","functional_distance","he_meaning")]),
    "TV e\u011frinin toplam de\u011fi\u015fim miktar\u0131d\u0131r; sqrt-TV bunun karek\u00f6k\u00fcd\u00fcr. Say\u0131sal \u00f6zet, \u00f6rneklenmi\u015f SRSF'nin par\u00e7al\u0131 do\u011frusal interpolant\u0131n\u0131n normudur ve spline toplam de\u011fi\u015fimine yakla\u015f\u0131kt\u0131r. curve-L2 yumu\u015fat\u0131lm\u0131\u015f e\u011frileri, unaligned SRSF-L2 hizalanmam\u0131\u015f SRSF temsillerini kar\u015f\u0131la\u015ft\u0131r\u0131r. GEWR genli\u011fi normalize etmez; hesaplanan elastik uzakl\u0131k sonlu hizalama adaylar\u0131na dayanan yakla\u015f\u0131md\u0131r.", "",
    "## Sekiz senaryonun g\u00f6r\u00fcn\u00fcm\u00fc", "", rows(summary),
    "Bu sat\u0131rlar tek ger\u00e7ekle\u015fmenin s\u0131ralamalar\u0131d\u0131r. En iyi y\u00f6ntemin hangi senaryoda \u00e7\u0131kt\u0131\u011f\u0131na ili\u015fkin bir hipotez testi, g\u00fcven aral\u0131\u011f\u0131 veya Monte Carlo \u00fcst\u00fcnl\u00fck olas\u0131l\u0131\u011f\u0131 de\u011fildir. neither katsay\u0131 heterojenli\u011fi bulunmad\u0131\u011f\u0131n\u0131 belirtir; spatial hata se\u00e7ene\u011finde hata ba\u011f\u0131ml\u0131l\u0131\u011f\u0131 yine vard\u0131r.", "",
    "## Ortak-etki senaryosu", "", rows(joint),
    joint_notes,"", "Mek\u00e2nsal hata alt\u0131ndaki tahmin kazanc\u0131 yaln\u0131z katsay\u0131 heterojenli\u011fine atfedilemez. En d\u00fc\u015f\u00fck RMSE, en d\u00fc\u015f\u00fck MAE ve katsay\u0131 kurtarma ayr\u0131 de\u011ferlendirilir.", "",
    "## Kontroller ne s\u00f6yl\u00fcyor?", "", rows(controls),
    "Farklar GEWR hatas\u0131ndan kar\u015f\u0131la\u015ft\u0131rma hatas\u0131 \u00e7\u0131kar\u0131larak hesaplan\u0131r; negatif de\u011fer GEWR lehinedir. Her katsay\u0131 senaryosu ve hata yap\u0131s\u0131 ayr\u0131 de\u011ferlendirilir. RMSE ve MAE farklar\u0131 ters y\u00f6ndeyse, yaln\u0131z olumlu \u00f6l\u00e7\u00fcte dayanarak \u00fcst\u00fcnl\u00fck iddia edilmez.", "",
    "sqrt-TV kontrol\u00fcyle kar\u015f\u0131la\u015ft\u0131rma, tek bir toplam hareket \u00f6zetinin yeterli olup olmad\u0131\u011f\u0131n\u0131 sorgular. curve-L2 kar\u015f\u0131la\u015ft\u0131rmas\u0131nda temsil, dikey seviye duyarl\u0131l\u0131\u011f\u0131 ve hizalama birlikte de\u011fi\u015fir. Hizalaman\u0131n katk\u0131s\u0131n\u0131 daha do\u011frudan inceleyen kontrol unaligned SRSF-L2'dir; her y\u00f6ntemin bant geni\u015flikleri ayr\u0131ca se\u00e7ildi\u011fi i\u00e7in kar\u015f\u0131la\u015ft\u0131rma tam tahmin i\u015f ak\u0131\u015flar\u0131 aras\u0131ndad\u0131r.", "",
    "## Bant geni\u015flikleri ve destek", "", rows(usage),
    "both_finite iki uzakl\u0131\u011f\u0131n, geographic_only yaln\u0131z co\u011frafi uzakl\u0131\u011f\u0131n, elastic_only yaln\u0131z elastik uzakl\u0131\u011f\u0131n a\u011f\u0131rl\u0131\u011fa girdi\u011fi kat say\u0131s\u0131d\u0131r. global iki bant geni\u015fli\u011finin de sonsuz se\u00e7ildi\u011fi katlar\u0131 g\u00f6sterir. Sonlu bant geni\u015fli\u011fi, ilgili etkinin istatistiksel anlaml\u0131l\u0131\u011f\u0131na ili\u015fkin test de\u011fildir.", "",
    sprintf("GEWR aday-kat kay\u0131tlar\u0131n\u0131n %d/%d tanesi d\u00fc\u015f\u00fck etkin \u00f6rneklem nedeniyle elendi (%%%.2f). Se\u00e7ilmi\u015f d\u0131\u015f tahminlerde en k\u00fc\u00e7\u00fck etkin \u00f6rneklem %.4f, en b\u00fcy\u00fck ko\u015ful say\u0131s\u0131 %.4f. Bu eleme oran\u0131 ba\u015far\u0131s\u0131z d\u0131\u015f tahmin oran\u0131 de\u011fildir.",
      sum(candidates$low_ess_candidates),sum(candidates$candidates),100*sum(candidates$low_ess_candidates)/sum(candidates$candidates),
      min(neighbourhoods$min_ess),max(neighbourhoods$max_condition)), "",
    "## Katsay\u0131 kurtarma", "", rows(tables$coefficient_recovery[tables$coefficient_recovery$term=="x1",
      c("scenario","error","method","coefficient_RMSE")]),
    "x1 de\u011fi\u015fen e\u011fim katsay\u0131s\u0131d\u0131r. Yukar\u0131daki RMSE tahmin edilen katsay\u0131larla bilinen ger\u00e7ek katsay\u0131lar\u0131 kar\u015f\u0131la\u015ft\u0131r\u0131r. Katsay\u0131lar t\u00fcm g\u00f6zlemler kullan\u0131larak tahmin edilmi\u015ftir; d\u0131\u015f do\u011frulama tahmin hatas\u0131yla ayn\u0131 \u00f6l\u00e7\u00fct de\u011fildir. Tek tekrar katsay\u0131lar\u0131n tekrarlar aras\u0131 istikrar\u0131n\u0131 \u00f6l\u00e7mez.", "",
    "## De\u011ferlendirme", "",
    "Geometri ve teknik kontroller PASS. Tek tekrar genel y\u00f6ntem \u00fcst\u00fcnl\u00fc\u011f\u00fcn\u00fc veya ortak-etki senaryosunda tutarl\u0131 kazanc\u0131 kan\u0131tlamaz. \u015eekil uzakl\u0131\u011f\u0131n\u0131n say\u0131sal olarak ayr\u0131\u015ft\u0131r\u0131labilmesi, GEWR'nin tahminde \u00fcst\u00fcn olaca\u011f\u0131 anlam\u0131na gelmez. Sonraki ara\u015ft\u0131rma ad\u0131m\u0131, bu tasar\u0131m\u0131 de\u011fi\u015ftirmeden \u00f6nceden belirlenmi\u015f ek k\u00fc\u00e7\u00fck tekrarlarla istikrar\u0131 incelemektir; bu rapor ek \u00e7al\u0131\u015fma ba\u015flatmaz.", "",
    "Literat\u00fcrde yerle\u015fik SRSF geometrisi, fonksiyonel uzakl\u0131klar ve benzerlik a\u011f\u0131rl\u0131kl\u0131 yerel regresyon bile\u015fenleri kullan\u0131l\u0131yor. Potansiyel katk\u0131 bunlar\u0131n belirli GEWR kurulumunda yarar\u0131n\u0131n ve s\u0131n\u0131rlar\u0131n\u0131n g\u00f6sterilmesidir; bu smoke sonu\u00e7lar\u0131 \u00f6zg\u00fcnl\u00fck kan\u0131t\u0131 de\u011fildir.", "",
    "Tablolar: metrics.html, paired_comparisons.html, coefficient_recovery.html, selected_neighbourhoods.html, candidate_diagnostics.html. Grafikler: rmse_comparison.png, paired_rmse.png, coefficient_recovery.png ve sekiz cv_surface grafi\u011fi. CSV dosyalar\u0131 \u00f6zg\u00fcn y\u00f6ntem kodlar\u0131n\u0131 korur; method_dictionary.csv bu kodlar\u0131 a\u00e7\u0131k adlara e\u015fler."),
    file.path(output,"README.md"))
}

read_boundaries <- function(zip_path) {
  temp<-tempfile("gewr-boundaries-");dir.create(temp)
  on.exit(unlink(temp,recursive=TRUE),add=TRUE)
  utils::unzip(zip_path,exdir=temp)
  shape<-sf::st_read(list.files(temp,"[.]shp$",full.names=TRUE),quiet=TRUE)
  shape$GEOID<-as.character(shape$GEOID)
  sf::st_transform(shape,5070)
}

report_application <- function(run_path,output,input,boundaries_path) {
  data<-readRDS(input)
  meta<-jsonlite::read_json(file.path(run_path,"run.json"),simplifyVector=TRUE)
  assert(identical(meta$inputs$sha256,sha256(input)),"Reporting input does not match fitted data")
  label<-if(meta$config$execution_mode=="smoke")
    sprintf("SMOKE TEST: %d-county pipeline check; no scientific inference", nrow(data$X))
  else "Cross-sectional county application"
  files<-list.files(file.path(run_path,"tasks"),"[.]rds$",full.names=TRUE)
  values<-lapply(files,read_shard,signature=meta$signature)
  names(values)<-vapply(values,function(v)v$variant$id,"")
  primary<-values[["primary"]]
  assert(!is.null(primary),"Primary application result missing")
  metrics<-utils::read.csv(file.path(run_path,"application_metrics.csv"))
  write_table_html(metrics,file.path(output,"application_metrics.html"),"Spatially blocked predictive comparison")
  predictions<-primary$cv$predictions
  predictions$fips<-data$counties$fips[predictions$index]
  predictions$error<-predictions$prediction-predictions$observed
  write_csv(predictions,file.path(output,"out_of_fold_predictions.csv"))
  write_csv(primary$cv$bandwidths,file.path(output,"outer_bandwidths.csv"))
  write_csv(primary$cv$surfaces,file.path(output,"cv_surfaces.csv"))
  write_csv(primary$cv$inner_folds,file.path(output,"inner_folds.csv"))
  write_csv(data.frame(fips=data$counties$fips,outer_fold=primary$cv$outer_folds),file.path(output,"outer_folds.csv"))
  disagreement<-primary$disagreement;disagreement$fips<-data$counties$fips[disagreement$index]
  write_csv(disagreement,file.path(output,"neighbourhood_disagreement.csv"))
  coefficients<-do.call(rbind,lapply(names(primary$maps),function(method) {
    fit<-primary$maps[[method]]$fit
    do.call(rbind,lapply(seq_len(ncol(data$X)),function(j)data.frame(fips=data$counties$fips,method=method,
      term=colnames(data$X)[j],coefficient=fit$coefficients[,j],ess=fit$ess,condition=fit$condition,status=fit$status)))
  }))
  write_csv(coefficients,file.path(output,"local_coefficients.csv"))
  map_bandwidths<-do.call(rbind,lapply(names(primary$maps),function(m) {
    h<-primary$maps[[m]]$tuning
    data.frame(method=m,hg=h$hg,he=h$he,blocked_MSE=h$score,valid=h$valid)
  }))
  write_csv(map_bandwidths,file.path(output,"descriptive_map_bandwidths.csv"))
  # Stability is descriptive variation across predeclared refits, not a confidence interval.
  stability<-do.call(rbind,lapply(setdiff(names(values),"primary"),function(name) {
    do.call(rbind,lapply(names(primary$maps),function(method) {
      a<-primary$maps[[method]]$fit$coefficients;b<-values[[name]]$maps[[method]]$fit$coefficients
      data.frame(variant=name,method=method,term=colnames(data$X),
        coefficient_change_RMS=sqrt(colMeans((a-b)^2)),sign_disagreement=colMeans(sign(a)!=sign(b)))
    }))
  }))
  if(!is.null(stability)) write_csv(stability,file.path(output,"coefficient_stability.csv"))
  boundaries<-read_boundaries(boundaries_path)
  boundaries<-boundaries[boundaries$GEOID %in% data$counties$fips,]
  assert(setequal(boundaries$GEOID,data$counties$fips),"Map geometry does not match the analysis sample")
  errors<-merge(boundaries,predictions,by.x="GEOID",by.y="fips")
  p<-ggplot2::ggplot(errors)+ggplot2::geom_sf(ggplot2::aes(fill=error),colour=NA)+
    ggplot2::facet_wrap(~method,ncol=3,labeller=ggplot2::labeller(method=function(x) report_method_labels(x,plot=TRUE)))+
    ggplot2::scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b")+
    ggplot2::theme_void()+ggplot2::labs(fill="Prediction error\npercentage points",title="Out-of-fold spatial prediction errors",subtitle=label)
  report_plot(p,file.path(output,"prediction_error_maps.png"),12,7)
  cf<-merge(boundaries,coefficients[coefficients$method %in% c("GWR","GEWR"),],by.x="GEOID",by.y="fips")
  for(term_name in unique(cf$term)) {
    p<-ggplot2::ggplot(cf[cf$term==term_name,])+ggplot2::geom_sf(ggplot2::aes(fill=coefficient),colour=NA)+
      ggplot2::facet_wrap(~method,labeller=ggplot2::labeller(method=function(x) report_method_labels(x,plot=TRUE)))+
      ggplot2::scale_fill_gradient2(low="#2166ac",high="#b2182b")+
      ggplot2::theme_void()+ggplot2::labs(title=paste("Descriptive coefficient:",term_name),
        subtitle=label,caption="Original coefficient units; colour scale shared across methods for this term.")
    report_plot(p,file.path(output,paste0("coefficient-",gsub("[^a-zA-Z0-9]+","-",term_name),".png")),8,5)
  }
  diagnostics<-unique(coefficients[,c("fips","method","ess","condition","status")])
  diagnostics$condition_warning<-diagnostics$condition>meta$config$validation$condition_warning
  write_csv(diagnostics,file.path(output,"local_diagnostics.csv"))
  for(diagnostic in c("ess","condition")) {
    dd<-diagnostics;dd$value<-if(diagnostic=="ess")dd$ess else log10(dd$condition)
    dm<-merge(boundaries,dd,by.x="GEOID",by.y="fips")
    title<-if(diagnostic=="ess") "Effective local sample size" else "log10 weighted-design condition number"
    p<-ggplot2::ggplot(dm)+ggplot2::geom_sf(ggplot2::aes(fill=value),colour=NA)+
      ggplot2::facet_wrap(~method,nrow=1,labeller=ggplot2::labeller(method=function(x) report_method_labels(x,plot=TRUE)))+
      ggplot2::scale_fill_viridis_c()+ggplot2::theme_void()+
      ggplot2::labs(title=title,subtitle=label,fill=diagnostic)
    report_plot(p,file.path(output,paste0("diagnostic-",diagnostic,".png")),12,5)
  }
  surface<-subset(primary$cv$surfaces,method=="GEWR" & is.finite(hg) & is.finite(he) & is.finite(MSE))
  if(nrow(surface)) {
    p<-ggplot2::ggplot(surface,ggplot2::aes(log10(hg),log10(he),fill=MSE))+ggplot2::geom_tile()+
      ggplot2::facet_wrap(~fold)+ggplot2::scale_fill_viridis_c()+ggplot2::theme_bw()+
      ggplot2::labs(x="log10 geographic bandwidth (km)",y="log10 elastic bandwidth",title="Inner-CV surface in each outer training fold",
        subtitle=label,caption="Finite admissible grid points shown. Infinite bandwidths and invalid candidates are retained in CSV.")
    report_plot(p,file.path(output,"cv_surface.png"),11,6)
  }
  for(neighbourhood in primary$neighbourhoods) {
    i<-neighbourhood$index;id<-data$counties$fips[i]
    weights<-neighbourhood$weights;weights$fips<-data$counties$fips[weights$index]
    write_csv(weights,file.path(output,paste0("neighbours-",id,".csv")))
    records<-do.call(rbind,lapply(seq_along(neighbourhood$selected),function(k) {
      j<-neighbourhood$selected[k];warp<-neighbourhood$warps[[k]]$gamma;t<-primary$curves$time
      rbind(data.frame(time=t,value=primary$curves$f[,j],county=data$counties$fips[j],representation="Original"),
        data.frame(time=t,value=stats::approx(t,primary$curves$f[,j],xout=warp)$y,county=data$counties$fips[j],representation="Aligned"))
    }))
    p<-ggplot2::ggplot(records,ggplot2::aes(time,value,colour=county))+ggplot2::geom_line()+
      ggplot2::facet_wrap(~representation)+ggplot2::theme_bw()+
      ggplot2::labs(title=paste("Neighbour trajectories for",id),subtitle=label,y="Unemployment rate (%)",x="Normalized historical time",
        caption="Display uses forward alignment; reported elastic distance is the better of two directional objectives.")
    report_plot(p,file.path(output,paste0("neighbours-",id,".png")),10,5)
  }
}
