# Out-of-sample prediction uses the selected bandwidths without retuning.
predict.sfn_fit <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$prediction)
  m <- object$selection$used
  assert(is.list(newdata) && all(c("X","geo",m) %in% names(newdata)),
         "Supply X, geo and the chosen functional distance to training sites")
  x <- newdata$X
  a <- object$training_X
  assert(is.matrix(x) && is.numeric(x) && all(is.finite(x)) && nrow(x)>0 &&
           ncol(x)==ncol(a) && identical(colnames(a), colnames(x)),
         "New design must preserve columns, including any intercept")
  for (d in newdata[c("geo",m)]) {
    assert(is.matrix(d) && is.numeric(d) && identical(dim(d), c(nrow(x),nrow(a))) &&
           all(is.finite(d)) && all(d >= 0), "Invalid cross-distances")
    if (!is.null(colnames(d)) && !is.null(rownames(a)))
      assert(identical(colnames(d), rownames(a)), "Training order mismatch")
    if (!is.null(rownames(d)) && !is.null(rownames(x)))
      assert(identical(rownames(d), rownames(x)), "Target order mismatch")
  }
  ans <- vapply(seq_len(nrow(x)), function(i) {
    w <- kernel_weights(newdata$geo[i,], newdata[[m]][i,], object$bandwidth$hg, object$bandwidth$he)
    f <- local_fit(a, object$training_y, w, x[i,], min_ess = object$min_ess)
    assert(f$status == "ok" && is.finite(f$prediction), paste("Unsupported target", i, f$status))
    f$prediction
  }, 0.0)
  names(ans) <- rownames(x)
  ans
}

.sfn_name <- function(m) {
  unname(c(l2="SFN-L2", elastic="SFN-Elastic", auto="SFN-Auto", shared="Common boundary")[m])
}
sfn_diagnostics <- function(object) {
  assert(inherits(object, "sfn_fit"), "Supply an SFN fit")
  eligible <- vapply(object$surfaces, function(s) sum(is.finite(s$MSE) & s$outer_supported), 0L)
  list(targets = data.frame(index=object$targets, status=object$status,
       ESS=object$ess, condition=object$condition, above_30=object$condition>30),
       eligible=eligible, min_ess=object$min_ess, scores=object$selection$scores,
       cache=object$cache, surfaces=object$surfaces)
}
summary.sfn_fit <- function(object, ...) {
  z <- sfn_diagnostics(object)
  structure(list(method=.sfn_name(object$method), selected=.sfn_name(object$selection$choice),
    used=.sfn_name(object$selection$used), rows=length(object$targets),
    label=if (identical(object$train,object$targets)) "Full-sample map" else "Prediction",
    tuning=data.frame(method=.sfn_name(names(z$scores)), inner_MSE=unname(z$scores),
                      eligible=unname(z$eligible)), bandwidth=object$bandwidth[c("hg","he")],
    min_ESS=min(z$targets$ESS), maximum_condition=max(z$targets$condition),
    condition_above_30=sum(z$targets$above_30)), class="summary.sfn_fit")
}
print.summary.sfn_fit <- function(x, ...) {
  cat(x$method, " | ", x$label, " | ", x$rows, " targets\n", sep="")
  cat("Selected ",x$selected," (record used: ",x$used,")\n",sep="")
  print(x$tuning, row.names=FALSE)
  cat("Bandwidths:", x$bandwidth$hg, x$bandwidth$he,
      "\nMinimum ESS:", x$min_ESS, "\nMaximum condition number:", x$maximum_condition,
      "\nCondition above 30:", x$condition_above_30, "\n")
  invisible(x)
}
print.sfn_fit <- function(x, ...) {
  print(summary(x))
  invisible(x)
}

plot.sfn_fit <- function(x, which = c("scores", "coefficients", "curves"),
                         coords = NULL, term = 1L, curves = NULL, ...) {
  which <- match.arg(which)
  if (which=="scores") {
    scores <- x$selection$scores
    graphics::barplot(scores, names.arg=.sfn_name(names(scores)),
      col=c(l2="#175582",elastic="#177556")[names(scores)], ylab="Inner prediction MSE", ...)
  } else if (which=="coefficients") {
    assert(is.matrix(coords) && nrow(coords)==length(x$targets) && ncol(coords)==2 &&
           is.numeric(coords) && all(is.finite(coords)), "Provide target coordinate rows in order")
    if (!is.null(rownames(coords)) && !is.null(rownames(x$coefficients)))
      assert(identical(rownames(coords),rownames(x$coefficients)), "Coordinate order mismatch")
    if (is.character(term)) term <- match(term, colnames(x$coefficients))
    assert(length(term)==1L && is.numeric(term) && term %in% seq_len(ncol(x$coefficients)),
           "Invalid coefficient")
    v <- x$coefficients[,term]
    mid <- mean(range(v))
    pal <- grDevices::colorRampPalette(c("#175582","#eee9d7","#a44714"))(41)
    k <- if (diff(range(v))==0) rep(21L,length(v)) else 21L+round(40*(v-mid)/diff(range(v)))
    graphics::plot(coords, pch=21, bg=pal[k], asp=1, ...)
    graphics::legend("topright",legend=format(signif(c(min(v),mid,max(v)),4)),
                     pch=21,pt.bg=pal[c(1,21,41)],bty="n")
  } else {
    assert(is.matrix(curves) && is.numeric(curves) && all(is.finite(curves)),
           "Supply the curve matrix for display")
    graphics::matplot(curves, type="l", lty=1,
      col=grDevices::adjustcolor("#175582",alpha.f=.5), xlab="Sample index",ylab="Curve level",...)
  }
  invisible(x)
}
