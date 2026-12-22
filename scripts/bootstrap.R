# Run from the project root; sourceable by all command-line entry points.
if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
  stop("Run from the sfnreg repository root.")
}
.libPaths(c(normalizePath(".library", mustWork = FALSE), .libPaths()))
dir.create(".cache/rcpp", recursive = TRUE, showWarnings = FALSE)
# Serialize cache creation so simultaneous first-use processes cannot remove each
# other's sourceCpp products. Runtime model parallelism is intentionally separate.
compiler_lock <- ".cache/rcpp/compile.lock"
compiler_start <- Sys.time()
while (!dir.create(compiler_lock, showWarnings = FALSE)) {
  if (as.numeric(difftime(Sys.time(), compiler_start, units = "secs")) > 30)
    stop("C++ compile lock remains; inspect .cache/rcpp/compile.lock before retrying")
  Sys.sleep(0.2)
}
tryCatch(Rcpp::sourceCpp("src/gewr_core.cpp", cacheDir = ".cache/rcpp", rebuild = FALSE,
                showOutput = FALSE, verbose = FALSE), finally = unlink(compiler_lock, recursive = TRUE))
for (path in sort(list.files("R", pattern = "[.]R$", full.names = TRUE))) {
  # sourceCpp has already bound these functions to its own compiled library.
  # Package .Call wrappers instead belong to the registered installed sfnreg DLL.
  if (basename(path) == "RcppExports.R") next
  sys.source(path, envir = .GlobalEnv)
}
