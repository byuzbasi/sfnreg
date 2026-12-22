# From a clean clone with the matching package installed. No examples are run.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L, file.exists("_pkgdown.yml"),
          file.exists("pkgdown/favicon/site.webmanifest"),
          as.character(packageVersion("sfnreg")) == read.dcf("DESCRIPTION")[1, "Version"])
dest <- if (length(args)) args[[1L]] else "../sfnreg-preview"
if (file.exists(dest)) stop("Choose an unused directory for the new preview")
dir.create(dest, recursive = TRUE)
dest <- normalizePath(dest, mustWork = TRUE)
options(repos = c(CRAN = "https://cloud.r-project.org"))
pkgdown::build_site(examples = FALSE, install = FALSE, seed = NULL,
                    new_process = FALSE, preview = FALSE,
                    override = list(destination = dest))
logo <- file.path(dest, "logo.svg")
stopifnot(file.exists(logo))
file.copy(logo, file.path(dest, "favicon.svg"))
for (item in c(96, 180)) {
  name <- if (item == 96) "favicon-96x96.png" else "apple-touch-icon.png"
  rsvg::rsvg_png(logo, file.path(dest, name), width = item, height = item)
}
for (page in list.files(dest, "[.]html$", recursive = TRUE, full.names = TRUE)) {
  lines <- readLines(page, warn = FALSE, encoding = "UTF-8")
  lines <- gsub('<link [^>]*href="[^"]*favicon[.]ico"[^>]*>', "", lines)
  lines <- gsub('<meta property="og:image"[^>]*>', "", lines)
  lines <- gsub('type="”image/svg[+]xml”"', 'type="image/svg+xml"', lines)
  lines <- gsub('href="vignettes/articles/([a-z-]+)[.]Rmd"', 'href="articles/\\1.html"', lines)
  stopifnot(any(grepl("<head>", lines, fixed = TRUE)),
            any(grepl("</head>", lines, fixed = TRUE)))
  writeLines(lines, page, useBytes = TRUE)
}
writeLines(c("User-agent: *", "Allow: /"), file.path(dest, "robots.txt"))
file.create(file.path(dest, ".nojekyll"))
message("Open ", file.path(dest, "index.html"))
