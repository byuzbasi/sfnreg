bls_county_series <- function(ids) {
  assert(all(grepl("^[0-9]{5}$",ids)),"FIPS must be five digits")
  series<-paste0("LAUCN",ids,strrep("0",9),"3")
  series[ids=="11001"]<-"LAUST110000000000003"
  series
}

acquire_bls_api <- function(config, limit_counties = Inf, max_batches = 1L) {
  root <- file.path("data/raw", config$data$vintage)
  census <- read_census(root)
  ids <- sort(census$fips[!substr(census$fips, 1, 2) %in% config$data$exclude_states])
  if (is.finite(limit_counties)) ids <- head(ids, limit_counties)
  series <- bls_county_series(ids)
  api_dir <- file.path(root, if (is.finite(limit_counties)) paste0("bls_api_smoke_", limit_counties) else "bls_api")
  dir.create(api_dir, recursive = TRUE, showWarnings = FALSE)
  key <- Sys.getenv("BLS_API_KEY", "")
  # Fixed across key registration changes so resumed requests never overlap.
  batch_size <- 25L
  # Fixed request batches; key status is in request metadata, never the key itself.
  batch_ids <- split(seq_along(ids), ceiling(seq_along(ids) / batch_size))
  assert(nzchar(key) || max_batches <= 20, "Unregistered API: conservative maximum 20 requests per invocation; respect daily BLS limits")
  assert(max_batches > 0 && max_batches <= 450, "Use 1..450 batches and respect cumulative daily BLS limits")
  fresh <- 0L
  for (batch in batch_ids) {
    requested <- series[batch]
    hash <- substr(object_hash(requested), 1, 16)
    path <- file.path(api_dir, paste0("series-", hash, ".json"))
    if (file.exists(path)) {
      meta <- jsonlite::read_json(paste0(path, ".source.json"), simplifyVector = TRUE)
      assert(identical(meta$sha256, sha256(path)), "API cache checksum mismatch")
      next
    }
    if (fresh >= max_batches) break
    body <- list(seriesid = requested, startyear = "2021", endyear = "2023", annualaverage = FALSE)
    if (nzchar(key)) body$registrationkey <- key
    url <- "https://api.bls.gov/publicAPI/v2/timeseries/data/"
    request <- httr2::request(url) |> httr2::req_body_json(body, auto_unbox = TRUE) |>
      httr2::req_options(http_version = 1L) |> httr2::req_timeout(90)
    response <- httr2::req_perform(request)
    json <- httr2::resp_body_json(response, simplifyVector = FALSE)
    assert(identical(json$status, "REQUEST_SUCCEEDED"), paste("BLS API failed:", paste(json$message, collapse = "; ")))
    assert(any(vapply(json$Results$series,function(s) length(s$data)>0,logical(1))),
           "BLS returned no data for the entire batch; inspect identifiers and API messages")
    atomic_write(path, function(tmp) writeBin(httr2::resp_body_raw(response), tmp))
    write_json(list(url = url, requested_series = requested, county_fips = ids[batch],
      registered = nzchar(key), startyear = 2021, endyear = 2023, retrieved_utc = utc_now(),
      sha256 = sha256(path), bytes = unname(file.info(path)$size)), paste0(path, ".source.json"))
    fresh <- fresh + 1L; cat("Saved API batch", fresh, "\n"); flush(stdout())
  }
  write_manifest(api_dir)
  api_dir
}

read_bls_api <- function(api_dir) {
  verify_manifest(api_dir)
  files <- list.files(api_dir, "^series-[a-f0-9]+[.]json$", full.names = TRUE)
  assert(length(files) > 0, "No BLS API response files")
  records <- lapply(files, function(path) {
    meta <- jsonlite::read_json(paste0(path, ".source.json"), simplifyVector = TRUE)
    obj <- jsonlite::read_json(path, simplifyVector = FALSE)
    do.call(rbind, lapply(obj$Results$series, function(s) {
      id <- s$seriesID; fips <- meta$county_fips[match(id, meta$requested_series)]
      if (is.na(fips) || !length(s$data)) return(NULL)
      do.call(rbind, lapply(s$data, function(d) {
        if (!d$period %in% sprintf("M%02d", 1:12)) return(NULL)
        data.frame(fips = fips, month = paste0(d$year, "-", substring(d$period, 2)),
          rate = strict_number(d$value), series_id = id,
          footnote_codes = paste(vapply(d$footnotes, function(f) if (is.null(f$code)) "" else f$code, ""), collapse = ";"))
      }))
    }))
  })
  result <- do.call(rbind, records)
  assert(is.data.frame(result) && nrow(result)>0,"API responses contain no monthly data")
  assert(!anyDuplicated(paste(result$fips, result$month)), "Duplicate API county-months")
  result$rate[!is.finite(result$rate) | result$rate < 0 | result$rate > 100] <- NA_real_
  result
}
