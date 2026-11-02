source_catalog <- function() {
  data.frame(id = c("bls_series", "bls_area", "bls_monthly", "bea_income", "census_gazetteer", "census_population", "census_education", "census_boundaries"),
    filename = c("la.series", "la.area", "la.data.0.CurrentU20-24", "CAINC1.zip", "gazetteer2024.zip", "acsdt5y2022-b01003.dat", "acsdt5y2022-b15003.dat", "counties2024.zip"),
    url = c("https://downloadt.bls.gov/pub/time.series/la/la.series",
      "https://downloadt.bls.gov/pub/time.series/la/la.area",
      "https://downloadt.bls.gov/pub/time.series/la/la.data.0.CurrentU20-24",
      "https://apps.bea.gov/regional/zip/CAINC1.zip",
      "https://www2.census.gov/geo/docs/maps-data/data/gazetteer/2024_Gazetteer/2024_Gaz_counties_national.zip",
      "https://www2.census.gov/programs-surveys/acs/summary_file/2022/table-based-SF/data/5YRData/acsdt5y2022-b01003.dat",
      "https://www2.census.gov/programs-surveys/acs/summary_file/2022/table-based-SF/data/5YRData/acsdt5y2022-b15003.dat",
      "https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_county_500k.zip"), stringsAsFactors = FALSE)
}

acquire_sources <- function(config, only = NULL) {
  root <- file.path("data", "raw", config$data$vintage)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  catalog <- source_catalog()
  if (!is.null(only)) catalog <- catalog[catalog$id %in% only, ]
  for (i in seq_len(nrow(catalog))) {
    path <- file.path(root, catalog$filename[i]); meta_path <- paste0(path, ".source.json")
    if (file.exists(path)) {
      assert(file.exists(meta_path), paste("Raw file without provenance:", path))
      meta <- jsonlite::read_json(meta_path, simplifyVector = TRUE)
      assert(identical(meta$url, catalog$url[i]) && identical(meta$sha256, sha256(path)), "Raw source changed; use a new vintage")
      next
    }
    cat("Acquiring", catalog$id[i], "\n"); flush(stdout())
    request <- httr2::request(catalog$url[i]) |>
      httr2::req_user_agent("GEWR reproducible academic research / R httr2") |>
      httr2::req_retry(max_tries = 3) |> httr2::req_options(http_version = 1L) |> httr2::req_timeout(300)
    response <- NULL
    atomic_write(path, function(tmp) {
      response <<- httr2::req_perform(request, path = tmp)
      if (!endsWith(path, ".zip")) {
        first <- readLines(tmp, n = 1L, warn = FALSE)
        assert(length(first) > 0 && !grepl("^\\s*<(html|!doctype)", first, ignore.case = TRUE, perl = TRUE),
               "HTML response is not a dataset; file was not accepted")
      } else assert(nrow(utils::unzip(tmp, list = TRUE)) > 0, "Invalid ZIP response")
    })
    write_json(list(id = catalog$id[i], url = catalog$url[i], retrieved_utc = utc_now(),
      bytes = unname(file.info(path)$size), sha256 = sha256(path),
      content_type = httr2::resp_header(response, "content-type"),
      last_modified = httr2::resp_header(response, "last-modified")), meta_path)
  }
  if (all(file.exists(file.path(root, source_catalog()$filename)))) {
    if (!file.exists(file.path(root, "manifest.csv"))) write_manifest(root)
    verify_manifest(root)
  }
  root
}

read_zip_table <- function(path, pattern, ...) {
  entries <- utils::unzip(path, list = TRUE)$Name
  selected <- grep(pattern, entries, value = TRUE)
  assert(length(selected) == 1, paste("Expected one ZIP member:", pattern))
  # Extract only to temporary space; immutable raw archives remain untouched.
  temp <- tempfile("gewr-extract-"); dir.create(temp)
  on.exit(unlink(temp, recursive = TRUE), add = TRUE)
  utils::unzip(path, files = selected, exdir = temp)
  data.table::fread(file.path(temp, selected), colClasses = "character", data.table = FALSE, ...)
}

strict_number <- function(x) {
  suppressWarnings(as.numeric(gsub(",", "", trimws(x), fixed = TRUE)))
}

read_bls <- function(root) {
  series <- data.table::fread(file.path(root, "la.series"), colClasses = "character", data.table = FALSE)
  series[] <- lapply(series, trimws)
  keep <- series$seasonal == "U" & series$measure_code == "03" &
    (startsWith(series$area_code, "CN") | series$area_code == "ST1100000000000")
  series <- series[keep, ]
  series$fips <- ifelse(startsWith(series$area_code, "CN"), substr(series$area_code, 3, 7), "11001")
  assert(!anyDuplicated(series$fips), "Duplicate county unemployment series")
  dat <- data.table::fread(file.path(root, "la.data.0.CurrentU20-24"), colClasses = "character", data.table = FALSE)
  dat$series_id <- trimws(dat$series_id)
  dat <- dat[dat$series_id %in% series$series_id & dat$year %in% c("2021", "2022", "2023") &
               trimws(dat$period) %in% sprintf("M%02d", 1:12), ]
  dat$fips <- series$fips[match(dat$series_id, series$series_id)]
  dat$month <- paste0(dat$year, "-", substring(trimws(dat$period), 2))
  dat$rate <- strict_number(dat$value)
  dat$rate[!is.finite(dat$rate) | dat$rate < 0 | dat$rate > 100] <- NA_real_
  assert(!anyDuplicated(paste(dat$fips, dat$month)), "Duplicate county-month observations")
  dat[, c("fips", "month", "rate", "series_id", "footnote_codes")]
}

read_bea <- function(root) {
  dat <- read_zip_table(file.path(root, "CAINC1.zip"), "CAINC1__ALL_AREAS.*[.]csv$", encoding = "Latin-1", fill = TRUE)
  names(dat) <- trimws(names(dat))
  assert(all(c("GeoFIPS", "LineCode", "2022", "2023", "2024") %in% names(dat)), "BEA schema/year mismatch")
  dat$GeoFIPS <- trimws(gsub('"', "", dat$GeoFIPS, fixed = TRUE))
  dat <- dat[trimws(dat$LineCode) == "3" & grepl("^[0-9]{5}$", dat$GeoFIPS), ]
  assert(!anyDuplicated(dat$GeoFIPS), "Duplicate BEA geographic identifier")
  assert(all(grepl("dollar", dat$Unit, ignore.case = TRUE)), "Unexpected BEA per-capita units")
  out <- data.frame(fips = dat$GeoFIPS, bea_name = dat$GeoName,
    income2022 = strict_number(dat[["2022"]]), income2023 = strict_number(dat[["2023"]]),
    income2024 = strict_number(dat[["2024"]]))
  out
}

read_census <- function(root) {
  gaz <- read_zip_table(file.path(root, "gazetteer2024.zip"), "[.]txt$")
  names(gaz) <- trimws(names(gaz)); gaz[] <- lapply(gaz, trimws)
  gaz <- data.frame(fips = gaz$GEOID, county_name = gaz$NAME,
    longitude = strict_number(gaz$INTPTLONG), latitude = strict_number(gaz$INTPTLAT),
    area_km2 = strict_number(gaz$ALAND) / 1e6)
  read_acs <- function(table) {
    d <- data.table::fread(file.path(root, paste0("acsdt5y2022-", tolower(table), ".dat")),
                           colClasses = "character", data.table = FALSE)
    assert("GEO_ID" %in% names(d), "ACS summary-file schema mismatch")
    d <- d[grepl("^0500000US[0-9]{5}$", d$GEO_ID), ]
    d$fips <- sub("^0500000US", "", d$GEO_ID)
    d
  }
  population <- read_acs("B01003"); acs <- read_acs("B15003")
  out <- data.frame(fips = acs$fips,
    population = strict_number(population$B01003_E001[match(acs$fips, population$fips)]),
    adults = strict_number(acs$B15003_E001))
  edu <- sapply(sprintf("B15003_E%03d", 22:25), function(v) strict_number(acs[[v]]))
  edu[edu < 0] <- NA_real_
  out$bachelor_share <- rowSums(edu) / out$adults
  out$bachelor_share[out$adults <= 0 | out$bachelor_share < 0 | out$bachelor_share > 1] <- NA_real_
  assert(!anyDuplicated(gaz$fips) && !anyDuplicated(out$fips), "Duplicate Census identifiers")
  merge(gaz, out, by = "fips", all.x = TRUE, sort = TRUE)
}

preprocess_sources <- function(config, root, output, api_dir = NULL, smoke = FALSE) {
  assert(!dir.exists(output), "Processed output exists; use a new version")
  if (is.null(api_dir)) verify_manifest(root)
  bls <- if (is.null(api_dir)) read_bls(root) else read_bls_api(api_dir)
  bea <- read_bea(root); census <- read_census(root)
  candidates <- census[!substr(census$fips, 1, 2) %in% config$data$exclude_states, ]
  if (smoke) candidates <- candidates[candidates$fips %in% bls$fips, ]
  if (!smoke && !is.null(api_dir)) {
    requested <- unlist(lapply(list.files(api_dir, "[.]source[.]json$", full.names = TRUE), function(p)
      jsonlite::read_json(p, simplifyVector = TRUE)$county_fips), use.names = FALSE)
    assert(all(candidates$fips %in% requested), "National API acquisition incomplete; do not silently analyze a partial sample")
  }
  dat <- merge(candidates, bea, by = "fips", all.x = TRUE, sort = TRUE)
  months <- format(seq(as.Date("2021-01-01"), as.Date("2023-12-01"), by = "month"), "%Y-%m")
  monthly <- vapply(dat$fips, function(id) {
    d <- bls[bls$fips == id, ]; d$rate[match(months, d$month)]
  }, numeric(36))
  reasons <- rep("included", nrow(dat))
  exclude <- function(mask, reason) reasons[mask] <<- ifelse(reasons[mask] == "included", reason,
                                                          paste(reasons[mask], reason, sep = ";"))
  exclude(colSums(!is.finite(monthly)) > 0, "incomplete_36_month_trajectory")
  exclude(!is.finite(dat$income2022) | dat$income2022 <= 0 |
    !is.finite(dat$income2023) | dat$income2023 <= 0 |
    !is.finite(dat$income2024) | dat$income2024 <= 0, "missing_or_nonpositive_separate_county_income")
  exclude(!is.finite(dat$population) | dat$population <= 0 |
    !is.finite(dat$area_km2) | dat$area_km2 <= 0 |
    !is.finite(dat$bachelor_share), "missing_or_invalid_census_predictor")
  exclude(!is.finite(dat$longitude) | !is.finite(dat$latitude), "missing_location")
  # County names need not be string-identical (e.g., city suffixes); FIPS membership
  # in the fixed boundary vintage plus published series metadata is the geography gate.
  audit <- data.frame(fips = dat$fips, name = dat$county_name, decision = reasons,
                      bls_months_valid = colSums(is.finite(monthly)))
  keep <- reasons == "included"; dat <- dat[keep, ]; monthly <- monthly[, keep, drop = FALSE]
  assert(nrow(dat) > if (smoke) 25 else 100, "Unexpectedly small common sample; investigate sources")
  dat$unemployment2023 <- colMeans(monthly[25:36, , drop = FALSE])
  dat$Y <- 100 * (dat$income2024 / dat$income2023 - 1)
  X <- cbind(intercept = 1, unemployment2023 = dat$unemployment2023,
    log_income2022 = log(dat$income2022), bachelor_share2022 = dat$bachelor_share,
    log_density2022 = log(dat$population / dat$area_km2))
  lonlat <- as.matrix(dat[, c("longitude", "latitude")])
  pts <- sf::st_as_sf(dat, coords = c("longitude", "latitude"), crs = 4326)
  coords <- sf::st_coordinates(sf::st_transform(pts, 5070)) / 1000
  raw_files <- file.path(root, c("CAINC1.zip", "gazetteer2024.zip", "acsdt5y2022-b01003.dat", "acsdt5y2022-b15003.dat", "counties2024.zip"))
  for (f in raw_files) {
    meta <- jsonlite::read_json(paste0(f, ".source.json"), simplifyVector = TRUE)
    assert(identical(meta$sha256, sha256(f)), "Raw source checksum mismatch")
  }
  raw_manifest_sha <- object_hash(c(vapply(raw_files, sha256, ""),
    bls = if (is.null(api_dir)) sha256(file.path(root, "manifest.csv")) else sha256(file.path(api_dir, "manifest.csv"))))
  dir.create(output, recursive = TRUE)
  write_rds(list(X = X, y = dat$Y, monthly = monthly, time_months = months,
    counties = dat, lonlat = lonlat, coords = coords, raw_manifest_sha256 = raw_manifest_sha,
    config = config, smoke = smoke), file.path(output, "analysis.rds"))
  write_csv(audit, file.path(output, "sample_audit.csv"))
  write_csv(bea[!bea$fips %in% census$fips, ], file.path(output, "bea_nonmatching_geographies.csv"))
  write_csv(dat, file.path(output, "analysis_counties.csv"))
  write_json(list(n_included = nrow(dat), n_candidates = nrow(audit), raw_path = root,
    raw_manifest_sha256 = raw_manifest_sha, processed_utc = utc_now(),
    scientific_signature = scientific_signature(config, raw_manifest_sha)), file.path(output, "provenance.json"))
  write_manifest(output)
  verify_manifest(output)
  output
}
