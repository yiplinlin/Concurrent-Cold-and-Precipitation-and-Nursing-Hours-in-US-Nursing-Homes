library(data.table)

annual_input_fields <- function() {
  c("facility_identifier", "facility_certification_number", "calendar_date", "days_since_time_origin",
    "state_code", "county_code", "provider_snapshot_date", "latitude", "longitude", "certified_bed_count",
    "ownership_category", "resident_count", "registered_nurse_hours", "employed_registered_nurse_hours",
    "contract_registered_nurse_hours", "licensed_practical_nurse_hours", "employed_licensed_practical_nurse_hours",
    "contract_licensed_practical_nurse_hours", "certified_nursing_assistant_hours",
    "employed_certified_nursing_assistant_hours", "contract_certified_nursing_assistant_hours",
    "total_nursing_hours", "total_employed_nursing_hours", "total_contract_nursing_hours",
    "fine_particulate_matter_concentration", "background_fine_particulate_matter_concentration",
    "smoke_fine_particulate_matter_concentration", "satellite_smoke_plume_indicator",
    "maximum_air_temperature", "minimum_air_temperature", "precipitation_depth", "maximum_relative_humidity",
    "minimum_relative_humidity", "wind_speed", "resident_count_quality_flag", "nursing_hours_quality_flag",
    "employment_type_quality_flag", "environmental_linkage_quality_flag")
}

calendar_number <- function(dates) {
  distinct_dates <- unique(dates)
  as.integer(format(distinct_dates, "%Y%m%d"))[match(dates, distinct_dates)]
}

link_quarterly_records <- function(payroll, providers, environment, identifiers) {
  required_fields <- annual_input_fields()
  weather_fields <- c("maximum_air_temperature", "minimum_air_temperature", "precipitation_depth",
                      "maximum_relative_humidity", "minimum_relative_humidity", "wind_speed", "vapor_pressure_deficit")
  mean_fields <- c("fine_particulate_matter_concentration", "background_fine_particulate_matter_concentration",
                   "smoke_fine_particulate_matter_concentration", "satellite_smoke_plume_indicator")
  pollution_fields <- c(mean_fields, paste0("median_", mean_fields))
  stopifnot(all(weather_fields %in% names(environment$weather)), all(pollution_fields %in% names(environment$pollution)))
  identity_rows <- identifiers[payroll, on = .(facility_certification_number), which = TRUE]
  stopifnot(!anyNA(identity_rows))
  payroll[, facility_identifier := identifiers$facility_identifier[identity_rows]]
  provider_rows <- providers[payroll, on = .(facility_certification_number, provider_snapshot_date = calendar_date),
                             roll = 92L, which = TRUE]
  same_state <- providers$state_code[provider_rows] == payroll$state_code
  provider_rows[is.na(same_state) | !same_state] <- NA_integer_
  provider_age <- as.integer(payroll$calendar_date - providers$provider_snapshot_date[provider_rows])
  stopifnot(all(is.na(provider_age) | between(provider_age, 0L, 92L)))
  for (field in c("provider_snapshot_date", "latitude", "longitude", "certified_bed_count", "ownership_category",
                  "weather_grid_cell", "pollution_grid_cell")) {
    set(payroll, j = field, value = providers[[field]][provider_rows])
  }
  coordinates_available <- is.finite(payroll$latitude) & is.finite(payroll$longitude)
  for (field in c("latitude", "longitude", "weather_grid_cell", "pollution_grid_cell")) {
    set(payroll, i = which(!coordinates_available), j = field, value = NA)
  }
  weather_available <- !is.na(payroll$weather_grid_cell)
  pollution_available <- !is.na(payroll$pollution_grid_cell)
  weather_rows <- environment$weather[payroll, on = .(weather_grid_cell, calendar_date), which = TRUE]
  pollution_rows <- environment$pollution[payroll, on = .(pollution_grid_cell, calendar_date), which = TRUE]
  stopifnot(all(!is.na(weather_rows[weather_available])), all(!is.na(pollution_rows[pollution_available])))
  weather_rows[!weather_available] <- NA_integer_
  pollution_rows[!pollution_available] <- NA_integer_
  incomplete_environment <- rep(FALSE, nrow(payroll))
  for (field in c(weather_fields, pollution_fields)) {
    if (field %in% weather_fields) {
      values <- environment$weather[[field]][weather_rows]
    } else {
      values <- environment$pollution[[field]][pollution_rows]
    }
    incomplete_environment <- incomplete_environment | !is.finite(values)
    if (field %in% required_fields) set(payroll, j = field, value = values)
  }
  coordinate_conflict <- providers$coordinate_conflict[provider_rows] %in% TRUE
  payroll[, environmental_linkage_quality_flag := fcase(
    coordinate_conflict, 2L, !coordinates_available, 1L, !weather_available | !pollution_available, 3L,
    incomplete_environment, 4L, default = 0L
  )]
  payroll[, calendar_date := calendar_number(calendar_date)]
  payroll[, provider_snapshot_date := calendar_number(provider_snapshot_date)]
  payroll[, ..required_fields]
}

write_sorted_annual_panel <- function(block_paths, output_path, expected_rows) {
  written_rows <- 0L
  for (block_number in sort(unique(block_paths$block))) {
    selected_files <- block_paths[block == block_number, path]
    rows <- rbindlist(lapply(selected_files, readRDS), use.names = TRUE)
    setorder(rows, facility_identifier, days_since_time_origin)
    stopifnot(!anyDuplicated(rows, by = c("facility_identifier", "days_since_time_origin")))
    if (written_rows == 0L) {
      schema <- nanoparquet::infer_parquet_schema(rows)
      schema$repetition_type <- "OPTIONAL"
      nanoparquet::write_parquet(rows, output_path, schema = schema, compression = "zstd")
    } else {
      nanoparquet::append_parquet(rows, output_path, compression = "zstd",
                                  options = nanoparquet::parquet_options(keep_row_groups = TRUE))
    }
    written_rows <- written_rows + nrow(rows)
    unlink(selected_files)
  }
  stopifnot(written_rows == expected_rows, nanoparquet::read_parquet_info(output_path)$num_rows == written_rows)
}

build_annual_study_inputs <- function(payroll_paths, providers, weather_directory, pollution_directory, output_directory) {
  years <- c(2018L, rep(2019:2025, each = 4L))
  quarters <- c(4L, rep(1:4, 7L))
  stopifnot(length(payroll_paths) == length(years), !anyDuplicated(payroll_paths), all(file.exists(payroll_paths)),
            !anyDuplicated(providers, by = c("facility_certification_number", "provider_snapshot_date")))
  if (!dir.exists(output_directory) && !dir.create(output_directory, recursive = TRUE)) stop("Cannot create output directory.")
  if (length(list.files(output_directory, all.files = TRUE, no.. = TRUE))) stop("The panel staging directory must be empty.")
  temporary_directory <- tempfile("assembly-", tmpdir = output_directory)
  if (!dir.create(temporary_directory)) stop("Cannot create temporary assembly directory.")
  on.exit(unlink(temporary_directory, recursive = TRUE), add = TRUE)
  output_names <- c(sprintf("annual panel %d.parquet", 2018:2025), "provider panel 2018-12.parquet")
  staged_paths <- file.path(temporary_directory, output_names)
  output_paths <- file.path(output_directory, output_names)
  published_paths <- character()
  complete <- FALSE
  on.exit(if (!complete) unlink(published_paths), add = TRUE)

  certification_numbers <- vector("list", length(years))
  payroll_cache <- file.path(temporary_directory, sprintf("payroll-%d-%d.parquet", years, quarters))
  records_per_quarter <- integer(length(years))
  for (index in seq_along(payroll_paths)) {
    payroll <- read_payroll_quarter(payroll_paths[[index]], years[index], quarters[index])
    stopifnot(nrow(payroll) > 0L, inherits(payroll$calendar_date, "Date"), !anyNA(payroll$state_code),
              !anyNA(payroll$facility_certification_number), !anyNA(payroll$calendar_date),
              !anyDuplicated(payroll, by = c("facility_certification_number", "calendar_date")))
    national_numbers <- attr(payroll, "national_certification_numbers", exact = TRUE)
    stopifnot(all(payroll$facility_certification_number %chin% national_numbers))
    certification_numbers[[index]] <- national_numbers
    setattr(payroll, "national_certification_numbers", NULL)
    records_per_quarter[index] <- nrow(payroll)
    nanoparquet::write_parquet(payroll, payroll_cache[index], compression = "zstd")
  }
  rm(payroll)
  identifiers <- build_facility_identifiers(certification_numbers)
  stopifnot(!anyDuplicated(identifiers$facility_identifier), !anyDuplicated(identifiers$facility_certification_number))
  mapped_providers <- prepare_environmental_locations(providers, weather_directory, pollution_directory)
  stopifnot(nrow(mapped_providers) == nrow(providers),
            !anyDuplicated(mapped_providers, by = c("facility_certification_number", "provider_snapshot_date")),
            inherits(mapped_providers$provider_snapshot_date, "Date"))
  setkey(mapped_providers, facility_certification_number, provider_snapshot_date)
  for (year in unique(years)) {
    selected_quarters <- which(years == year)
    environment <- prepare_environmental_year(mapped_providers, year, weather_directory, pollution_directory)
    stopifnot(!anyDuplicated(environment$weather, by = c("weather_grid_cell", "calendar_date")),
              !anyDuplicated(environment$pollution, by = c("pollution_grid_cell", "calendar_date")))
    block_paths <- vector("list", length(selected_quarters))
    for (part in seq_along(selected_quarters)) {
      index <- selected_quarters[part]
      payroll <- as.data.table(nanoparquet::read_parquet(payroll_cache[index]))
      joined <- link_quarterly_records(payroll, mapped_providers, environment, identifiers)
      stopifnot(nrow(joined) == records_per_quarter[index])
      joined[, block := facility_identifier %/% 1000L]
      block_paths[[part]] <- joined[, {
        path <- file.path(temporary_directory, sprintf("block-%d-%d-%d.rds", year, quarters[index], .BY$block))
        saveRDS(.SD, path, compress = FALSE)
        .(path = path)
      }, by = block]
      unlink(payroll_cache[index])
      rm(payroll, joined)
    }
    rm(environment)
    gc(FALSE)
    write_sorted_annual_panel(rbindlist(block_paths), staged_paths[year - 2017L], sum(records_per_quarter[selected_quarters]))
  }
  baseline <- baseline_provider_snapshot(providers)
  stopifnot(nrow(baseline) > 0L, !anyNA(baseline$facility_certification_number),
            !anyDuplicated(baseline$facility_certification_number))
  nanoparquet::write_parquet(baseline, staged_paths[9L], compression = "zstd")
  stopifnot(nanoparquet::read_parquet_info(staged_paths[9L])$num_rows == nrow(baseline))
  for (index in seq_along(staged_paths)) {
    if (!file.rename(staged_paths[index], output_paths[index])) stop("Cannot publish ", output_names[index])
    published_paths <- c(published_paths, output_paths[index])
  }
  complete <- TRUE
  invisible(output_paths)
}
