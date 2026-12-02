library(data.table)
read_study_input <- function(input_number, requested_variables = NULL) {
  stopifnot(length(input_number) == 1L, input_number %in% 1:9)
  source_group_name <- if (input_number <= 8L) "annual panel" else "provider snapshot"
  if (dir.exists("panels")) {
    panel_name <- if (input_number <= 8L) {
      sprintf("annual panel %d.parquet", 2017L + input_number)
    } else {
      "provider panel 2018-12.parquet"
    }
    source_file <- file.path("panels", panel_name)
    if (!file.exists(source_file)) stop("Missing study panel: ", source_file)
  } else {
    source_file <- sprintf("original data %d.parquet", input_number)
  }
  source_layouts <- list(
    "annual panel" = c(
      facility_identifier = 1L,
      facility_certification_number = 2L,
      calendar_date = 3L,
      days_since_time_origin = 4L,
      state_code = 5L,
      county_code = 6L,
      provider_snapshot_date = 8L,
      latitude = 11L,
      longitude = 12L,
      certified_bed_count = 17L,
      ownership_category = 18L,
      resident_count = 20L,
      registered_nurse_hours = 21L,
      employed_registered_nurse_hours = 22L,
      contract_registered_nurse_hours = 23L,
      licensed_practical_nurse_hours = 24L,
      employed_licensed_practical_nurse_hours = 25L,
      contract_licensed_practical_nurse_hours = 26L,
      certified_nursing_assistant_hours = 27L,
      employed_certified_nursing_assistant_hours = 28L,
      contract_certified_nursing_assistant_hours = 29L,
      total_nursing_hours = 30L,
      total_employed_nursing_hours = 31L,
      total_contract_nursing_hours = 32L,
      fine_particulate_matter_concentration = 33L,
      background_fine_particulate_matter_concentration = 34L,
      smoke_fine_particulate_matter_concentration = 35L,
      satellite_smoke_plume_indicator = 36L,
      maximum_air_temperature = 41L,
      minimum_air_temperature = 42L,
      precipitation_depth = 43L,
      maximum_relative_humidity = 44L,
      minimum_relative_humidity = 45L,
      wind_speed = 46L,
      resident_count_quality_flag = 49L,
      nursing_hours_quality_flag = 50L,
      employment_type_quality_flag = 51L,
      environmental_linkage_quality_flag = 52L
    ),
    "provider snapshot" = c(
      facility_certification_number = 1L,
      provider_snapshot_date = 2L,
      state_code = 5L,
      ownership_description = 6L,
      certified_bed_count = 7L,
      hospital_affiliation = 10L,
      overall_quality_rating = 16L,
      health_inspection_rating = 17L,
      quality_measure_rating = 18L,
      staffing_rating = 21L,
      provider_reported_nursing_hours_per_resident_day = 33L
    )
  )
  positions <- source_layouts[[source_group_name]]
  if (!is.null(requested_variables)) {
    stopifnot(all(requested_variables %in% names(positions)))
    positions <- positions[requested_variables]
  }
  schema <- nanoparquet::read_parquet_schema(source_file)
  source_names <- schema$name[!is.na(schema$r_col)]
  if (all(names(positions) %in% source_names)) {
    selected_names <- names(positions)
  } else {
    expected <- c(
      "annual panel" = "2985983815453d9755c5af600b8dd08b1c8b0133776f1cdaaa234e31f548841b",
      "provider snapshot" = "a553644d0868dd51e8154a8ef56091172ea077bcc796582af6528bc0d54b8be8"
    )
    fingerprint <- digest::digest(paste(source_names, collapse = "|"), algo = "sha256", serialize = FALSE)
    if (fingerprint != expected[[source_group_name]]) {
      stop("Unrecognized source schema in ", source_file, ". Supply the archived layout or the named English fields.")
    }
    selected_names <- source_names[unname(positions)]
  }
  records <- data.table::as.data.table(nanoparquet::read_parquet(source_file, col_select = selected_names))
  data.table::setnames(records, selected_names, names(positions))
  data.table::setcolorder(records, names(positions))
  records
}

read_calendar_date <- function(values) {
  if (inherits(values, "Date")) return(as.Date(values))
  if (inherits(values, "POSIXt")) return(as.Date(values, tz = "UTC"))
  if (is.numeric(values) || all(is.na(values) | grepl("^[0-9]{8}$", values))) {
    return(as.Date(as.character(values), format = "%Y%m%d"))
  }
  as.Date(values)
}

clean_study_data <- function() {
  calendar_years <- 2018:2025
  support_start <- as.Date("2018-10-01")
  study_start <- as.Date("2019-01-01")
  all_dates <- seq(support_start, as.Date("2025-12-31"), by = "day")
  time_origin <- as.Date("1960-01-01")
  session_directory <- tempfile("cohort-", tmpdir = ".")
  dir.create(session_directory)
  on.exit(unlink(session_directory, recursive = TRUE), add = TRUE)
  annual_summaries <- vector("list", length(calendar_years))
  identity_parts <- vector("list", length(calendar_years))
  external_keys <- c("facility_identifier", "facility_certification_number", "calendar_date",
                     "days_since_time_origin", "state_code")
  occupation_totals <- c("registered_nurse_hours", "licensed_practical_nurse_hours",
                         "certified_nursing_assistant_hours")
  environment_fields <- c("maximum_air_temperature", "minimum_air_temperature", "precipitation_depth",
                          "maximum_relative_humidity", "minimum_relative_humidity", "wind_speed",
                          "fine_particulate_matter_concentration", "satellite_smoke_plume_indicator")
  payroll_fields <- c("total_nursing_hours", "total_employed_nursing_hours", "total_contract_nursing_hours",
                      "employed_registered_nurse_hours", "contract_registered_nurse_hours",
                      "employed_licensed_practical_nurse_hours", "contract_licensed_practical_nurse_hours",
                      "employed_certified_nursing_assistant_hours", "contract_certified_nursing_assistant_hours")

  for (part in seq_along(calendar_years)) {
    year <- calendar_years[part]
    annual <- read_study_input(part)
    screening_fields <- setdiff(names(annual), c(external_keys, occupation_totals))
    stopifnot(length(screening_fields) == 30L)
    annual[, calendar_date := read_calendar_date(calendar_date)]
    annual[, provider_snapshot_date := read_calendar_date(provider_snapshot_date)]
    year_dates <- all_dates[format(all_dates, "%Y") == as.character(year)]
    stopifnot(is.character(annual$facility_certification_number),
              !anyNA(annual[, ..external_keys]),
              all(grepl("^[0-9A-Z]{6}$", annual$facility_certification_number)),
              all(annual$calendar_date == time_origin + annual$days_since_time_origin),
              all(annual$calendar_date >= min(year_dates) & annual$calendar_date <= max(year_dates)))
    annual[, joint_completeness := Reduce(`&`, lapply(.SD, is.finite)), .SDcols = screening_fields]
    annual_summaries[[part]] <- annual[, .(
      record_count = .N,
      distinct_day_count = uniqueN(calendar_date),
      first_date = min(calendar_date),
      last_date = max(calendar_date),
      minimum_state_code = min(state_code),
      maximum_state_code = max(state_code),
      complete_day_count = sum(joint_completeness)
    ), by = facility_identifier]
    annual_summaries[[part]][, `:=`(
      calendar_year = year,
      complete_calendar = record_count == length(year_dates) & distinct_day_count == length(year_dates) &
        first_date == min(year_dates) & last_date == max(year_dates),
      completeness_fraction = complete_day_count / length(year_dates)
    )]
    identity_parts[[part]] <- unique(annual[, .(facility_identifier, facility_certification_number, state_code)])
    annual[, joint_completeness := NULL]
    annual[, storage_group := facility_identifier %/% 500L]
    annual[, {
      part_file <- file.path(session_directory, sprintf("block-%d-%d.parquet", storage_group, year))
      nanoparquet::write_parquet(.SD, part_file)
      NULL
    }, by = storage_group]
  }

  annual_screening <- rbindlist(annual_summaries)
  screening <- annual_screening[, .(
    complete_calendar = uniqueN(calendar_year) == length(calendar_years) && all(complete_calendar),
    stable_state = min(minimum_state_code) == max(maximum_state_code),
    minimum_annual_completeness = min(completeness_fraction)
  ), by = facility_identifier]
  screening[, included := complete_calendar & stable_state & minimum_annual_completeness >= 0.95]
  identifiers <- unique(rbindlist(identity_parts), by = c("facility_identifier", "facility_certification_number"))
  stopifnot(!anyDuplicated(identifiers$facility_identifier),
            !anyDuplicated(identifiers$facility_certification_number))
  screening <- merge(identifiers, screening, by = "facility_identifier")
  setorder(screening, facility_identifier)
  cohort_identifiers <- screening[included == TRUE, facility_identifier]
  stopifnot(length(cohort_identifiers) > 0L)
  pending_data <- file.path(session_directory, "data.parquet")
  flow_counts <- c(all_panel_days = 0, study_days = 0, positive_census_days = 0, main_days = 0, positive_hours_days = 0)
  positive_census_facilities <- 0L
  positive_hours_facilities <- 0L
  initial_records <- list()
  for (group in sort(unique(cohort_identifiers %/% 500L))) {
    members <- cohort_identifiers[cohort_identifiers %/% 500L == group]
    pieces <- lapply(calendar_years, function(year) {
      part_file <- file.path(session_directory, sprintf("block-%d-%d.parquet", group, year))
      records <- as.data.table(nanoparquet::read_parquet(part_file))
      records[facility_identifier %in% members]
    })
    records <- rbindlist(pieces)
    setorder(records, facility_identifier, calendar_date)
    stopifnot(nrow(records) == length(members) * length(all_dates),
              all(records$facility_identifier == rep(members, each = length(all_dates))),
              all(records$calendar_date == rep(all_dates, times = length(members))))
    records[, complete_environment := Reduce(`&`, lapply(.SD, is.finite)), .SDcols = environment_fields]
    records[, complete_weather_history := Reduce(`&`, shift(complete_environment, 0:3, fill = FALSE)),
            by = facility_identifier]
    records[, complete_payroll := Reduce(`&`, lapply(.SD, is.finite)), .SDcols = payroll_fields]
    records[, main_analysis_day := calendar_date >= study_start & is.finite(resident_count) &
              resident_count > 0 & complete_weather_history & complete_payroll]
    records[, positive_hours_analysis_day := main_analysis_day & total_nursing_hours > 0]
    records[, total_nursing_hours_per_resident_day := fifelse(is.finite(resident_count) & resident_count > 0,
                                                             total_nursing_hours / resident_count, NA_real_)]
    records[, average_air_temperature := (minimum_air_temperature + maximum_air_temperature) / 2]
    records[, combined_weather_category := fcase(
      !is.finite(average_air_temperature) | !is.finite(precipitation_depth), NA_character_,
      average_air_temperature <= 0 & precipitation_depth >= 1, "Cold and precipitation",
      average_air_temperature <= 0, "Cold only",
      precipitation_depth >= 1, "Precipitation only",
      default = "Neither")]
    flow_counts <- flow_counts + c(nrow(records), sum(records$calendar_date >= study_start),
                                 records[calendar_date >= study_start & resident_count > 0, .N],
                                 sum(records$main_analysis_day), sum(records$positive_hours_analysis_day))
    positive_census_facilities <- positive_census_facilities + records[calendar_date >= study_start & resident_count > 0, uniqueN(facility_identifier)]
    positive_hours_facilities <- positive_hours_facilities + records[positive_hours_analysis_day == TRUE, uniqueN(facility_identifier)]
    initial_records[[as.character(group)]] <- records[main_analysis_day == TRUE,
       .(certified_bed_count = certified_bed_count[1L], resident_count = resident_count[1L],
         ownership_category = ownership_category[1L]), by = facility_identifier]
    records[, c("complete_environment", "complete_weather_history", "complete_payroll") := NULL]
    if (file.exists(pending_data)) {
      nanoparquet::append_parquet(records, pending_data)
    } else {
      output_schema <- nanoparquet::infer_parquet_schema(records)
      output_schema$repetition_type <- "OPTIONAL"
      nanoparquet::write_parquet(records, pending_data, schema = output_schema)
    }
  }
  dir.create("results", showWarnings = FALSE)
  cohort_size <- length(cohort_identifiers)
  flow <- data.table(
    step = c("Payroll reporting pool", "Complete calendar", "Complete calendar and stable state",
             "Annual joint completeness", "Study period", "Positive resident count",
             "Main analysis", "Positive total nursing hours"),
    facilities = c(nrow(screening), sum(screening$complete_calendar),
                   screening[complete_calendar & stable_state, .N], rep(cohort_size, 2),
                   positive_census_facilities, sum(vapply(initial_records, nrow, integer(1L))), positive_hours_facilities),
    facility_days = c(rep(NA_real_, 3L), unname(flow_counts))
  )
  if (dir.exists("panels") &&
      (nrow(screening) != 15774L || cohort_size != 7226L || flow_counts[["main_days"]] != 18474876L)) {
    warning(sprintf("Rebuilt cohort: %d screened, %d eligible, %.0f main-analysis days. Study archive: 15774, 7226, 18474876.",
                    nrow(screening), cohort_size, flow_counts[["main_days"]]), call. = FALSE)
  }
  first_days <- rbindlist(initial_records)
  initial_measures <- c("certified_bed_count", "resident_count")
  initial_description <- rbindlist(lapply(initial_measures, function(measure) {
    available <- first_days[[measure]]
    available <- available[is.finite(available)]
    quartiles <- as.numeric(quantile(available, c(0.25, 0.5, 0.75)))
    data.table(measure = measure, observed = length(available), mean = mean(available),
               standard_deviation = sd(available), lower_quartile = quartiles[1L],
               median = quartiles[2L], upper_quartile = quartiles[3L])
  }))
  ownership <- first_days[, .(facilities = .N), by = ownership_category]
  ownership[, percent := 100 * facilities / nrow(first_days)]
  pending_screen <- file.path(session_directory, "facility screening.csv")
  fwrite(screening, pending_screen)
  if (!file.rename(pending_data, "data.parquet")) stop("Could not install data.parquet.")
  if (!file.rename(pending_screen, file.path("results", "facility screening.csv"))) stop("Could not install the screening file.")
  fwrite(flow, "results/cohort flow.csv")
  fwrite(initial_description, "results/first study day characteristics.csv")
  fwrite(ownership, "results/first study day ownership.csv")
}

if (sys.nframe() == 0L) clean_study_data()
