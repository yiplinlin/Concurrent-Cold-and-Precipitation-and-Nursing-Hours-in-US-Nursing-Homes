library(data.table)
source("01 Clean data.R")

classify_region <- function(state_code) {
  fcase(
    state_code %in% c(9, 23, 25, 33, 44, 50, 34, 36, 42), "Northeast",
    state_code %in% c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46), "Midwest",
    state_code %in% c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48), "South",
    state_code %in% c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53), "West",
    default = "Outside four regions"
  )
}

compare_facility_groups <- function() {
  screening <- fread(file.path("results", "facility screening.csv"),
                     colClasses = c(facility_certification_number = "character"))
  baseline <- read_study_input(1L, c("facility_identifier", "resident_count", "total_nursing_hours",
                                    "registered_nurse_hours", "licensed_practical_nurse_hours",
                                    "certified_nursing_assistant_hours"))
  hours_by_role <- c("total_nursing_hours", "registered_nurse_hours", "licensed_practical_nurse_hours",
                     "certified_nursing_assistant_hours")
  staffing_measures <- paste0(hours_by_role, "_per_resident_day")
  for (index in seq_along(hours_by_role)) {
    daily_rate <- baseline[[hours_by_role[index]]] / baseline$resident_count
    daily_rate[!is.finite(daily_rate) | baseline$resident_count <= 0] <- NA_real_
    set(baseline, j = staffing_measures[index], value = daily_rate)
  }
  daily_measures <- c("resident_count", staffing_measures)
  facility_averages <- baseline[, lapply(.SD, mean, na.rm = TRUE), by = facility_identifier, .SDcols = daily_measures]
  providers <- read_study_input(9L)
  stopifnot(is.character(providers$facility_certification_number),
            !anyDuplicated(providers$facility_certification_number),
            all(read_calendar_date(providers$provider_snapshot_date) == as.Date("2018-12-01")))
  description <- tolower(providers$ownership_description)
  providers[, ownership_category := fcase(
    grepl("non profit|non-profit|not for profit|nonprofit", description), "Nonprofit",
    grepl("for profit|for-profit", description), "For-profit",
    grepl("government", description), "Government",
    default = NA_character_
  )]
  providers[, hospital_affiliation := fcase(hospital_affiliation == 1, "Hospital-based",
                                          hospital_affiliation == 0, "Freestanding", default = NA_character_)]
  providers[, region := classify_region(state_code)]
  screening[, region := classify_region(state_code)]
  provider_measures <- c("certified_bed_count", "overall_quality_rating", "health_inspection_rating",
                         "quality_measure_rating", "staffing_rating", "provider_reported_nursing_hours_per_resident_day")
  provider_attributes <- c("facility_certification_number", provider_measures, "ownership_category", "hospital_affiliation")
  frame <- merge(screening, facility_averages, by = "facility_identifier", all.x = TRUE)
  frame <- merge(frame, providers[, ..provider_attributes], by = "facility_certification_number", all.x = TRUE)
  stopifnot(nrow(frame) == nrow(screening))
  national <- providers[region != "Outside four regions"]
  groups <- list(
    screened = frame,
    eligible = frame[included == TRUE],
    excluded = frame[included == FALSE],
    contiguous_country = national[!state_code %in% c(2L, 15L)],
    entire_country = national
  )
  numerical_measures <- c(provider_measures, daily_measures)
  categorical_measures <- c("region", "ownership_category", "hospital_affiliation", "overall_quality_rating")
  continuous <- list()
  categorical <- list()
  for (group_name in names(groups)) {
    group <- groups[[group_name]]
    for (measure in intersect(numerical_measures, names(group))) {
      values <- group[[measure]]
      available <- values[is.finite(values)]
      continuous[[paste(group_name, measure)]] <- data.table(
        population = group_name, measure = measure, facilities = nrow(group),
        observed = length(available), missing = nrow(group) - length(available),
        mean = mean(available), standard_deviation = sd(available)
      )
    }
    for (measure in categorical_measures) {
      values <- as.character(group[[measure]])
      values[is.na(values)] <- "Missing"
      counts <- as.data.table(table(values))
      setnames(counts, c("category", "facilities"))
      counts[, `:=`(population = group_name, measure = measure, percent = 100 * facilities / nrow(group))]
      categorical[[paste(group_name, measure)]] <- counts
    }
  }
  differences <- rbindlist(lapply(numerical_measures, function(measure) {
    eligible <- groups$eligible[[measure]]
    excluded <- groups$excluded[[measure]]
    eligible <- eligible[is.finite(eligible)]
    excluded <- excluded[is.finite(excluded)]
    pooled_deviation <- sqrt((var(eligible) + var(excluded)) / 2)
    data.table(measure = measure, eligible_facilities = length(eligible), excluded_facilities = length(excluded),
               standardized_mean_difference = if (is.finite(pooled_deviation) && pooled_deviation > 0) {
                 (mean(eligible) - mean(excluded)) / pooled_deviation
               } else NA_real_)
  }))
  fwrite(rbindlist(continuous), "results/facility group averages.csv")
  fwrite(rbindlist(categorical), "results/facility group categories.csv")
  fwrite(differences, "results/facility group standardized differences.csv")
}

compare_facility_groups()
