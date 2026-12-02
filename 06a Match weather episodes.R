library(data.table)

output_directory <- file.path("results", "matched episodes")
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
required_columns <- c(
  "facility_identifier", "calendar_date", "state_code", "resident_count", "total_nursing_hours",
  "minimum_air_temperature", "maximum_air_temperature", "precipitation_depth"
)
daily_panel <- as.data.table(nanoparquet::read_parquet("data.parquet", col_select = required_columns))
daily_panel[, calendar_date := as.Date(calendar_date)]
calendar <- seq(as.Date("2018-10-01"), as.Date("2025-12-31"), by = "day")
calendar_length <- length(calendar)
facilities <- unique(daily_panel[, .(facility_identifier, state_code)])
stopifnot(
  !anyNA(facilities), !anyDuplicated(facilities$facility_identifier),
  !is.unsorted(facilities$facility_identifier),
  nrow(daily_panel) == nrow(facilities) * calendar_length,
  all(daily_panel$facility_identifier == rep(facilities$facility_identifier, each = calendar_length)),
  all(daily_panel$state_code == rep(facilities$state_code, each = calendar_length)),
  all(daily_panel$calendar_date == rep(calendar, times = nrow(facilities)))
)

matching_variables <- c(
  "log_prior_resident_count", "prior_hours_per_resident_day", "change_in_prior_hours_per_resident_day",
  "prior_air_temperature", "prior_log_precipitation", "current_air_temperature"
)
preceding_week_mean <- function(values) {
  Reduce(`+`, shift(values, 1:7)) / 7
}
scale_population_size <- 0
scale_sums <- scale_sum_of_squares <- numeric(length(matching_variables))
candidate_blocks <- list()

for (first_facility in seq(1L, nrow(facilities), by = 128L)) {
  last_facility <- min(first_facility + 127L, nrow(facilities))
  first_row <- (first_facility - 1L) * calendar_length + 1L
  last_row <- last_facility * calendar_length
  block <- daily_panel[first_row:last_row]
  block[, date_position := rep(seq_along(calendar), times = last_facility - first_facility + 1L)]
  block[, facility_position := rep(first_facility:last_facility, each = calendar_length)]
  block[, current_air_temperature := (minimum_air_temperature + maximum_air_temperature) / 2]
  block[, cold_day := !is.na(current_air_temperature) & current_air_temperature <= 0]
  block[, wet_day := !is.na(precipitation_depth) & precipitation_depth >= 1]
  block[, cold_and_wet := cold_day & wet_day]
  block[, dry_day := !is.na(precipitation_depth) & precipitation_depth < 1]
  block[, event_free_week := shift(frollmax(as.integer(cold_and_wet), 7L)) == 0, by = facility_position]
  block[, prior_resident_count := preceding_week_mean(resident_count), by = facility_position]
  block[, prior_nursing_hours := preceding_week_mean(total_nursing_hours), by = facility_position]
  block[, prior_daily_average := preceding_week_mean(total_nursing_hours / resident_count), by = facility_position]
  block[, change_in_prior_hours_per_resident_day :=
          prior_daily_average - shift(prior_daily_average, 7L), by = facility_position]
  block[, prior_air_temperature := preceding_week_mean(current_air_temperature), by = facility_position]
  block[, prior_log_precipitation := preceding_week_mean(log1p(precipitation_depth)), by = facility_position]
  block[, log_prior_resident_count := log(prior_resident_count)]
  block[, prior_hours_per_resident_day := prior_nursing_hours / prior_resident_count]
  finite_variables <- rowSums(!is.finite(as.matrix(block[, ..matching_variables]))) == 0L
  eligible_days <- which(
    block$calendar_date >= as.Date("2019-01-01") & block$event_free_week &
      block$prior_nursing_hours > 0 & finite_variables
  )
  eligible_covariates <- as.matrix(block[eligible_days, ..matching_variables])
  scale_population_size <- scale_population_size + nrow(eligible_covariates)
  scale_sums <- scale_sums + colSums(eligible_covariates)
  scale_sum_of_squares <- scale_sum_of_squares + colSums(eligible_covariates ^ 2)
  candidate_rows <- eligible_days[
    block$date_position[eligible_days] <= calendar_length - 8L &
      (block$cold_and_wet[eligible_days] | (block$cold_day[eligible_days] & block$dry_day[eligible_days]))
  ]
  candidate_columns <- c("date_position", "facility_position", "state_code", "cold_and_wet",
                         "precipitation_depth", "prior_resident_count", matching_variables)
  candidate_blocks[[length(candidate_blocks) + 1L]] <- block[candidate_rows, ..candidate_columns]
}

candidates <- rbindlist(candidate_blocks)
setorder(candidates, date_position, facility_position)
rm(daily_panel, block, candidate_blocks, eligible_covariates)
covariate_scale <- sqrt(scale_sum_of_squares / scale_population_size - (scale_sums / scale_population_size) ^ 2)
covariate_scale[covariate_scale <= 1e-10] <- 1
covariates <- as.matrix(candidates[, ..matching_variables])
exposed_rows <- which(candidates$cold_and_wet)
episodes <- copy(candidates[exposed_rows])
episode_position <- integer(nrow(candidates))
episode_position[exposed_rows] <- seq_len(nrow(episodes))
same_date_count <- passing_count <- integer(nrow(episodes))
individual_caliper_counts <- matrix(NA_integer_, nrow(episodes), 3L)
selected_rows <- matrix(NA_integer_, nrow(episodes), 3L)
selected_distances <- matrix(NA_real_, nrow(episodes), 3L)
before_matching <- after_matching <- matrix(
  NA_real_, nrow(episodes), length(matching_variables), dimnames = list(NULL, matching_variables)
)
state_date_groups <- candidates[, .(candidate_rows = list(.I)), by = .(state_code, date_position)]

for (group_rows in state_date_groups$candidate_rows) {
  exposed <- group_rows[candidates$cold_and_wet[group_rows]]
  controls <- group_rows[!candidates$cold_and_wet[group_rows]]
  if (!length(exposed) || !length(controls)) next
  control_covariates <- covariates[controls, , drop = FALSE]
  control_average <- colMeans(control_covariates)
  for (exposed_row in exposed) {
    position <- episode_position[exposed_row]
    same_date_count[position] <- length(controls)
    before_matching[position, ] <- control_average
    differences <- sweep(control_covariates, 2L, covariates[exposed_row, ], "-")
    within_calipers <- cbind(
      abs(differences[, "log_prior_resident_count"]) <= log(2),
      abs(differences[, "prior_hours_per_resident_day"]) <= 1,
      abs(differences[, "current_air_temperature"]) <= 3
    )
    individual_caliper_counts[position, ] <- colSums(within_calipers)
    passing <- which(rowSums(within_calipers) == 3L)
    passing_count[position] <- length(passing)
    if (!length(passing)) next
    distances <- rowSums(sweep(differences[passing, , drop = FALSE], 2L, covariate_scale, "/") ^ 2)
    nearest <- head(order(distances, method = "radix"), 3L)
    selected <- controls[passing[nearest]]
    selected_rows[position, seq_along(selected)] <- selected
    selected_distances[position, seq_along(selected)] <- distances[nearest]
    after_matching[position, ] <- colMeans(covariates[selected, , drop = FALSE])
  }
}

matched <- passing_count > 0L
episodes[, facility_identifier := facilities$facility_identifier[facility_position]]
episodes[, calendar_date := calendar[date_position]]
episodes[, calendar_year := as.integer(format(calendar_date, "%Y"))]
episodes[, same_state_date_candidates := same_date_count]
episodes[, candidates_within_all_calipers := passing_count]
episodes[, candidates_within_resident_count_caliper := individual_caliper_counts[, 1L]]
episodes[, candidates_within_staffing_caliper := individual_caliper_counts[, 2L]]
episodes[, candidates_within_temperature_caliper := individual_caliper_counts[, 3L]]
episodes[, matching_status := fifelse(
  same_date_count == 0L, "No same-state same-date control",
  fifelse(matched, "Matched", "Outside matching calipers")
)]
episodes[, minimum_distance := selected_distances[, 1L]]
episodes[, mean_selected_distance := rowMeans(selected_distances, na.rm = TRUE)]
episodes[, episode_number := fifelse(matched, cumsum(matched) - 1L, NA_integer_)]
regions <- list(
  Northeast = c(9, 23, 25, 33, 44, 50, 34, 36, 42),
  Midwest = c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46),
  South = c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48),
  West = c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53)
)
episodes[, census_region := NA_character_]
for (region_name in names(regions)) {
  episodes[state_code %in% regions[[region_name]], census_region := region_name]
}

matched_episodes <- episodes[matched]
selected <- selected_rows[matched, , drop = FALSE]
distances <- selected_distances[matched, , drop = FALSE]
control_positions <- matrix(candidates$facility_position[selected], nrow(selected), ncol(selected))
member_facilities <- cbind(matched_episodes$facility_position, control_positions)
selected_count <- rowSums(!is.na(selected))
locations <- which(!is.na(selected), arr.ind = TRUE)
control_register <- data.table(
  episode_number = matched_episodes$episode_number[locations[, 1L]],
  exposed_facility_identifier = matched_episodes$facility_identifier[locations[, 1L]],
  control_facility_identifier = facilities$facility_identifier[control_positions[locations]],
  state_code = matched_episodes$state_code[locations[, 1L]],
  calendar_date = matched_episodes$calendar_date[locations[, 1L]],
  control_weight = 1 / selected_count[locations[, 1L]],
  squared_standardized_distance = distances[locations],
  control_rank = locations[, 2L]
)
setorder(control_register, episode_number, control_rank)
flow <- data.table(
  eligible_exposed_episodes = nrow(episodes),
  eligible_control_days = nrow(candidates) - nrow(episodes),
  without_same_state_date_control = sum(same_date_count == 0L),
  outside_matching_calipers = sum(same_date_count > 0L & !matched),
  matched_episodes = nrow(matched_episodes),
  exposed_facilities = uniqueN(matched_episodes$facility_identifier),
  control_facilities = uniqueN(control_register$control_facility_identifier),
  state_clusters = uniqueN(matched_episodes$state_code)
)
members <- list(
  facility_positions = member_facilities, date_positions = matched_episodes$date_position,
  control_counts = selected_count, states = matched_episodes$state_code, years = matched_episodes$calendar_year,
  baseline_differences = covariates[exposed_rows[matched], , drop = FALSE] - after_matching[matched, , drop = FALSE],
  facilities = facilities$facility_identifier, calendar = calendar
)
coverage <- list(
  episodes = episodes, before_matching = before_matching, after_matching = after_matching,
  matching_variables = matching_variables
)
fwrite(flow, file.path(output_directory, "episode selection.csv"))
fwrite(control_register, file.path(output_directory, "matched controls.csv.gz"))
saveRDS(members, file.path(output_directory, "matched episode members.rds"))
saveRDS(coverage, file.path(output_directory, "eligible episode characteristics.rds"))
