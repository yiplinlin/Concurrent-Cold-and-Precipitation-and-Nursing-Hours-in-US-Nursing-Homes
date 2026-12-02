library(data.table)

output_directory <- file.path("results", "matched episodes")
members <- readRDS(file.path(output_directory, "matched episode members.rds"))
facility_positions <- members$facility_positions
episode_count <- nrow(facility_positions)
active_members <- !is.na(facility_positions)
calendar_length <- length(members$calendar)
centers <- sweep((facility_positions - 1L) * calendar_length, 1L, members$date_positions, "+")
relative_days <- -14:7
panel_rows <- sort(unique(as.vector(centers)))
needed_rows <- sort(unique(unlist(lapply(relative_days, function(day) panel_rows + day))))
index_lookup <- integer(length(members$facilities) * calendar_length)
index_lookup[needed_rows] <- seq_along(needed_rows)
relative_positions <- lapply(relative_days, function(day) {
  matrix(index_lookup[centers + day], episode_count, ncol(centers))
})
names(relative_positions) <- as.character(relative_days)
rm(index_lookup, centers, panel_rows)

staffing_columns <- c(
  "total_nursing_hours", "total_employed_nursing_hours", "total_contract_nursing_hours",
  "employed_registered_nurse_hours", "contract_registered_nurse_hours",
  "employed_licensed_practical_nurse_hours", "contract_licensed_practical_nurse_hours",
  "employed_certified_nursing_assistant_hours", "contract_certified_nursing_assistant_hours"
)
outcome_names <- c(
  paste0(staffing_columns, "_per_resident_day"), "relative_change_in_total_nursing_hours",
  "relative_change_in_resident_count"
)
required_columns <- c(staffing_columns, "resident_count", "certified_bed_count",
                      "minimum_air_temperature", "maximum_air_temperature", "precipitation_depth")
read_indexed_column <- function(column_name) {
  column <- nanoparquet::read_parquet("data.parquet", col_select = column_name)[[column_name]]
  stopifnot(length(column) == length(members$facilities) * calendar_length)
  column[needed_rows]
}
identifier_columns <- nanoparquet::read_parquet(
  "data.parquet", col_select = c("facility_identifier", "calendar_date")
)
stopifnot(
  all(identifier_columns$facility_identifier == rep(members$facilities, each = calendar_length)),
  all(as.Date(identifier_columns$calendar_date) == rep(members$calendar, times = length(members$facilities)))
)
rm(identifier_columns)
observations <- setNames(lapply(required_columns, read_indexed_column), required_columns)
day_values <- function(column_name, relative_day) {
  positions <- relative_positions[[as.character(relative_day)]]
  matrix(observations[[column_name]][positions], episode_count, ncol(facility_positions))
}
window_average <- function(column_name, days) {
  Reduce(`+`, lapply(days, function(day) day_values(column_name, day))) / length(days)
}
baseline_census <- window_average("resident_count", -7:-1)
baseline_hours <- setNames(lapply(staffing_columns, window_average, days = -7:-1), staffing_columns)
average_controls <- function(values, nearest_only = FALSE) {
  if (nearest_only) return(values[, 2L])
  values[!active_members] <- 0
  rowSums(values[, -1L, drop = FALSE]) / members$control_counts
}
window_changes <- function(days, nearest_only = FALSE) {
  census <- window_average("resident_count", days)
  hours <- setNames(lapply(staffing_columns, window_average, days = days), staffing_columns)
  differences <- lapply(staffing_columns, function(column) {
    hours[[column]] / census - baseline_hours[[column]] / baseline_census
  })
  differences[[length(differences) + 1L]] <- hours$total_nursing_hours / baseline_hours$total_nursing_hours - 1
  differences[[length(differences) + 1L]] <- census / baseline_census - 1
  episode_changes <- vapply(differences, function(values) {
    values[, 1L] - average_controls(values, nearest_only)
  }, numeric(episode_count))
  colnames(episode_changes) <- outcome_names
  required_members <- active_members
  if (nearest_only) required_members[, 3:4] <- FALSE
  positive <- census > 0 & baseline_census > 0 & baseline_hours$total_nursing_hours > 0
  positive[!required_members] <- TRUE
  positive[is.na(positive)] <- FALSE
  positive_denominators <- rowSums(!positive) == 0L
  complete <- positive_denominators & rowSums(!is.finite(episode_changes)) == 0L
  list(changes = episode_changes, complete = complete, positive = positive_denominators)
}
estimate_changes <- function(changes, selected, analysis, window, baseline_adjustment = FALSE) {
  values <- changes[selected, , drop = FALSE]
  states <- members$states[selected]
  state_count <- uniqueN(states)
  sample_size <- nrow(values)
  if (state_count < 2L) stop("State-clustered inference requires at least two contributing states.")
  if (baseline_adjustment) {
    adjustment_columns <- c("log_prior_resident_count", "prior_hours_per_resident_day",
                            "change_in_prior_hours_per_resident_day")
    design <- cbind(1, members$baseline_differences[selected, adjustment_columns, drop = FALSE])
    inverse_information <- solve(crossprod(design))
    coefficients <- inverse_information %*% crossprod(design, values)
    residuals <- values - design %*% coefficients
    intercept_weights <- drop(design %*% inverse_information[, 1L])
    state_scores <- rowsum(residuals * intercept_weights, states)
    estimate <- coefficients[1L, ]
    variance_factor <- state_count / (state_count - 1L) * (sample_size - 1L) / (sample_size - ncol(design))
  } else {
    estimate <- colMeans(values)
    state_scores <- rowsum(sweep(values, 2L, estimate, "-"), states) / sample_size
    variance_factor <- state_count / (state_count - 1L)
  }
  standard_error <- sqrt(colSums(state_scores ^ 2) * variance_factor)
  critical_value <- qt(0.975, state_count - 1L)
  unit_factors <- c(rep(60, length(staffing_columns)), 100, 100)
  data.table(
    analysis = analysis, window = as.character(window), outcome = outcome_names,
    units = c(rep("minutes per resident day", length(staffing_columns)), "percent", "percent"),
    contributing_episodes = sample_size, contributing_states = state_count,
    estimate = estimate * unit_factors, standard_error = standard_error * unit_factors,
    lower_confidence_limit = (estimate - critical_value * standard_error) * unit_factors,
    upper_confidence_limit = (estimate + critical_value * standard_error) * unit_factors,
    probability_value = 2 * pt(-abs(estimate / standard_error), state_count - 1L)
  )
}
denominators <- function(changes, window) {
  data.table(
    window = window, matched_episodes = episode_count, valid_episodes = sum(changes$complete),
    excluded_episodes = sum(!changes$complete), nonpositive_window_denominator = sum(!changes$positive)
  )
}

windows <- list(
  "Days minus fourteen through minus eight" = -14:-8, "Exposure day" = 0L,
  "Days zero through three" = 0:3, "Days four through seven" = 4:7
)
primary_window <- "Days zero through three"
estimates <- list()
denominator_counts <- list()
for (window_name in names(windows)) {
  changes <- window_changes(windows[[window_name]])
  estimates[[length(estimates) + 1L]] <- estimate_changes(
    changes$changes, changes$complete, "Equal episode weights", window_name
  )
  denominator_counts[[window_name]] <- denominators(changes, window_name)
  if (window_name == primary_window) primary_changes <- changes
}

zero_hours <- census_above_capacity <- matrix(FALSE, episode_count, ncol(facility_positions))
for (day in -7:7) {
  zero <- day_values("total_nursing_hours", day) == 0
  above_capacity <- day_values("resident_count", day) > day_values("certified_bed_count", day)
  zero[is.na(zero)] <- FALSE
  above_capacity[is.na(above_capacity)] <- FALSE
  zero_hours <- zero_hours | zero
  census_above_capacity <- census_above_capacity | above_capacity
}
zero_hours[!active_members] <- FALSE
census_above_capacity[!active_members] <- FALSE
sensitivity_samples <- list(
  "Exclude episodes with zero hours" = rowSums(zero_hours) == 0L,
  "Exclude episodes with census above capacity" = rowSums(census_above_capacity) == 0L,
  "Exclude years 2020 and 2021" = !members$years %in% c(2020L, 2021L),
  "Adjust for baseline differences" = rep(TRUE, episode_count)
)
for (analysis_name in names(sensitivity_samples)) {
  selected <- primary_changes$complete & sensitivity_samples[[analysis_name]]
  estimates[[length(estimates) + 1L]] <- estimate_changes(
    primary_changes$changes, selected, analysis_name, primary_window,
    baseline_adjustment = analysis_name == "Adjust for baseline differences"
  )
}
nearest <- window_changes(0:3, nearest_only = TRUE)
estimates[[length(estimates) + 1L]] <- estimate_changes(
  nearest$changes, nearest$complete, "Nearest control", primary_window
)
denominator_counts[["Nearest control"]] <- denominators(nearest, "Days zero through three with nearest control")

for (day in relative_days) {
  changes <- window_changes(day)
  estimates[[length(estimates) + 1L]] <- estimate_changes(
    changes$changes, changes$complete, "Daily episode profile", day
  )
  window_label <- paste("Daily profile", day)
  denominator_counts[[window_label]] <- denominators(changes, window_label)
}
subsequent_exposure <- rbindlist(lapply(c(1L, 2L, 3L, 4L, 7L), function(day) {
  temperature <- (day_values("minimum_air_temperature", day) + day_values("maximum_air_temperature", day)) / 2
  exposed <- temperature <= 0 & day_values("precipitation_depth", day) >= 1
  exposed[is.na(exposed)] <- FALSE
  data.table(
    days_after_episode = day, exposed_facility_fraction = mean(exposed[, 1L]),
    control_facility_fraction = mean(average_controls(exposed))
  )
}))

total_change <- primary_changes$changes[primary_changes$complete, 1L]
state <- members$states[primary_changes$complete]
state_total <- drop(rowsum(total_change, state))
state_counts <- as.numeric(table(state))
state_count <- length(state_total)
sample_size <- length(total_change)
point_estimate <- mean(total_change)
observed_standard_error <- sqrt(state_count / (state_count - 1L) *
                                  sum((state_total - state_counts * point_estimate) ^ 2)) / sample_size
observed_statistic <- point_estimate / observed_standard_error
bootstrap_seed <- 20260918L
draw_count <- 5000L
set.seed(bootstrap_seed)
weights <- matrix(sample(c(-1L, 1L), state_count * draw_count, replace = TRUE), state_count, draw_count)
weighted_totals <- weights * state_total
bootstrap_means <- colSums(weighted_totals) / sample_size
bootstrap_errors <- sqrt(state_count / (state_count - 1L) *
                           colSums((weighted_totals - tcrossprod(state_counts, bootstrap_means)) ^ 2)) / sample_size
bootstrap_statistics <- bootstrap_means / bootstrap_errors
stopifnot(all(is.finite(bootstrap_statistics)))
extreme_draws <- sum(abs(bootstrap_statistics) >= abs(observed_statistic))
wild_bootstrap <- data.table(
  contributing_episodes = sample_size, contributing_states = state_count, draws = draw_count,
  seed = bootstrap_seed, observed_statistic = observed_statistic, extreme_draws = extreme_draws,
  probability_value = (extreme_draws + 1L) / (draw_count + 1L)
)

fwrite(rbindlist(estimates), file.path(output_directory, "matched estimates.csv"))
fwrite(rbindlist(denominator_counts), file.path(output_directory, "window denominators.csv"))
fwrite(subsequent_exposure, file.path(output_directory, "subsequent exposure.csv"))
fwrite(wild_bootstrap, file.path(output_directory, "wild cluster bootstrap.csv"))
