library(data.table)

output_directory <- file.path("results", "matched episodes")
coverage <- readRDS(file.path(output_directory, "eligible episode characteristics.rds"))
episodes <- coverage$episodes
matched <- episodes$matching_status == "Matched"
groups <- list(
  "All eligible" = rep(TRUE, nrow(episodes)),
  "Matched" = matched,
  "Unmatched" = !matched,
  "No same-state same-date control" = episodes$matching_status == "No same-state same-date control",
  "Outside matching calipers" = episodes$matching_status == "Outside matching calipers"
)
describe <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) {
    return(data.table(observations = 0L, mean = NA_real_, standard_deviation = NA_real_,
                      tenth_percentile = NA_real_, first_quartile = NA_real_, median = NA_real_,
                      third_quartile = NA_real_, ninetieth_percentile = NA_real_))
  }
  percentiles <- quantile(values, c(0.10, 0.25, 0.50, 0.75, 0.90), names = FALSE, type = 7)
  data.table(
    observations = length(values), mean = mean(values), standard_deviation = sd(values),
    tenth_percentile = percentiles[1L], first_quartile = percentiles[2L], median = percentiles[3L],
    third_quartile = percentiles[4L], ninetieth_percentile = percentiles[5L]
  )
}
standardized_difference <- function(first_group, second_group) {
  (mean(first_group) - mean(second_group)) / sqrt((var(first_group) + var(second_group)) / 2)
}

description_variables <- c(coverage$matching_variables, "prior_resident_count", "precipitation_depth",
                           "same_state_date_candidates", "candidates_within_all_calipers")
summaries <- distributions <- differences <- list()
for (variable in description_variables) {
  values <- episodes[[variable]]
  for (group_name in names(groups)) {
    in_group <- groups[[group_name]]
    summaries[[length(summaries) + 1L]] <- cbind(
      data.table(group = group_name, variable = variable, episodes = sum(in_group)), describe(values[in_group])
    )
  }
  differences[[variable]] <- data.table(
    variable = variable, standardized_mean_difference = standardized_difference(values[matched], values[!matched])
  )
  breaks <- unique(as.numeric(quantile(values, seq(0, 1, length.out = 21L), na.rm = TRUE)))
  if (length(breaks) < 2L) next
  for (group_name in c("Matched", "Unmatched")) {
    group_values <- values[groups[[group_name]]]
    counts <- tabulate(findInterval(group_values, breaks, rightmost.closed = TRUE), nbins = length(breaks) - 1L)
    stopifnot(sum(counts) == length(group_values))
    distributions[[length(distributions) + 1L]] <- data.table(
      variable = variable, group = group_name, lower_bin_boundary = head(breaks, -1L),
      upper_bin_boundary = tail(breaks, -1L), episodes = counts, fraction = counts / length(group_values)
    )
  }
}
balance <- list()
for (stage in c("Same state and date before calipers", "After matching")) {
  after_calipers <- stage == "After matching"
  included <- if (after_calipers) matched else episodes$same_state_date_candidates > 0L
  control_values <- if (after_calipers) coverage$after_matching else coverage$before_matching
  for (variable in coverage$matching_variables) {
    exposed_values <- episodes[[variable]][included]
    comparison_values <- control_values[included, variable]
    balance[[length(balance) + 1L]] <- data.table(
      stage = stage, variable = variable, episodes = sum(included), exposed_mean = mean(exposed_values),
      control_mean = mean(comparison_values),
      standardized_mean_difference = standardized_difference(exposed_values, comparison_values)
    )
  }
}
stratified_rates <- rbindlist(lapply(c("state_code", "calendar_year", "census_region"), function(grouping) {
  grouped <- episodes[, .(
    eligible_episodes = .N, matched_episodes = sum(matching_status == "Matched"),
    matched_percent = 100 * mean(matching_status == "Matched"),
    without_same_state_date_control = sum(matching_status == "No same-state same-date control"),
    outside_matching_calipers = sum(matching_status == "Outside matching calipers")
  ), by = grouping]
  grouped[, category := as.character(get(grouping))]
  grouped[, (grouping) := NULL]
  grouped[, stratifying_variable := grouping]
  grouped
}))
distance_variables <- c("minimum_distance", "mean_selected_distance", "candidates_within_all_calipers")
distance_summaries <- rbindlist(lapply(distance_variables, function(variable) {
  cbind(data.table(variable = variable), describe(episodes[[variable]][matched]))
}))

fwrite(rbindlist(summaries), file.path(output_directory, "eligible episode summaries.csv"))
fwrite(rbindlist(differences), file.path(output_directory, "matched and unmatched differences.csv"))
fwrite(rbindlist(distributions), file.path(output_directory, "covariate distributions.csv"))
fwrite(rbindlist(balance), file.path(output_directory, "matching balance.csv"))
fwrite(stratified_rates, file.path(output_directory, "stratified matching rates.csv"))
fwrite(distance_summaries, file.path(output_directory, "matching distances.csv"))
