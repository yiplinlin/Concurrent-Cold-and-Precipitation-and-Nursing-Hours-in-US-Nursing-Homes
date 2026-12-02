source("02 Model functions.R")

panel <- read_analysis_panel()
design <- build_study_design(panel)
linked_measures <- fread(file.path("results", "transportation and inspection measures.csv"),
                         colClasses = c(facility_certification_number = "character"))
stopifnot(!anyDuplicated(linked_measures$facility_identifier))
facility_order <- unique(panel$facility_identifier)
link <- match(facility_order, linked_measures$facility_identifier)
stopifnot(!anyNA(link))
calendar <- sort(unique(as.Date(panel$calendar_date)))
facility <- design$facility
observation_date <- calendar[design$date_index + 1L]
transportation <- linked_measures$nearby_bus_stop[link][facility]
preparedness <- linked_measures$preparedness_deficiency[link][facility]
inspection_date <- as.Date(linked_measures$survey_date)[link][facility]
outcome_name <- "total_hours_per_resident_day"
outcomes <- design$outcomes[outcome_name]
design$outcomes <- NULL
rm(panel)
windows <- exposure_windows(names(design$predictors))
estimates <- list()
counts <- list()

state_influence <- function(model, weights, represented_states) {
  influence <- drop(model$state_scores[[outcome_name]] %*% t(model$inverse_crossproducts) %*% weights) * 60
  stopifnot(length(represented_states) == length(influence))
  setNames(influence, as.character(represented_states))
}

difference_between_groups <- function(models, state_codes, contrast) {
  weights <- windows[[contrast]]
  first <- state_influence(models[[1]], weights, state_codes[[1]])
  second <- state_influence(models[[2]], weights, state_codes[[2]])
  states <- union(names(first), names(second))
  contributions <- setNames(numeric(length(states)), states)
  contributions[names(first)] <- -first
  contributions[names(second)] <- contributions[names(second)] + second
  state_count <- length(states)
  observations <- sum(vapply(models, function(model) as.double(model$observations), numeric(1)))
  parameters <- sum(vapply(models, function(model) as.double(model$absorbed_parameters +
                                  nrow(model$coefficients)), numeric(1)))
  standard_error <- sqrt(sum(contributions^2) * (observations - 1) / (observations - parameters) *
                          state_count / (state_count - 1))
  difference <- sum(weights * (models[[2]]$coefficients[, outcome_name] - models[[1]]$coefficients[, outcome_name])) * 60
  critical <- qt(0.975, state_count - 1)
  data.table(group = "difference_one_minus_zero", contrast = contrast, estimate = difference,
             standard_error = standard_error, lower_limit = difference - critical * standard_error,
             upper_limit = difference + critical * standard_error,
             probability_value = 2 * pt(-abs(difference / standard_error), state_count - 1))
}

analyze_linked_groups <- function(label, indicator, start, end, specification) {
  date_range <- observation_date >= as.Date(start) & observation_date <= as.Date(end)
  eligible <- design$inclusion & date_range
  group_models <- vector("list", 2L)
  state_codes <- vector("list", 2L)
  group_results <- list()
  sample_counts <- list()
  for (group_value in c(0L, 1L, NA_integer_)) {
    included <- eligible & if (is.na(group_value)) is.na(indicator) else !is.na(indicator) & indicator == group_value
    group_label <- if (is.na(group_value)) "unclassified_or_outside_indicator_window" else as.character(group_value)
    exposure <- included & design$predictors$concurrent_cold_and_precipitation_same_day == 1
    sample_counts[[group_label]] <- data.table(
      analysis = label, group = group_label, facilities = uniqueN(facility[included]),
      facility_days = sum(included), states = uniqueN(design$state[included]), exposed_days = sum(exposure),
      exposed_facilities = uniqueN(facility[exposure]), exposed_states = uniqueN(design$state[exposure])
    )
    if (is.na(group_value)) next
    model <- fit_panel_model(design$predictors, outcomes, included, geographic_fixed_effects(design, specification),
                             design$state, design$time_block)
    group_models[[group_value + 1L]] <- model
    state_codes[[group_value + 1L]] <- sort(unique(design$state[included]))
    stopifnot(model$observations == sum(included))
    for (window in names(windows)) {
      result <- estimate_contrast(model, windows[[window]], outcome_name, window)
      group_results[[length(group_results) + 1L]] <- result[, .(
        group = group_label, contrast, estimate, standard_error, lower_limit, upper_limit, probability_value
      )]
    }
  }
  for (window in names(windows)) {
    group_results[[length(group_results) + 1L]] <- difference_between_groups(group_models, state_codes, window)
  }
  summary <- rbindlist(sample_counts)
  stopifnot(sum(summary$facility_days) == sum(eligible))
  list(estimates = rbindlist(group_results)[, analysis := label], counts = summary)
}

recent_preparedness <- preparedness
recent_preparedness[is.na(inspection_date) | observation_date > inspection_date + 730] <- NA_integer_
comparisons <- list(
  bus_access_all_years = list(transportation, "2019-01-01", "2025-12-31", "main"),
  bus_access_first_year = list(transportation, "2019-01-01", "2019-12-31", "main"),
  bus_access_within_state_and_day = list(transportation, "2019-01-01", "2025-12-31", "state_date"),
  prior_emergency_preparedness_deficiency = list(preparedness, "2020-01-01", "2025-12-31", "main"),
  emergency_inspection_within_two_years = list(recent_preparedness, "2020-01-01", "2025-12-31", "main")
)
for (name in names(comparisons)) {
  comparison <- do.call(analyze_linked_groups, c(list(name), comparisons[[name]]))
  estimates[[name]] <- comparison$estimates
  counts[[name]] <- comparison$counts
}
fwrite(rbindlist(estimates), file.path("results", "transportation and preparedness estimates.csv"))
fwrite(rbindlist(counts), file.path("results", "transportation and preparedness sample sizes.csv"))
