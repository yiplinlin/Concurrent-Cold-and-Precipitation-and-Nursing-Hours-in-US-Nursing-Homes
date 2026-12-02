library(data.table)

read_analysis_panel <- function(path = "data.parquet") {
  panel <- as.data.table(nanoparquet::read_parquet(path))
  setorder(panel, facility_identifier, calendar_date)
  calendar <- sort(unique(as.Date(panel$calendar_date)))
  facility_count <- uniqueN(panel$facility_identifier)
  if (anyDuplicated(panel[, .(facility_identifier, calendar_date)]) ||
      any(diff(calendar) != 1) || nrow(panel) != length(calendar) * facility_count) {
    stop("The analysis requires one record per facility and calendar day.")
  }
  panel
}

average_relative_days <- function(values, first_day, last_day, dates_per_facility) {
  offsets <- seq.int(first_day, last_day)
  average <- numeric(length(values))
  for (offset in offsets) {
    shifted <- shift(values, abs(offset), type = if (offset < 0) "lead" else "lag")
    average <- average + shifted / length(offsets)
  }
  position <- rep(seq_len(dates_per_facility), length.out = length(values))
  average[position - last_day < 1L | position - first_day > dates_per_facility] <- NA_real_
  average
}

spline_basis <- function(values, knots) {
  terms <- list(values)
  if (length(knots) > 2L) {
    last <- tail(knots, 1L)
    previous <- tail(knots, 2L)[1L]
    for (knot in head(knots, -2L)) {
      terms[[length(terms) + 1L]] <- (
        pmax(values - knot, 0)^3 -
        pmax(values - previous, 0)^3 * (last - knot) / (last - previous) +
        pmax(values - last, 0)^3 * (previous - knot) / (last - previous)
      ) / (last - knots[1L])^2
    }
  }
  terms
}

build_study_design <- function(panel) {
  calendar <- sort(unique(as.Date(panel$calendar_date)))
  dates_per_facility <- length(calendar)
  facility_count <- uniqueN(panel$facility_identifier)
  facility <- rep(seq_len(facility_count), each = dates_per_facility)
  date_index <- rep(seq_len(dates_per_facility) - 1L, facility_count)
  calendar_year <- rep(as.integer(format(calendar, "%Y")), facility_count)
  dates_month <- format(calendar, "%Y-%m")
  calendar_month <- rep(match(dates_month, unique(dates_month)), facility_count)
  weekday <- rep(as.integer(format(calendar, "%u")), facility_count)
  fixed_effects <- list(facility * 1000L + calendar_month, date_index, facility * 7L + weekday)
  air_temperature <- (panel$minimum_air_temperature + panel$maximum_air_temperature) / 2
  relative_humidity <- (panel$minimum_relative_humidity + panel$maximum_relative_humidity) / 2
  precipitation <- panel$precipitation_depth
  cold <- as.numeric(air_temperature <= 0)
  wet <- as.numeric(!is.na(precipitation) & precipitation >= 1)
  wet[!is.finite(air_temperature)] <- NA_real_
  basis_variables <- list(temperature = air_temperature,
                          logarithm_of_one_plus_precipitation = log1p(precipitation),
                          humidity = relative_humidity, wind = panel$wind_speed)
  knots <- lapply(basis_variables, function(values) {
    unique(as.numeric(quantile(values, c(0.05, 0.35, 0.65, 0.95), na.rm = TRUE)))
  })
  settings <- list(cold = cold, wet = wet, concurrent_cold_and_precipitation = cold * wet)
  for (variable in names(basis_variables)) {
    terms <- spline_basis(basis_variables[[variable]], knots[[variable]])
    names(terms) <- paste0(variable, "_basis_", seq_along(terms))
    settings <- c(settings, terms)
  }
  settings$particulate_matter_per_ten_units <- panel$fine_particulate_matter_concentration / 10
  settings$satellite_smoke_plume <- panel$satellite_smoke_plume_indicator
  predictors <- list()
  for (variable in names(settings)) {
    predictors[[paste0(variable, "_same_day")]] <- settings[[variable]]
    predictors[[paste0(variable, "_previous_days_one_to_three")]] <-
      average_relative_days(settings[[variable]], 1L, 3L, dates_per_facility)
  }
  residents <- panel$resident_count
  outcomes <- list(
    total_hours_per_resident_day = panel$total_nursing_hours / residents,
    certified_nursing_assistant_hours_per_resident_day =
      (panel$employed_certified_nursing_assistant_hours + panel$contract_certified_nursing_assistant_hours) / residents,
    registered_nurse_hours_per_resident_day =
      (panel$employed_registered_nurse_hours + panel$contract_registered_nurse_hours) / residents,
    licensed_practical_nurse_hours_per_resident_day =
      (panel$employed_licensed_practical_nurse_hours + panel$contract_licensed_practical_nurse_hours) / residents,
    employed_hours_per_resident_day = panel$total_employed_nursing_hours / residents,
    contract_hours_per_resident_day = panel$total_contract_nursing_hours / residents,
    resident_count = residents
  )
  assistant_hours <- outcomes$certified_nursing_assistant_hours_per_resident_day
  outcomes$assistant_minus_registered_nurse_hours_per_resident_day <-
    assistant_hours - outcomes$registered_nurse_hours_per_resident_day
  outcomes$assistant_minus_licensed_practical_nurse_hours_per_resident_day <-
    assistant_hours - outcomes$licensed_practical_nurse_hours_per_resident_day
  inclusion <- calendar_year >= 2019L & is.finite(residents) & residents > 0
  for (values in c(predictors, outcomes)) inclusion <- inclusion & is.finite(values)
  list(predictors = predictors, outcomes = outcomes, inclusion = inclusion, state = panel$state_code,
       time_block = date_index %/% 28L, fixed_effects = fixed_effects, facility = facility,
       date_index = date_index, calendar_year = calendar_year, dates_per_facility = dates_per_facility,
       temperature = air_temperature, precipitation = precipitation, knots = knots)
}

geographic_fixed_effects <- function(design, specification = "main") {
  effects <- design$fixed_effects
  if (specification == "state_date") {
    effects[[2L]] <- as.integer(design$state * 100000 + design$date_index)
  }
  if (specification %in% c("aligned_four_weeks", "state_week", "baseline_state_week")) {
    effects[[1L]] <- design$facility * 1000L + design$time_block
    state_week <- as.integer(design$state * 10000 + design$date_index %/% 7L)
    if (specification == "state_week") effects[[4L]] <- state_week
    if (specification == "baseline_state_week") effects[[2L]] <- state_week
  }
  effects
}

fit_panel_model <- function(predictors, outcomes, inclusion, fixed_effects, state, time_block,
                            retain_predictors = FALSE) {
  valid <- inclusion
  for (values in c(predictors, outcomes)) valid <- valid & is.finite(values)
  rows <- which(valid)
  observations <- length(rows)
  effects <- lapply(fixed_effects, function(values) values[rows])
  if (!length(effects)) effects <- list(rep.int(1L, observations))
  absorbed_parameters <- sum(vapply(effects, uniqueN, integer(1L))) - length(effects) + 1L
  state_group <- match(state[rows], sort(unique(state[rows])))
  block_group <- match(time_block[rows], sort(unique(time_block[rows])))
  state_count <- max(state_group)
  block_count <- max(block_group)
  group <- (state_group - 1L) * block_count + block_group
  group_count <- state_count * block_count
  occupied <- split(seq_along(rows), group)
  residualized <- list()
  all_variables <- c(predictors, outcomes)
  batches <- split(seq_along(all_variables), (seq_along(all_variables) - 1L) %/% 8L)
  for (batch in batches) {
    values <- lapply(all_variables[batch], function(column) as.numeric(column[rows]))
    deviations <- vapply(values, sd, numeric(1L))
    scales <- ifelse(deviations > 1e-12, deviations, 1)
    values <- Map("/", values, scales)
    values <- fixest::demean(values, effects, as.matrix = FALSE, nthreads = 4L,
                              tol = 1e-11, iter = 600, notes = FALSE, na.rm = FALSE)
    if (!is.list(values)) values <- list(as.numeric(values))
    residualized[names(all_variables)[batch]] <- Map("*", values, scales)
  }
  predictor_count <- length(predictors)
  outcome_count <- length(outcomes)
  predictor_sums <- array(0, c(predictor_count, predictor_count, group_count))
  outcome_sums <- array(0, c(predictor_count, outcome_count, group_count))
  for (group_label in names(occupied)) {
    group_index <- as.integer(group_label)
    indices <- occupied[[group_label]]
    for (start in seq.int(1L, length(indices), by = 4096L)) {
      section <- indices[seq.int(start, min(start + 4095L, length(indices)))]
      variables <- do.call(cbind, lapply(residualized, "[", section))
      exposure_matrix <- variables[, seq_len(predictor_count), drop = FALSE]
      response_matrix <- variables[, predictor_count + seq_len(outcome_count), drop = FALSE]
      predictor_sums[, , group_index] <- predictor_sums[, , group_index] + crossprod(exposure_matrix)
      outcome_sums[, , group_index] <- outcome_sums[, , group_index] + crossprod(exposure_matrix, response_matrix)
    }
  }
  crossproducts <- matrix(rowSums(matrix(predictor_sums, ncol = group_count)), predictor_count)
  scales <- sqrt(diag(crossproducts) / observations)
  inverse_crossproducts <- solve(crossproducts / outer(scales, scales)) / outer(scales, scales)
  coefficients <- inverse_crossproducts %*% matrix(rowSums(matrix(outcome_sums, ncol = group_count)), predictor_count)
  dimnames(coefficients) <- list(names(predictors), names(outcomes))
  scores <- outcome_sums
  for (index in seq_len(group_count)) {
    scores[, , index] <- outcome_sums[, , index] - predictor_sums[, , index] %*% coefficients
  }
  correction <- (observations - 1) / (observations - absorbed_parameters - predictor_count)
  state_indices <- rep(seq_len(state_count), each = block_count)
  block_indices <- rep(seq_len(block_count), state_count)
  state_covariance <- two_way_covariance <- state_scores <- list()
  observed_groups <- length(occupied)
  for (index in seq_along(outcomes)) {
    outcome <- names(outcomes)[index]
    grouped <- matrix(scores[, index, ], nrow = predictor_count)
    by_state <- rowsum(t(grouped), state_indices, reorder = FALSE)
    by_block <- rowsum(t(grouped), block_indices, reorder = FALSE)
    state_scores[[outcome]] <- by_state
    state_meat <- state_count / (state_count - 1) * crossprod(by_state)
    two_way_meat <- state_meat + block_count / (block_count - 1) * crossprod(by_block) -
      observed_groups / (observed_groups - 1) * tcrossprod(grouped)
    state_covariance[[outcome]] <- correction * inverse_crossproducts %*% state_meat %*% inverse_crossproducts
    covariance <- correction * inverse_crossproducts %*% two_way_meat %*% inverse_crossproducts
    covariance <- (covariance + t(covariance)) / 2
    decomposition <- eigen(covariance, symmetric = TRUE)
    if (any(decomposition$values < 0)) {
      covariance <- tcrossprod(sweep(decomposition$vectors, 2L, sqrt(pmax(0, decomposition$values)), "*"))
    }
    two_way_covariance[[outcome]] <- covariance
  }
  model <- list(coefficients = coefficients, state_covariance = state_covariance,
                two_way_covariance = two_way_covariance, state_scores = state_scores,
                inverse_crossproducts = inverse_crossproducts, observations = observations,
                absorbed_parameters = absorbed_parameters, state_degrees = state_count - 1L,
                two_way_degrees = min(state_count, block_count) - 1L)
  if (retain_predictors) {
    model$residualized_predictors <- residualized[names(predictors)]
    model$residualized_outcome <- residualized[[names(outcomes)[1L]]]
    model$used_rows <- rows
    model$state_group <- state_group
    model$absorbed_groups <- effects
  }
  model
}

contrast_weights <- function(predictor_names, terms, weights = 1) {
  stopifnot(all(terms %in% predictor_names))
  contrast <- setNames(numeric(length(predictor_names)), predictor_names)
  contrast[terms] <- weights
  contrast
}

exposure_windows <- function(predictor_names, exposure = "concurrent_cold_and_precipitation") {
  current <- paste0(exposure, "_same_day")
  previous <- paste0(exposure, "_previous_days_one_to_three")
  list(same_day = contrast_weights(predictor_names, current),
       cumulative_days_zero_to_three = contrast_weights(predictor_names, c(current, previous)))
}

estimate_contrast <- function(fit, weights, outcome, label, scale = 60) {
  names_in_model <- rownames(fit$coefficients)
  if (!is.null(names(weights))) weights <- weights[names_in_model]
  stopifnot(length(weights) == length(names_in_model), all(is.finite(weights)))
  estimate <- sum(weights * fit$coefficients[, outcome])
  standard_error <- sqrt(max(0, drop(crossprod(weights, fit$state_covariance[[outcome]] %*% weights))))
  two_way_error <- sqrt(max(0, drop(crossprod(weights, fit$two_way_covariance[[outcome]] %*% weights))))
  critical <- qt(0.975, fit$state_degrees)
  two_way_critical <- qt(0.975, fit$two_way_degrees)
  data.table(outcome = outcome, contrast = label, observations = fit$observations,
             estimate = estimate * scale, standard_error = standard_error * scale,
             lower_limit = (estimate - critical * standard_error) * scale,
             upper_limit = (estimate + critical * standard_error) * scale,
             probability_value = 2 * pt(-abs(estimate / standard_error), fit$state_degrees),
             two_way_lower_limit = (estimate - two_way_critical * two_way_error) * scale,
             two_way_upper_limit = (estimate + two_way_critical * two_way_error) * scale,
             two_way_probability_value = 2 * pt(-abs(estimate / two_way_error), fit$two_way_degrees))
}
