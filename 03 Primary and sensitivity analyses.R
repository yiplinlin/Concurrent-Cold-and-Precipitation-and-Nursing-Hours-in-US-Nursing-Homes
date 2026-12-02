source("02 Model functions.R")
source("05 Inference functions.R")

panel <- read_analysis_panel()
design <- build_study_design(panel)
dir.create("results", showWarnings = FALSE)
dir.create("results/models", showWarnings = FALSE)
specifications <- c(
  "main", "state_date", "aligned_four_weeks", "state_week", "without_texas",
  "without_pandemic_years", "positive_nursing_hours", "resident_count_within_beds",
  "pooled", "fixed_effects_only", "extended_lags", "future_weather",
  "cold_two_degrees", "precipitation_five_millimeters", "staffing_components",
  "binary_without_pollution_main", "binary_without_pollution_state_week",
  "continuous_without_pollution_main", "continuous_without_pollution_state_week",
  "baseline_employed_staffing_main", "baseline_employed_staffing_state_week",
  "baseline_contract_use_main", "baseline_contract_use_state_week"
)
main_outcomes <- names(design$outcomes)
component_columns <- as.vector(outer(
  c("employed", "contract"),
  c("registered_nurse_hours", "licensed_practical_nurse_hours", "certified_nursing_assistant_hours"),
  paste, sep = "_"
))
component_outcomes <- paste0(component_columns, "_per_resident_day")
all_contrasts <- list()
all_bootstraps <- list()
all_pulses <- list()
temperature_contrasts <- list()
all_variation <- list()
all_influence <- list()
for (specification in specifications) {
  predictors <- design$predictors
  outcomes <- design$outcomes[seq_len(7L)]
  inclusion <- design$inclusion
  effects <- geographic_fixed_effects(design, specification)
  interaction <- "concurrent_cold_and_precipitation"
  factor <- 1
  suffix <- ""
  if (specification == "main") outcomes <- design$outcomes
  if (specification == "without_texas") inclusion <- inclusion & design$state != 48L
  if (specification == "without_pandemic_years") inclusion <- inclusion & !design$calendar_year %in% c(2020L, 2021L)
  if (specification == "positive_nursing_hours") inclusion <- inclusion & panel$total_nursing_hours > 0
  if (specification == "resident_count_within_beds") inclusion <- inclusion & panel$resident_count <= panel$certified_bed_count
  if (specification %in% c("pooled", "fixed_effects_only")) {
    predictors <- predictors[grepl("^(cold_|wet_|concurrent_cold_and_precipitation_)", names(predictors))]
    outcomes <- design$outcomes
    if (specification == "pooled") effects <- list()
  }
  if (specification %in% c("extended_lags", "future_weather")) {
    windows <- list(previous_days_four_to_seven = c(4L, 7L))
    if (specification == "future_weather") {
      windows$following_days_one_to_three <- c(-3L, -1L)
      windows$following_days_four_to_seven <- c(-7L, -4L)
      outcomes <- design$outcomes[c(1L, 2L, 5L, 6L, 7L)]
    }
    for (window in names(windows)) {
      for (term in grep("_same_day$", names(design$predictors), value = TRUE)) {
        name <- sub("same_day$", window, term)
        predictors[[name]] <- average_relative_days(predictors[[term]], windows[[window]][1L],
                                                    windows[[window]][2L], design$dates_per_facility)
      }
    }
    inclusion <- design$calendar_year >= 2019L & panel$resident_count > 0
  }
  if (specification %in% c("cold_two_degrees", "precipitation_five_millimeters")) {
    cold_cutoff <- if (specification == "cold_two_degrees") 2 else 0
    precipitation_cutoff <- if (specification == "precipitation_five_millimeters") 5 else 1
    cold <- as.numeric(design$temperature <= cold_cutoff)
    wet <- as.numeric(!is.na(design$precipitation) & design$precipitation >= precipitation_cutoff)
    wet[!is.finite(design$temperature)] <- NA_real_
    indicators <- list(cold = cold, wet = wet, concurrent_cold_and_precipitation = cold * wet)
    for (name in names(indicators)) {
      predictors[[paste0(name, "_same_day")]] <- indicators[[name]]
      predictors[[paste0(name, "_previous_days_one_to_three")]] <-
        average_relative_days(indicators[[name]], 1L, 3L, design$dates_per_facility)
    }
  }
  if (specification == "staffing_components") {
    outcomes <- design$outcomes[seq_len(6L)]
    for (column in component_columns) {
      outcomes[[paste0(column, "_per_resident_day")]] <- panel[[column]] / panel$resident_count
    }
    outcomes$logarithm_of_nursing_hours <- suppressWarnings(log(panel$total_nursing_hours))
    outcomes$logarithm_of_resident_count <- suppressWarnings(log(panel$resident_count))
    outcomes$logarithm_of_hours_per_resident_day <- outcomes$logarithm_of_nursing_hours - outcomes$logarithm_of_resident_count
  }
  if (grepl("without_pollution", specification)) {
    predictors <- predictors[!grepl("^(particulate_matter_|satellite_smoke_)", names(predictors))]
    if (endsWith(specification, "state_week")) effects <- geographic_fixed_effects(design, "state_week")
    if (startsWith(specification, "continuous")) {
      freezing <- pmax(-design$temperature, 0)
      product <- freezing * log1p(design$precipitation)
      interaction <- "freezing_severity_by_precipitation"
      factor <- 5 * log1p(5)
      predictors <- predictors[!startsWith(names(predictors), "concurrent_cold_and_precipitation_")]
      for (name in c("freezing_severity", interaction)) {
        values <- if (name == interaction) product else freezing
        predictors[[paste0(name, "_same_day")]] <- values
        predictors[[paste0(name, "_previous_days_one_to_three")]] <-
          average_relative_days(values, 1L, 3L, design$dates_per_facility)
      }
    }
  }
  if (startsWith(specification, "baseline_")) {
    baseline <- design$calendar_year == 2018L
    facility_sum <- function(column) drop(rowsum(column[baseline], design$facility[baseline], reorder = TRUE))
    if (startsWith(specification, "baseline_employed")) {
      moderator <- facility_sum(panel$total_employed_nursing_hours) / facility_sum(panel$resident_count)
      suffix <- "_by_baseline_employed_staffing"
    } else {
      moderator <- as.numeric(facility_sum(panel$total_contract_nursing_hours) > 0)
      suffix <- "_by_baseline_contract_use"
    }
    centered <- rep(moderator - mean(moderator), each = design$dates_per_facility)
    for (term in names(design$predictors)) predictors[[paste0(term, suffix)]] <- predictors[[term]] * centered
    outcomes <- design$outcomes[c(1L, 2L, 5L, 6L)]
    if (endsWith(specification, "state_week")) effects <- geographic_fixed_effects(design, "baseline_state_week")
  }
  inclusion[is.na(inclusion)] <- FALSE
  retain <- specification %in% c("main", "state_date", "future_weather", "binary_without_pollution_main",
                                 "binary_without_pollution_state_week")
  model <- fit_panel_model(predictors, outcomes, inclusion, effects, design$state, design$time_block, retain)
  terms <- rownames(model$coefficients)
  windows <- list(same_day = "same_day", cumulative_days_zero_to_three = c("same_day", "previous_days_one_to_three"))
  if (specification %in% c("extended_lags", "future_weather")) {
    windows$cumulative_days_zero_to_seven <- c(windows$cumulative_days_zero_to_three, "previous_days_four_to_seven")
  }
  if (specification == "future_weather") {
    windows$following_days_one_to_three <- "following_days_one_to_three"
    windows$following_days_four_to_seven <- "following_days_four_to_seven"
    leads <- match(paste0(interaction, "_", c("following_days_one_to_three", "following_days_four_to_seven")), terms)
    joint_tests <- lapply(names(outcomes), function(outcome) {
      covariance <- model$state_covariance[[outcome]][leads, leads]
      coefficients <- model$coefficients[leads, outcome]
      dimensions <- qr(covariance)$rank
      statistic <- drop(crossprod(coefficients, solve(covariance, coefficients))) / dimensions
      data.table(outcome = outcome, statistic = statistic, numerator_degrees = dimensions,
                 denominator_degrees = model$state_degrees,
                 probability_value = pf(statistic, dimensions, model$state_degrees, lower.tail = FALSE))
    })
    fwrite(rbindlist(joint_tests), "results/joint future weather tests.csv")
  }
  for (window in names(windows)) {
    weights <- contrast_weights(terms, paste0(interaction, "_", windows[[window]], suffix), factor)
    rows <- lapply(names(outcomes), function(outcome) {
      scale <- if (outcome == "resident_count" || startsWith(outcome, "logarithm_of_")) 1 else 60
      estimate_contrast(model, weights, outcome, window, scale)
    })
    all_contrasts[[paste(specification, window)]] <- rbindlist(rows)[, model := specification]
  }
  if (specification %in% c("main", "state_date")) {
    diagnostics <- information_diagnostics(model, design)
    all_variation[[specification]] <- diagnostics$variation[, model := specification]
    all_influence[[specification]] <- diagnostics$influence[, model := specification]
  }
  if (retain && specification != "state_date") {
    bootstrap_windows <- exposure_windows(terms)
    if (specification != "main") bootstrap_windows <- bootstrap_windows["cumulative_days_zero_to_three"]
    for (window in names(bootstrap_windows)) {
      sequence_name <- if (specification == "future_weather") "timing" else if (specification == "main" &&
        window == "cumulative_days_zero_to_three") "four_day" else "same_day"
      all_bootstraps[[paste(specification, window)]] <-
        wild_cluster_probability(model, bootstrap_windows[[window]], sequence_name)[, `:=`(model = specification, contrast = window)]
    }
  }
  if (specification == "main") {
    for (delay in 0:3) {
      term <- if (delay == 0) "same_day" else "previous_days_one_to_three"
      weights <- contrast_weights(terms, paste0(interaction, "_", term), if (delay == 0) 1 else 1 / 3)
      for (outcome in main_outcomes[1:6]) {
        all_pulses[[paste(delay, outcome)]] <- estimate_contrast(model, weights, outcome, paste0("day_", delay))
      }
    }
    for (target in c(-5, 30)) {
      change <- vapply(spline_basis(c(15, target), design$knots$temperature), diff, numeric(1L))
      for (window in c("same_day", "four_day_history")) {
        periods <- if (window == "same_day") "same_day" else c("same_day", "previous_days_one_to_three")
        weights <- setNames(numeric(length(terms)), terms)
        for (period in periods) {
          weights[paste0("temperature_basis_", seq_along(change), "_", period)] <- change
          if (target <= 0) weights[paste0("cold_", period)] <- 1
        }
        for (outcome in main_outcomes[1:2]) {
          label <- paste("temperature", target, "versus_15", window, sep = "_")
          temperature_contrasts[[paste(label, outcome)]] <- estimate_contrast(model, weights, outcome, label)
        }
      }
    }
  }
  if (specification %in% c("main", "state_date")) {
    model[c("absorbed_groups", "residualized_predictors", "residualized_outcome", "used_rows", "state_group")] <- NULL
    saveRDS(model, file.path("results/models", paste0(specification, ".rds")))
  }
  rm(model, predictors, outcomes)
  invisible(gc())
}
combined <- rbindlist(all_contrasts)
fwrite(combined, "results/model contrasts.csv")
fwrite(rbindlist(all_bootstraps), "results/cluster bootstrap.csv")
fwrite(rbindlist(all_variation), "results/exposure variation.csv")
influence <- rbindlist(all_influence)
fwrite(influence, "results/state influence.csv")
fwrite(influence[, .(effective_states = 1 / sum(information_share^2),
                      largest_state_share = max(information_share),
                      information_per_day = first(information_per_day)), by = .(model, contrast)],
       "results/information across states.csv")
primary <- influence[model == "main"]
geographic <- influence[model == "state_date"]
paired <- merge(primary, geographic, by = c("state_code", "contrast"), suffixes = c("_primary", "_geographic"))
paired <- paired[, .(standard_error = sqrt(sum((influence_minutes_geographic - influence_minutes_primary)^2))),
                 by = contrast]
estimates <- dcast(combined[model %in% c("state_date", "main") & outcome == main_outcomes[1L]],
                   contrast ~ model, value.var = "estimate")
paired <- merge(paired, estimates, by = "contrast")
degrees <- uniqueN(design$state[design$inclusion]) - 1L
paired[, difference := state_date - main]
paired[, `:=`(lower_limit = difference - qt(0.975, degrees) * standard_error,
              upper_limit = difference + qt(0.975, degrees) * standard_error,
              probability_value = 2 * pt(-abs(difference / standard_error), degrees),
              percent_attenuation = 100 * (1 - state_date / main))]
fwrite(paired, "results/paired geographic comparisons.csv")
fwrite(rbindlist(all_pulses), "results/lagged changes.csv")
designated <- rbindlist(temperature_contrasts)[, model := "main"]
fwrite(designated, "results/temperature contrasts.csv")
percent <- copy(combined[model == "staffing_components" & contrast == "same_day" & startsWith(outcome, "logarithm_of_")])
for (field in c("estimate", "lower_limit", "upper_limit", "two_way_lower_limit", "two_way_upper_limit")) {
  set(percent, j = field, value = 100 * expm1(percent[[field]]))
}
setnames(percent, "standard_error", "standard_error_on_logarithmic_scale")
fwrite(percent, "results/percentage changes.csv")
families <- list(
  designated_weather = rbindlist(list(designated, combined[model == "main" & outcome %in% main_outcomes[1:2]]),
                                 use.names = TRUE),
  employment_components = combined[model == "staffing_components" & outcome %in% component_outcomes],
  additional_weather = combined[grepl("without_pollution", model) & outcome %in% main_outcomes[1:2]]
)
adjusted <- rbindlist(families, idcol = "family")
adjusted[, adjusted_probability_value := p.adjust(probability_value, method = "holm"), by = family]
fwrite(adjusted, "results/weather and staffing multiple comparisons.csv")
