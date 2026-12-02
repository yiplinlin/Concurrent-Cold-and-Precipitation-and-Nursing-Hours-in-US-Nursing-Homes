source("02 Model functions.R")

panel <- read_analysis_panel()
design <- build_study_design(panel)
dir.create("results", showWarnings = FALSE)
regions <- list(
  Northeast = c(9, 23, 25, 33, 44, 50, 34, 36, 42),
  Midwest = c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46),
  South = c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48),
  West = c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53)
)
outcomes <- design$outcomes[1:2]
rows <- list()
definitions <- list()
regional_support <- list()
region_degrees <- list()
for (region in names(regions)) {
  selected <- design$inclusion & design$state %in% regions[[region]]
  regional_support[[region]] <- data.table(region = region, facilities = uniqueN(design$facility[selected]),
    days = sum(selected), states = uniqueN(design$state[selected]),
    jointly_exposed_days = sum(design$predictors$concurrent_cold_and_precipitation_same_day[selected]))
}
fwrite(rbindlist(regional_support), "results/regional support.csv")
fit_selected <- function(predictors, outcomes, selected, model) {
  fit_panel_model(predictors, outcomes, selected, geographic_fixed_effects(design, model),
                  design$state, design$time_block)
}
for (region in names(regions)) {
  for (model_name in c("main", "state_date")) {
    selected <- design$inclusion & design$state %in% regions[[region]]
    fitted <- fit_selected(design$predictors, outcomes, selected, model_name)
    region_degrees[[region]] <- fitted$state_degrees
    windows <- exposure_windows(rownames(fitted$coefficients))
    for (window in names(windows)) {
      for (outcome in names(outcomes)) {
        rows[[paste("region", region, model_name, outcome, window)]] <-
          estimate_contrast(fitted, windows[[window]], outcome, window)[,
            `:=`(analysis = "region", model = model_name, region = region, window = window)]
      }
    }
  }
}
regional_rows <- rbindlist(rows)
regional_tests <- list()
for (model_name in c("main", "state_date")) {
  for (window_name in unique(regional_rows$window)) {
    for (outcome_name in names(outcomes)) {
      selected <- regional_rows[model == model_name & outcome == outcome_name & window == window_name]
      differences <- cbind(-1, diag(3))
      estimates <- drop(differences %*% selected$estimate)
      covariance <- differences %*% diag(selected$standard_error^2) %*% t(differences)
      statistic <- drop(crossprod(estimates, solve(covariance, estimates))) / 3
      degrees <- min(unlist(region_degrees))
      regional_tests[[paste(model_name, window_name, outcome_name)]] <- data.table(
        model = model_name, window = window_name, outcome = outcome_name, statistic = statistic,
        numerator_degrees = 3L, denominator_degrees = degrees,
        probability_value = pf(statistic, 3L, degrees, lower.tail = FALSE), family = "four_region_heterogeneity")
    }
  }
}
heavy <- as.numeric(design$precipitation >= 5)
heavy[!is.finite(design$temperature) | !is.finite(design$precipitation)] <- NA_real_
heavy_terms <- list(heavy_precipitation = heavy, cold_with_heavy_precipitation = heavy * (design$temperature <= 0))
predictors <- design$predictors
for (term in names(heavy_terms)) {
  predictors[[paste0(term, "_same_day")]] <- heavy_terms[[term]]
  predictors[[paste0(term, "_previous_days_one_to_three")]] <-
    average_relative_days(heavy_terms[[term]], 1L, 3L, design$dates_per_facility)
}
for (model_name in c("main", "state_date")) {
  fitted <- fit_selected(predictors, outcomes, design$inclusion, model_name)
  usual <- exposure_windows(names(predictors))
  additional <- exposure_windows(names(predictors), "cold_with_heavy_precipitation")
  for (window in names(usual)) {
    contrasts <- list(one_to_under_five_millimeters = usual[[window]],
                      at_least_five_millimeters = usual[[window]] + additional[[window]],
                      heavier_minus_lighter_precipitation = additional[[window]])
    for (contrast in names(contrasts)) {
      for (outcome in names(outcomes)) {
        rows[[paste("intensity", model_name, contrast, window, outcome)]] <-
          estimate_contrast(fitted, contrasts[[contrast]], outcome, contrast)[,
            `:=`(analysis = "precipitation_intensity", model = model_name, window = window)]
      }
    }
  }
}
facility_average <- function(values, usable) {
  values[!usable] <- NA_real_
  colMeans(matrix(values, design$dates_per_facility), na.rm = TRUE)
}
reference <- design$calendar_year == 2018L & is.finite(panel$resident_count) & panel$resident_count > 0
moderators <- list(
  cold_day_frequency = facility_average(as.numeric(design$temperature <= 0),
                                        design$calendar_year >= 2019L & is.finite(design$temperature)),
  baseline_total_staffing = facility_average(outcomes[[1L]], reference & is.finite(outcomes[[1L]]))
)
for (name in names(moderators)) {
  values <- moderators[[name]]
  center <- mean(values)
  unit <- if (name == "cold_day_frequency") 0.1 else 1
  percentiles <- as.numeric(quantile(values, c(0.1, 0.5, 0.9)))
  definitions[[name]] <- data.table(moderator = name, mean = center, increment = unit,
    tenth_percentile = percentiles[1L], median = percentiles[2L], ninetieth_percentile = percentiles[3L],
    minimum = min(values), maximum = max(values))
  centered <- rep((values - center) / unit, each = design$dates_per_facility)
  interactions <- lapply(design$predictors, "*", centered)
  names(interactions) <- paste0(names(interactions), "_by_", name)
  predictors <- c(design$predictors, interactions)
  for (model_name in c("main", "state_date")) {
    fitted <- fit_selected(predictors, outcomes, design$inclusion, model_name)
    windows <- exposure_windows(names(predictors))
    for (window in names(windows)) {
      overall <- windows[[window]]
      interaction <- setNames(c(numeric(length(interactions)), head(overall, length(interactions))), names(overall))
      contrasts <- list(
        moderator_increment = interaction,
        at_tenth_percentile = overall + interaction * (percentiles[1L] - center) / unit,
        at_median = overall + interaction * (percentiles[2L] - center) / unit,
        at_ninetieth_percentile = overall + interaction * (percentiles[3L] - center) / unit,
        ninetieth_minus_tenth_percentile = interaction * (percentiles[3L] - percentiles[1L]) / unit
      )
      for (contrast in names(contrasts)) {
        for (outcome in names(outcomes)) {
          rows[[paste(name, model_name, contrast, window, outcome)]] <-
            estimate_contrast(fitted, contrasts[[contrast]], outcome, contrast)[,
              `:=`(analysis = name, model = model_name, window = window)]
        }
      }
    }
  }
}
fwrite(rbindlist(definitions), "results/definitions of staffing and climate modifiers.csv")
low_outcomes <- list()
low_rates <- list()
missing_groups <- list()
for (outcome in names(design$outcomes)[1:4]) {
  values <- design$outcomes[[outcome]]
  yearly_values <- matrix(values, design$dates_per_facility)
  yearly_values[!matrix(design$inclusion, design$dates_per_facility)] <- NA_real_
  years <- head(design$calendar_year, design$dates_per_facility)
  annual_mean <- yearly_values
  for (year in 2019:2025) {
    days <- years == year
    annual_mean[days, ] <- rep(colMeans(yearly_values[days, , drop = FALSE], na.rm = TRUE), each = sum(days))
  }
  baseline <- facility_average(values, reference & is.finite(values))
  thresholds <- list(annual_eighty_percent = as.vector(annual_mean) * 0.8,
                     baseline_eighty_percent = rep(baseline * 0.8, each = design$dates_per_facility))
  if (outcome %in% names(outcomes)) thresholds$annual_ninety_percent <- as.vector(annual_mean) * 0.9
  for (threshold in names(thresholds)) {
    cut <- thresholds[[threshold]]
    valid_threshold <- is.finite(cut) & cut > 0
    name <- paste(outcome, threshold, sep = "_")
    low <- as.numeric(values < cut)
    low[!valid_threshold | !is.finite(values)] <- NA_real_
    low_outcomes[[name]] <- low
    missing <- which(design$inclusion & !is.finite(low))
    group <- which(vapply(missing_groups, identical, logical(1), missing))
    if (!length(group)) {
      group <- length(missing_groups) + 1L
      missing_groups[[group]] <- missing
    }
    low_rates[[name]] <- data.table(outcome = name, days = sum(design$inclusion) - length(missing),
      low_days = sum(low[design$inclusion], na.rm = TRUE), group = group,
      facilities_with_zero_baseline = sum(baseline == 0), invalid_threshold_days = sum(design$inclusion & !valid_threshold))
  }
}
low_rates <- rbindlist(low_rates)[, low_percent := 100 * low_days / days]
fwrite(low_rates, "results/low staffing day frequencies.csv")
for (group_number in seq_along(missing_groups)) {
  selected_outcomes <- low_outcomes[low_rates[group == group_number, outcome]]
  for (model_name in c("main", "state_date")) {
    fitted <- fit_selected(design$predictors, selected_outcomes, design$inclusion, model_name)
    windows <- exposure_windows(names(design$predictors))
    for (window in names(windows)) {
      for (outcome in names(selected_outcomes)) {
        rows[[paste("low", window, model_name, outcome)]] <-
          estimate_contrast(fitted, windows[[window]], outcome, window, 100)[,
            `:=`(analysis = "low_staffing", model = model_name, window = window)]
      }
    }
  }
}
combined <- rbindlist(rows, fill = TRUE)
fwrite(combined, "results/staffing and weather differences.csv")
combined[, family := fcase(
  analysis == "precipitation_intensity" & contrast == "heavier_minus_lighter_precipitation", "precipitation_intensity",
  analysis == "cold_day_frequency" & contrast == "moderator_increment", "cold_day_frequency",
  analysis == "baseline_total_staffing" & contrast == "moderator_increment", "baseline_staffing",
  analysis == "low_staffing", "low_staffing", default = NA_character_)]
families <- rbindlist(list(combined[!is.na(family)], rbindlist(regional_tests)), fill = TRUE)
families[, adjusted_probability_value := p.adjust(probability_value, method = "holm"), by = family]
fwrite(families, "results/staffing and climate multiple comparisons.csv")
fwrite(rbindlist(regional_tests), "results/regional heterogeneity tests.csv")
