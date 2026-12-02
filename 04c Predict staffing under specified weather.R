source("02 Model functions.R")

panel <- read_analysis_panel()
design <- build_study_design(panel)
dir.create("results", showWarnings = FALSE)
temperatures <- c(warm_dry = 5, cold_dry = -5, warm_wet = 5, cold_wet = -5,
                  cold_heavier_precipitation = -5, warm_heavier_precipitation = 5)
precipitations <- setNames(c(0, 0, 5, 5, 20, 20), names(temperatures))
scenarios <- list()
support <- list()
terms <- names(design$predictors)
for (scenario in names(temperatures)) {
  temperature <- temperatures[[scenario]]
  precipitation <- precipitations[[scenario]]
  values <- contrast_weights(terms, c("cold_same_day", "wet_same_day", "concurrent_cold_and_precipitation_same_day"),
                             c(temperature <= 0, precipitation >= 1, temperature <= 0 && precipitation >= 1))
  temperature_terms <- unlist(spline_basis(temperature, design$knots$temperature))
  precipitation_terms <- unlist(spline_basis(log1p(precipitation), design$knots$logarithm_of_one_plus_precipitation))
  values[paste0("temperature_basis_", seq_along(temperature_terms), "_same_day")] <- temperature_terms
  values[paste0("logarithm_of_one_plus_precipitation_basis_", seq_along(precipitation_terms), "_same_day")] <- precipitation_terms
  scenarios[[scenario]] <- values
  similar_precipitation <- if (precipitation == 0) design$precipitation < 1 else {
    design$precipitation >= precipitation / 2 & design$precipitation <= 1.5 * precipitation
  }
  selected <- which(design$inclusion & abs(design$temperature - temperature) <= 2.5 & similar_precipitation)
  support[[scenario]] <- data.table(
    scenario = scenario, temperature_degrees = temperature, precipitation_millimeters = precipitation,
    lower_temperature = temperature - 2.5, upper_temperature = temperature + 2.5,
    lower_precipitation = precipitation / 2, upper_precipitation = if (precipitation == 0) 1 else 1.5 * precipitation,
    days = length(selected), facilities = uniqueN(design$facility[selected]), states = uniqueN(design$state[selected]))
}
fwrite(rbindlist(support), "results/weather scenario support.csv")
comparisons <- rbind(
  c("cold_dry", "warm_dry"), c("warm_wet", "warm_dry"), c("cold_wet", "warm_dry"),
  c("cold_wet", "cold_dry"), c("cold_wet", "warm_wet"), c("cold_dry", "warm_wet"),
  c("cold_heavier_precipitation", "warm_dry"), c("cold_heavier_precipitation", "cold_dry"),
  c("cold_heavier_precipitation", "warm_heavier_precipitation"), c("difference_in_differences", "none"))
predictions <- list()
for (model_name in c("main", "state_date")) {
  fit <- readRDS(file.path("results/models", paste0(model_name, ".rds")))
  for (index in seq_len(nrow(comparisons))) {
    target <- comparisons[index, 1L]
    reference <- comparisons[index, 2L]
    difference <- if (reference == "none") {
      scenarios$cold_wet - scenarios$cold_dry - scenarios$warm_wet + scenarios$warm_dry
    } else scenarios[[target]] - scenarios[[reference]]
    for (window in c("same_day", "cumulative_days_zero_to_three")) {
      weights <- difference
      if (window == "cumulative_days_zero_to_three") {
        current <- grep("_same_day$", terms, value = TRUE)
        weights[sub("_same_day$", "_previous_days_one_to_three", current)] <- difference[current]
      }
      for (outcome in names(design$outcomes)[c(1L, 2L, 5L, 6L)]) {
        predictions[[paste(model_name, target, reference, window, outcome)]] <-
          estimate_contrast(fit, weights, outcome, paste(target, reference, sep = "_minus_"))[,
            `:=`(model = model_name, window = window, scenario = target, reference_weather = reference)]
      }
    }
  }
}
fwrite(rbindlist(predictions), "results/predicted staffing contrasts.csv")
