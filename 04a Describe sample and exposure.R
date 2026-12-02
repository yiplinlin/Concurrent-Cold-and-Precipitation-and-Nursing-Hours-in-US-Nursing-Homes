source("02 Model functions.R")

panel <- read_analysis_panel()
design <- build_study_design(panel)
dir.create("results", showWarnings = FALSE)
weather <- c("warm_dry", "warm_wet", "cold_dry", "cold_wet")
weather_group <- ifelse(is.finite(design$temperature) & is.finite(design$precipitation),
                        weather[1L + 2L * (design$temperature <= 0) + (design$precipitation >= 1)], NA_character_)
included <- which(design$inclusion)
first_record <- included[!duplicated(design$facility[included])]
baseline_ownership <- data.table(ownership_category = panel$ownership_category[first_record])
ownership_counts <- baseline_ownership[, .(facilities = .N), by = ownership_category]
ownership_counts[, ownership := fcase(ownership_category == 1, "for_profit", ownership_category == 2, "nonprofit",
                                      ownership_category == 3, "government", default = "unclassified")]
ownership_counts[, percent := 100 * facilities / length(first_record)]
fwrite(ownership_counts, "results/baseline ownership of eligible facilities.csv")
study_period <- design$calendar_year >= 2019L
flow <- list(full_calendar = seq_len(nrow(panel)), study_period = which(study_period),
             positive_resident_count = which(study_period & panel$resident_count > 0),
             complete_model_inputs = included,
             positive_nursing_hours = which(design$inclusion & panel$total_nursing_hours > 0))
fwrite(rbindlist(lapply(names(flow), function(stage) {
  observations <- flow[[stage]]
  data.table(stage = stage, facilities = uniqueN(design$facility[observations]), facility_days = length(observations))
})), "results/eligible panel flow.csv")
groups <- c(list(all_weather = included), lapply(setNames(weather, weather), function(value) {
  which(design$inclusion & weather_group == value)
}))
summarize_values <- function(values) {
  available <- values[is.finite(values)]
  if (!length(available)) return(data.table(observations = 0L, missing = length(values)))
  quantiles <- as.numeric(quantile(available, c(0.25, 0.5, 0.75)))
  data.table(observations = length(available), missing = length(values) - length(available),
             mean = mean(available), standard_deviation = sd(available), minimum = min(available),
             lower_quartile = quantiles[1L], median = quantiles[2L], upper_quartile = quantiles[3L],
             maximum = max(available))
}
attributes <- c(design$outcomes[1:7], list(
  certified_bed_count = panel$certified_bed_count, temperature = design$temperature,
  precipitation = design$precipitation, humidity = (panel$minimum_relative_humidity + panel$maximum_relative_humidity) / 2,
  wind_speed = panel$wind_speed, fine_particulate_matter_concentration = panel$fine_particulate_matter_concentration))
summaries <- list()
for (variable in names(attributes)) {
  for (group in names(groups)) {
    summaries[[paste(variable, group)]] <-
      summarize_values(attributes[[variable]][groups[[group]]])[, `:=`(measure = variable, scope = group)]
  }
}
for (variable in names(panel)) {
  if (!is.numeric(panel[[variable]])) next
  summaries[[paste(variable, "all")]] <-
    summarize_values(panel[[variable]])[, `:=`(measure = variable, scope = "all_observed_days")]
  if (variable %in% c("certified_bed_count", "resident_count", "latitude", "longitude")) {
    summaries[[paste(variable, "baseline")]] <-
      summarize_values(panel[[variable]][first_record])[, `:=`(measure = variable, scope = "one_record_per_facility")]
  }
}
fwrite(rbindlist(summaries, fill = TRUE), "results/descriptive statistics.csv")
support <- rbindlist(lapply(names(groups), function(group) {
  rows <- groups[[group]]
  data.table(weather_group = group, observations = length(rows), percent = 100 * length(rows) / length(included),
             facilities = uniqueN(design$facility[rows]), states = uniqueN(design$state[rows]))
}))
fwrite(support, "results/weather support.csv")
daily <- data.table(calendar_date = panel$calendar_date[included], weather_group = weather_group[included],
                    year = design$calendar_year[included],
                    total_hours_per_resident_day = design$outcomes$total_hours_per_resident_day[included])
annual <- daily[, .(observations = .N, mean_hours_per_resident_day = mean(total_hours_per_resident_day)),
                by = .(year, weather_group)]
fwrite(annual, "results/annual staffing by weather.csv")
fwrite(daily[, .(observations = .N, jointly_exposed = sum(weather_group == "cold_wet"),
                  percent_exposed = 100 * mean(weather_group == "cold_wet")), by = calendar_date],
       "results/daily joint exposure.csv")
geographic_groups <- list(date = design$date_index,
                          state_date = geographic_fixed_effects(design, "state_date")[[2L]],
                          facility_month = design$fixed_effects[[1L]])
overlap <- rbindlist(lapply(names(geographic_groups), function(group) {
  counts <- data.table(group_code = geographic_groups[[group]][included],
                       exposed = as.integer(weather_group[included] == "cold_wet"))[
    , .(observations = .N, exposed_days = sum(exposed)), by = group_code]
  mixed <- counts$exposed_days > 0 & counts$exposed_days < counts$observations
  data.table(group = group, groups = nrow(counts), mixed_groups = sum(mixed),
             percent_mixed_groups = 100 * mean(mixed),
             days_in_mixed_groups = sum(counts$observations[mixed]),
             percent_days_in_mixed_groups = 100 * sum(counts$observations[mixed]) / sum(counts$observations),
             exposed_days_in_mixed_groups = sum(counts$exposed_days[mixed]), total_exposed_days = sum(counts$exposed_days))
}))
fwrite(overlap, "results/within group exposure contrasts.csv")
