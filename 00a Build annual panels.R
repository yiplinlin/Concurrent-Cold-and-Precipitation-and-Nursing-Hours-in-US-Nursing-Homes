library(data.table)
source("00b Prepare payroll records.R")
source("00c Prepare provider records.R")
source("00d Prepare environmental records.R")
source("00e Build annual study inputs.R")

numbered_source_files <- function(directory, number, extensions, recursive = FALSE) {
  pattern <- sprintf("^original data %d[.](%s)$", number, paste(extensions, collapse = "|"))
  paths <- list.files(directory, pattern = pattern, full.names = TRUE, recursive = recursive)
  paths <- paths[!dir.exists(paths)]
  if (!length(paths)) stop("Missing original data ", number, " in ", directory)
  sort(paths, method = "radix")
}

collect_study_sources <- function(raw_directory = "raw") {
  if (!dir.exists(raw_directory)) stop("Missing raw source directory: ", raw_directory)
  raw_directory <- normalizePath(raw_directory)
  quarter_starts <- seq(as.Date("2018-10-01"), as.Date("2025-10-01"), by = "quarter")
  payroll_paths <- vapply(seq_along(quarter_starts), function(index) {
    date <- quarter_starts[index]
    quarter <- (as.integer(format(date, "%m")) - 1L) %/% 3L + 1L
    directory <- file.path(raw_directory, format(date, "%Y"), paste0("Q", quarter))
    paths <- numbered_source_files(directory, 1L, c("csv", "zip"))
    if (length(paths) != 1L) stop("Expected one payroll file in ", directory)
    paths
  }, character(1))

  provider_paths <- numbered_source_files(raw_directory, 2L, c("csv", "zip"), recursive = TRUE)
  geocoding_inputs <- numbered_source_files(raw_directory, 15L, "csv", recursive = TRUE)
  geocoding_responses <- numbered_source_files(raw_directory, 16L, "csv", recursive = TRUE)
  if (!identical(dirname(geocoding_inputs), dirname(geocoding_responses))) {
    stop("Pair each geocoding request with its response in the same source directory.")
  }
  census_pairs <- data.table(input_path = geocoding_inputs, response_path = geocoding_responses,
                            priority_path = dirname(geocoding_responses))
  emergency_paths <- numbered_source_files(raw_directory, 17L, "json", recursive = TRUE)
  names(emergency_paths) <- dirname(emergency_paths)

  weather_numbers <- c(tmmx = 3L, tmmn = 4L, pr = 5L, rmax = 6L, rmin = 7L, vs = 8L, vpd = 9L)
  pollution_numbers <- c(mean = 13L, median = 14L)
  annual_product_path <- function(year, product, numbers) {
    if (length(product) != 1L || !product %in% names(numbers)) stop("Unknown annual product: ", product)
    file.path(raw_directory, as.character(year), sprintf("original data %d.nc", numbers[[product]]))
  }
  weather_path <- function(year, product) annual_product_path(year, product, weather_numbers)
  pollution_path <- function(year, product) annual_product_path(year, product, pollution_numbers)
  for (year in 2018:2025) {
    paths <- c(vapply(names(weather_numbers), function(product) weather_path(year, product), character(1)),
               vapply(names(pollution_numbers), function(product) pollution_path(year, product), character(1)))
    if (any(!file.exists(paths))) stop("Missing annual grid file: ", paths[!file.exists(paths)][1L])
  }
  list(payroll_paths = payroll_paths, provider_paths = provider_paths, census_pairs = census_pairs,
       emergency_paths = emergency_paths, weather_path = weather_path, pollution_path = pollution_path)
}

prepare_study_panels <- function(raw_directory = "raw", output_directory = "panels") {
  inputs <- collect_study_sources(raw_directory)
  if (file.exists(output_directory)) stop("Panel output already exists: ", output_directory)
  parent_directory <- normalizePath(dirname(output_directory), mustWork = TRUE)
  pending <- tempfile("pending-panels-", tmpdir = parent_directory)
  if (!dir.create(pending)) stop("Could not create panel working directory.")
  on.exit(unlink(pending, recursive = TRUE), add = TRUE)
  providers <- prepare_provider_snapshots(inputs$provider_paths, inputs$census_pairs, inputs$emergency_paths)
  build_annual_study_inputs(inputs$payroll_paths, providers, inputs$weather_path, inputs$pollution_path, pending)
  expected <- c(sprintf("annual panel %d.parquet", 2018:2025), "provider panel 2018-12.parquet")
  if (!setequal(list.files(pending), expected)) stop("Incomplete set of study panels.")
  if (!file.rename(pending, output_directory)) stop("Could not publish the completed panel directory.")
  invisible(file.path(output_directory, expected))
}

if (sys.nframe() == 0L) prepare_study_panels()
