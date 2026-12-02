environmental_source_file <- function(directory, year, product) {
  if (is.function(directory)) {
    path <- directory(year, product)
  } else {
    filename <- if (product %in% c("mean", "median")) {
      sprintf("krigedPM25_%d_v2_statfix_%sbk.nc", year, product)
    } else {
      sprintf("%s_%d.nc", product, year)
    }
    paths <- list.files(directory, recursive = TRUE, full.names = TRUE)
    path <- paths[basename(paths) == filename]
  }
  if (length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop(sprintf("Expected one input for %s in %d.", product, year))
  }
  path
}

environmental_grid_coordinates <- function(dataset, product) {
  latitude <- ncdf4::ncvar_get(dataset, "lat")
  longitude <- ncdf4::ncvar_get(dataset, "lon")
  shape <- if (product == "weather") {
    c(length(longitude), length(latitude))
  } else {
    stopifnot(is.matrix(latitude), identical(dim(latitude), dim(longitude)))
    dim(latitude)
  }
  stopifnot(all(is.finite(latitude)), all(is.finite(longitude)), all(shape >= 2L))
  list(latitude = latitude, longitude = longitude, shape = as.integer(shape))
}

reference_environmental_grid <- function(directory, product) {
  source <- if (product == "weather") "tmmx" else "mean"
  dataset <- ncdf4::nc_open(environmental_source_file(directory, 2018L, source))
  on.exit(ncdf4::nc_close(dataset))
  environmental_grid_coordinates(dataset, product)
}

spherical_coordinates <- function(latitude, longitude) {
  latitude <- as.numeric(latitude) * pi / 180
  longitude <- as.numeric(longitude) * pi / 180
  cbind(cos(latitude) * cos(longitude), cos(latitude) * sin(longitude), sin(latitude))
}

outer_grid_boundary <- function(centers) {
  width <- nrow(centers)
  height <- ncol(centers)
  columns <- seq_len(width) + 1L
  rows <- seq_len(height) + 1L
  extended <- matrix(NA_real_, width + 2L, height + 2L)
  extended[columns, rows] <- centers
  extended[columns, 1L] <- 2 * centers[, 1L] - centers[, 2L]
  extended[columns, height + 2L] <- 2 * centers[, height] - centers[, height - 1L]
  extended[1L, ] <- 2 * extended[2L, ] - extended[3L, ]
  extended[width + 2L, ] <- 2 * extended[width + 1L, ] - extended[width, ]
  left <- seq_len(width + 1L)
  top <- seq_len(height + 1L)
  vertices <- (extended[left, top] + extended[left, top + 1L] +
                 extended[left + 1L, top] + extended[left + 1L, top + 1L]) / 4
  c(vertices[, 1L], vertices[width + 1L, -1L],
    vertices[width:1L, height + 1L], vertices[1L, height:2L])
}

inside_grid_polygon <- function(longitude, latitude, boundary_longitude, boundary_latitude) {
  inside <- on_boundary <- rep(FALSE, length(latitude))
  previous <- length(boundary_latitude)
  for (current in seq_along(boundary_latitude)) {
    left <- boundary_longitude[previous]
    right <- boundary_longitude[current]
    bottom <- boundary_latitude[previous]
    top <- boundary_latitude[current]
    crosses <- (bottom > latitude) != (top > latitude)
    if (any(crosses)) {
      cut <- (right - left) * (latitude[crosses] - bottom) / (top - bottom) + left
      inside[crosses] <- xor(inside[crosses], longitude[crosses] < cut)
    }
    between <- longitude >= min(left, right) & longitude <= max(left, right) &
      latitude >= min(bottom, top) & latitude <= max(bottom, top)
    on_boundary <- on_boundary | (between &
      (longitude - left) * (top - bottom) == (latitude - bottom) * (right - left))
    previous <- current
  }
  inside & !on_boundary
}

nearest_environmental_cells <- function(locations, grid, product) {
  width <- grid$shape[1L]
  height <- grid$shape[2L]
  if (product == "weather") {
    latitude_buffer <- abs(mean(diff(as.numeric(grid$latitude)))) / 2
    longitude_buffer <- abs(mean(diff(as.numeric(grid$longitude)))) / 2
    inside <- locations$latitude >= min(grid$latitude) - latitude_buffer &
      locations$latitude <= max(grid$latitude) + latitude_buffer &
      locations$longitude >= min(grid$longitude) - longitude_buffer &
      locations$longitude <= max(grid$longitude) + longitude_buffer
    latitude <- rep(as.numeric(grid$latitude), each = width)
    longitude <- rep(as.numeric(grid$longitude), times = height)
  } else {
    inside <- inside_grid_polygon(locations$longitude, locations$latitude,
                                  outer_grid_boundary(grid$longitude),
                                  outer_grid_boundary(grid$latitude))
    latitude <- grid$latitude
    longitude <- grid$longitude
  }
  cells <- rep(NA_integer_, nrow(locations))
  if (any(inside)) {
    nearest <- RANN::nn2(spherical_coordinates(latitude, longitude),
                         spherical_coordinates(locations$latitude[inside], locations$longitude[inside]),
                         k = 1L, eps = 0)
    cells[inside] <- nearest$nn.idx[, 1L] - 1L
  }
  cells
}

prepare_environmental_locations <- function(provider_records, weather_directory, pollution_directory) {
  records <- data.table::as.data.table(data.table::copy(provider_records))
  locations <- unique(records[is.finite(latitude) & is.finite(longitude), .(latitude, longitude)])
  weather_grid <- reference_environmental_grid(weather_directory, "weather")
  pollution_grid <- reference_environmental_grid(pollution_directory, "pollution")
  locations[, weather_grid_cell := nearest_environmental_cells(locations, weather_grid, "weather")]
  locations[, pollution_grid_cell := nearest_environmental_cells(locations, pollution_grid, "pollution")]
  records[, c("weather_grid_cell", "pollution_grid_cell") := list(NA_integer_, NA_integer_)]
  records[locations, on = .(latitude, longitude),
          `:=`(weather_grid_cell = i.weather_grid_cell, pollution_grid_cell = i.pollution_grid_cell)]
  records
}

environmental_attribute <- function(dataset, variable, name, default = NULL) {
  attribute <- ncdf4::ncatt_get(dataset, variable, name)
  if (isTRUE(attribute$hasatt)) attribute$value else default
}

environmental_dates <- function(dataset, year, product) {
  expected <- seq(as.Date(sprintf("%d-01-01", year)),
                  as.Date(sprintf("%d-12-31", year)), by = "day")
  if (product == "weather") {
    calendar <- environmental_attribute(dataset, "day", "calendar", "standard")
    units <- environmental_attribute(dataset, "day", "units")
    if (!calendar %in% c("standard", "gregorian", "proleptic_gregorian") ||
        length(units) != 1L || !grepl("^days since [0-9]{4}-[0-9]{2}-[0-9]{2}($| 00:00:00$)", units)) {
      stop("Unrecognized weather calendar or date units.")
    }
    origin <- as.Date(substr(sub("^days since ", "", units), 1L, 10L))
    observed <- origin + as.numeric(ncdf4::ncvar_get(dataset, "day"))
  } else {
    observed <- expected[1L] + as.numeric(ncdf4::ncvar_get(dataset, "doy"))
  }
  if (length(observed) != length(expected) || anyNA(observed) || any(observed != expected)) {
    stop("The source dates do not cover the specified year.")
  }
  expected
}

read_environmental_values <- function(dataset, variable, cells, grid, dates, product) {
  dimensions <- vapply(dataset$var[[variable]]$dim, function(axis) axis$name, character(1))
  native_axes <- if (product == "weather") c("lon", "lat", "day") else c("lony", "lonx", "date")
  if (!identical(unname(dimensions), native_axes)) stop(paste("Unexpected dimensions for", variable))
  precision <- dataset$var[[variable]]$prec
  native_fill <- switch(precision, double = 9.969209968386869e36, float = 9.969209968386869e36,
                        short = -32767, ushort = 65535, integer = -2147483647, NULL)
  fill_values <- c(environmental_attribute(dataset, variable, "_FillValue", native_fill),
                   environmental_attribute(dataset, variable, "missing_value"))
  unsigned <- identical(tolower(environmental_attribute(dataset, variable, "_Unsigned", "false")), "true")
  modulus <- if (unsigned) switch(precision, byte = 256, short = 65536, integer = 2^32, 0) else 0
  normalize <- function(values) if (modulus) ifelse(values < 0, values + modulus, values) else values
  fill_values <- normalize(fill_values)
  bounds <- environmental_attribute(dataset, variable, "valid_range")
  lower <- normalize(environmental_attribute(dataset, variable, "valid_min", bounds[1L]))
  upper <- normalize(environmental_attribute(dataset, variable, "valid_max", bounds[2L]))
  scale <- environmental_attribute(dataset, variable, "scale_factor", 1)
  offset <- environmental_attribute(dataset, variable, "add_offset", 0)
  width <- grid$shape[1L]
  height <- grid$shape[2L]
  if (any(cells < 0L | cells >= width * height)) stop("Grid cell outside the native array.")
  values <- numeric(length(cells) * length(dates))
  if (!length(cells)) return(values)
  for (first_day in seq.int(1L, length(dates), by = 4L)) {
    count <- min(4L, length(dates) - first_day + 1L)
    block <- ncdf4::ncvar_get(dataset, variable, start = c(1L, 1L, first_day),
                              count = c(width, height, count), raw_datavals = TRUE,
                              collapse_degen = FALSE)
    indices <- outer(cells + 1L, (seq_len(count) - 1L) * width * height, "+")
    raw <- normalize(as.numeric(block[indices]))
    invalid <- !is.finite(raw) | raw %in% fill_values
    if (length(lower)) invalid <- invalid | raw < lower
    if (length(upper)) invalid <- invalid | raw > upper
    raw[invalid] <- NA_real_
    destination <- seq_along(raw) + (first_day - 1L) * length(cells)
    values[destination] <- raw * scale + offset
  }
  values
}

read_environmental_source <- function(directory, year, source, cells, reference, product, variables, units) {
  dataset <- ncdf4::nc_open(environmental_source_file(directory, year, source))
  on.exit(ncdf4::nc_close(dataset))
  grid <- environmental_grid_coordinates(dataset, product)
  if (!identical(grid, reference)) stop(sprintf("Grid coordinates differ for %s in %d.", source, year))
  dates <- environmental_dates(dataset, year, product)
  result <- lapply(seq_along(variables), function(index) {
    variable <- variables[[index]]
    if (!identical(environmental_attribute(dataset, variable, "units"), units[[index]])) {
      stop(paste("Unexpected measurement unit for", variable))
    }
    read_environmental_values(dataset, variable, cells, grid, dates, product)
  })
  names(result) <- names(variables)
  result
}

prepare_environmental_year <- function(mapped_records, year, weather_directory, pollution_directory) {
  weather_cells <- sort(unique(mapped_records$weather_grid_cell), na.last = NA)
  pollution_cells <- sort(unique(mapped_records$pollution_grid_cell), na.last = NA)
  dates <- seq(as.Date(sprintf("%d-01-01", year)), as.Date(sprintf("%d-12-31", year)), by = "day")
  weather <- data.table::data.table(weather_grid_cell = rep(weather_cells, times = length(dates)),
                                    calendar_date = rep(dates, each = length(weather_cells)))
  pollution <- data.table::data.table(pollution_grid_cell = rep(pollution_cells, times = length(dates)),
                                      calendar_date = rep(dates, each = length(pollution_cells)))
  weather_grid <- reference_environmental_grid(weather_directory, "weather")
  pollution_grid <- reference_environmental_grid(pollution_directory, "pollution")
  variables <- c(maximum_air_temperature = "air_temperature", minimum_air_temperature = "air_temperature",
                 precipitation_depth = "precipitation_amount", maximum_relative_humidity = "relative_humidity",
                 minimum_relative_humidity = "relative_humidity", wind_speed = "wind_speed",
                 vapor_pressure_deficit = "mean_vapor_pressure_deficit")
  sources <- c("tmmx", "tmmn", "pr", "rmax", "rmin", "vs", "vpd")
  units <- c("K", "K", "mm", "%", "%", "m/s", "kPa")
  for (index in seq_along(sources)) {
    column <- names(variables)[index]
    values <- read_environmental_source(weather_directory, year, sources[index], weather_cells,
                                        weather_grid, "weather", variables[index], units[index])[[1L]]
    if (units[index] == "K") values <- values - 273.15
    data.table::set(weather, j = column, value = values)
  }
  weather[minimum_air_temperature > maximum_air_temperature,
          c("minimum_air_temperature", "maximum_air_temperature") := list(NA_real_, NA_real_)]
  humidity_conflict <- with(weather, minimum_relative_humidity < 0 | minimum_relative_humidity > 100 |
                              maximum_relative_humidity < 0 | maximum_relative_humidity > 100 |
                              minimum_relative_humidity > maximum_relative_humidity)
  weather[which(humidity_conflict),
          c("minimum_relative_humidity", "maximum_relative_humidity") := list(NA_real_, NA_real_)]
  for (column in c("precipitation_depth", "wind_speed", "vapor_pressure_deficit")) {
    if (any(weather[[column]] < 0, na.rm = TRUE)) stop(paste("Negative value for", column))
  }
  measured <- c(fine_particulate_matter_concentration = "PM25",
                background_fine_particulate_matter_concentration = "Background_PM25",
                satellite_smoke_plume_indicator = "HMS_Smoke")
  for (source in c("mean", "median")) {
    values <- read_environmental_source(pollution_directory, year, source, pollution_cells,
                                        pollution_grid, "pollution", measured, c("ug/m3", "ug/m3", "binary"))
    values$smoke_fine_particulate_matter_concentration <-
      values$fine_particulate_matter_concentration - values$background_fine_particulate_matter_concentration
    observed <- values$satellite_smoke_plume_indicator
    if (any(!is.na(observed) & !observed %in% c(0, 1))) stop("Invalid satellite smoke plume indicator.")
    if (source == "median") names(values) <- paste0("median_", names(values))
    for (column in names(values)) data.table::set(pollution, j = column, value = values[[column]])
  }
  data.table::setkeyv(weather, c("weather_grid_cell", "calendar_date"))
  data.table::setkeyv(pollution, c("pollution_grid_cell", "calendar_date"))
  list(weather = weather, pollution = pollution)
}
