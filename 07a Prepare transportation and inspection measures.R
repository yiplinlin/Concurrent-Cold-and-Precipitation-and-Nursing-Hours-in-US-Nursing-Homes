library(data.table)

select_source_fields <- function(records, source_positions) {
  result <- as.data.table(records)[, unname(source_positions), with = FALSE]
  setnames(result, names(source_positions))
  result
}

read_inspection_records <- function() {
  records <- fread("original data 10.csv", colClasses = "character", na.strings = "")
  fingerprint <- digest::digest(paste(names(records), collapse = "|"), algo = "sha256", serialize = FALSE)
  stopifnot(fingerprint == "f92aba601ee756575e01e5a1969586a67ad0bdd72de13bcbd894342750b1bd6a")
  inspection <- select_source_fields(records, c(facility_certification_number = 1L, inspection_cycle = 7L,
                                                 survey_date = 9L, deficiency_count = 21L, processing_date = 40L))
  stopifnot(all(inspection$processing_date == "11/01/2019"))
  inspection <- inspection[inspection_cycle == "1"]
  stopifnot(!anyDuplicated(inspection$facility_certification_number))
  inspection[, survey_date := as.Date(survey_date, "%m/%d/%Y")]
  known_count <- grepl("^[0-9]+$", inspection$deficiency_count)
  known_date <- !is.na(inspection$survey_date) & inspection$survey_date >= as.Date("2017-11-15")
  inspection[, preparedness_deficiency := NA_integer_]
  inspection[known_date & known_count, preparedness_deficiency := as.integer(as.numeric(deficiency_count) > 0)]
  inspection[, .(facility_certification_number, survey_date, preparedness_deficiency)]
}

read_transit_layer <- function(archive, table_name) {
  suffix <- if (table_name == "routes") "_Tables" else ""
  geodatabase <- paste0("NTAD2018_GDB_NTM", suffix, "_2018_10_01.gdb")
  location <- paste0("/vsizip/", normalizePath(archive, winslash = "/"), "/", geodatabase)
  records <- sf::st_read(location, layer = paste0("ntm_", table_name, "_2018_10_01"), quiet = TRUE)
  if (inherits(records, "sf")) records <- sf::st_drop_geometry(records)
  source_names <- if (table_name == "routes") {
    c(agency_name = "AgencyName", route_type_code = "route_type")
  } else {
    c(agency_name = "AgencyName", latitude = "stop_lat", longitude = "stop_lon",
      boarding_location_type = "location_type")
  }
  stopifnot(all(source_names %in% names(records)))
  select_source_fields(records, setNames(match(source_names, names(records)), names(source_names)))
}

spherical_coordinates <- function(longitude, latitude) {
  longitude <- longitude * pi / 180
  latitude <- latitude * pi / 180
  cbind(cos(latitude) * cos(longitude), cos(latitude) * sin(longitude), sin(latitude))
}

nearest_distance <- function(facilities, stops) {
  stopifnot(nrow(stops) > 0L)
  neighbors <- RANN::nn2(
    spherical_coordinates(stops$longitude, stops$latitude),
    spherical_coordinates(facilities$longitude, facilities$latitude),
    k = 1L, eps = 0
  )
  2 * 6371008.8 * asin(pmin(1, as.vector(neighbors$nn.dists) / 2))
}

build_transport_measure <- function(facilities) {
  routes <- read_transit_layer("original data 11.zip", "routes")
  stops <- read_transit_layer("original data 11.zip", "stops")
  routes[, route_type_code := trimws(as.character(route_type_code))]
  agency_modes <- routes[!is.na(agency_name) & nzchar(trimws(agency_name)), .(
    bus_only = all(route_type_code %in% "3"),
    nonbus_only = all(route_type_code %in% c("0", "1", "2", "4", "5", "6", "7"))
  ), by = agency_name]
  stops[, boarding_location_type := trimws(as.character(boarding_location_type))]
  stops[, longitude := as.numeric(longitude)]
  stops[, latitude := as.numeric(latitude)]
  stops <- stops[(is.na(boarding_location_type) | boarding_location_type %in% c("", "0")) &
                   between(latitude, -90, 90) & between(longitude, -180, 180) & (longitude != 0 | latitude != 0)]
  documented <- stops[agency_name %in% agency_modes[bus_only == TRUE, agency_name]]
  uncertain <- stops[!agency_name %in% agency_modes[bus_only | nonbus_only, agency_name]]
  facilities[, documented_distance := nearest_distance(facilities, documented)]
  facilities[, uncertain_distance := nearest_distance(facilities, uncertain)]
  facilities[, reported_county := sprintf("%05d", as.integer(county_code))]
  if (file.exists("original data 12.geojson")) {
    county_files <- "original data 12.geojson"
  } else {
    county_directory <- "original data 12"
    if (file.exists("original data 12.zip")) {
      county_directory <- tempfile("county-boundaries-")
      dir.create(county_directory)
      on.exit(unlink(county_directory, recursive = TRUE), add = TRUE)
      archive_members <- unzip("original data 12.zip", list = TRUE)$Name
      boundary_members <- archive_members[grepl("[.]geojson([.]gz)?$", archive_members, ignore.case = TRUE)]
      stopifnot(length(boundary_members) > 0L, !anyDuplicated(basename(boundary_members)))
      unzip("original data 12.zip", files = boundary_members, exdir = county_directory, junkpaths = TRUE)
    }
    county_files <- list.files(county_directory, pattern = "[.]geojson([.]gz)?$", full.names = TRUE, ignore.case = TRUE)
  }
  stopifnot(length(county_files) > 0L)
  boundaries <- do.call(rbind, lapply(county_files, function(path) {
    path <- normalizePath(path, winslash = "/")
    if (endsWith(path, ".gz")) path <- paste0("/vsigzip/", path)
    shapes <- sf::st_read(path, quiet = TRUE)
    county_key <- if ("county_code" %in% names(shapes)) "county_code" else "GEOID"
    stopifnot(county_key %in% names(shapes))
    sf::st_sf(county_code = as.character(shapes[[county_key]]), geometry = sf::st_geometry(shapes))
  }))
  stopifnot(!anyDuplicated(boundaries$county_code), all(facilities$reported_county %in% boundaries$county_code))
  county_shapes <- sf::st_set_crs(sf::st_geometry(boundaries), NA)
  bus_points <- sf::st_geometry(sf::st_as_sf(documented, coords = c("longitude", "latitude")))
  facility_points <- sf::st_geometry(sf::st_as_sf(facilities, coords = c("longitude", "latitude")))
  interior <- sf::st_buffer(county_shapes, dist = -0.002, nQuadSegs = 16)
  documented_counties <- boundaries$county_code[lengths(sf::st_contains(interior, bus_points)) > 0L]
  covered <- sf::st_covered_by(facility_points, county_shapes)
  correct_county <- mapply(function(indices, county) county %in% boundaries$county_code[indices],
                           covered, facilities$reported_county, USE.NAMES = FALSE)
  facilities[, nearby := as.integer(documented_distance <= 500)]
  facilities[, comparable := correct_county & reported_county %in% documented_counties &
               documented_distance <= 5000 & (nearby == 1L | uncertain_distance > 500)]
  common <- facilities[comparable == TRUE, .(distance_groups = uniqueN(nearby)), by = reported_county]
  facilities[, nearby_bus_stop := fifelse(comparable & reported_county %in% common[distance_groups == 2L, reported_county],
                                           nearby, NA_integer_)]
  facilities[, .(facility_identifier, facility_certification_number, nearby_bus_stop)]
}

panel_columns <- c("facility_identifier", "facility_certification_number", "calendar_date", "county_code",
                   "longitude", "latitude")
locations <- as.data.table(nanoparquet::read_parquet("data.parquet", col_select = panel_columns))
locations <- locations[format(calendar_date, "%Y") == "2019" & is.finite(latitude) & is.finite(longitude)]
setorder(locations, facility_identifier, calendar_date)
facilities <- locations[, .SD[1L], by = facility_identifier]
stopifnot(!anyDuplicated(facilities$facility_certification_number), nrow(facilities) == 7226L)
transport <- build_transport_measure(facilities)
inspection <- read_inspection_records()
linked_measures <- merge(transport, inspection, by = "facility_certification_number", all.x = TRUE, sort = FALSE)
setorder(linked_measures, facility_identifier)
dir.create("results", showWarnings = FALSE)
fwrite(linked_measures, file.path("results", "transportation and inspection measures.csv"))
