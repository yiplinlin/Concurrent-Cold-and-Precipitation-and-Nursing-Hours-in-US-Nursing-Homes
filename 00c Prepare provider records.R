library(data.table)

normalize_address_text <- function(text) {
  trimws(gsub("[^A-Z0-9 ]", "", gsub("[[:space:]]+", " ", toupper(text))))
}

standardize_street <- function(address) {
  distinct <- unique(address)
  text <- distinct
  numbered <- grepl("^[0-9]+[[:space:]]+[^[:space:]]+", text)
  text[numbered] <- sub("\\b(P\\s*\\.?\\s*O\\s*\\.?|POST\\s+OFFICE)\\s*BOX\\b.*", "", text[numbered],
                        ignore.case = TRUE, perl = TRUE)
  text[numbered] <- gsub("^[ ,;/]+|[ ,;/]+$", "", text[numbered])
  short <- c(NORTH="N", SOUTH="S", EAST="E", WEST="W", AVENUE="AVE", STREET="ST", ROAD="RD",
             BOULEVARD="BLVD", DRIVE="DR", LANE="LN", HIGHWAY="HWY", COURT="CT", CIRCLE="CIR",
             PARKWAY="PKWY", PLACE="PL", TERRACE="TER", TRAIL="TRL", NORTHEAST="NE",
             NORTHWEST="NW", SOUTHEAST="SE", SOUTHWEST="SW")
  words <- strsplit(normalize_address_text(text), " +")
  standardized <- vapply(words, function(word) {
    recognized <- match(word, names(short))
    word[!is.na(recognized)] <- short[recognized[!is.na(recognized)]]
    paste(word, collapse = " ")
  }, character(1))
  standardized[match(address, distinct)]
}

five_digit_zip <- function(zip) {
  x <- trimws(as.character(zip))
  x[is.na(x)] <- ""
  substr(paste0(strrep("0", pmax(0, 5L - nchar(x))), x), 1L, 5L)
}

make_address_key <- function(street, city, state, zip) {
  paste(standardize_street(street), normalize_address_text(city), normalize_address_text(state),
        five_digit_zip(zip), sep = "|")
}

provider_date <- function(values) {
  text <- trimws(values)
  dates <- as.IDate(rep(NA_character_, length(text)))
  for (format in c("%Y-%m-%d", "%m/%d/%Y", "%Y%m%d")) {
    missing <- is.na(dates)
    if (any(missing)) dates[missing] <- as.IDate(text[missing], format = format)
  }
  dates
}

read_provider_csv <- function(path) {
  aliases <- list(
    original_identifier = c("PROVNUM", "Federal Provider Number", "CMS Certification Number (CCN)"),
    facility_name = c("PROVNAME", "Provider Name"), street = c("ADDRESS", "Provider Address"),
    city = c("CITY", "Provider City", "City/Town"), postal_state = c("STATE", "Provider State"),
    postal_code = c("ZIP", "Provider Zip Code", "ZIP Code"),
    provider_snapshot_date = c("FILEDATE", "Processing Date"),
    certified_bed_count = c("BEDCERT", "Number of Certified Beds"),
    ownership_description = c("OWNERSHIP", "Ownership Type"),
    latitude = "Latitude", longitude = "Longitude", location = "Location",
    hospital_affiliation = c("INHOSP", "Provider Resides in Hospital"),
    overall_quality_rating = c("OVERALL_RATING", "Overall Rating"),
    health_inspection_rating = c("SURVEY_RATING", "Health Inspection Rating"),
    quality_measure_rating = c("QUALITY_RATING", "QM Rating"),
    staffing_rating = c("STAFFING_RATING", "Staffing Rating"),
    provider_reported_nursing_hours_per_resident_day = c("TOTHRD", "Reported Total Nurse Staffing Hours per Resident per Day")
  )
  optional <- names(aliases)[match("latitude", names(aliases)):length(aliases)]
  x <- read_source_fields(path, aliases, optional)
  x[, (names(x)) := lapply(.SD, trimws)]
  x[, provider_snapshot_date := provider_date(provider_snapshot_date)]
  if (anyNA(x$provider_snapshot_date) || uniqueN(x$provider_snapshot_date) != 1L) stop("Invalid source processing date")
  if (all(is.na(x$latitude)) && all(is.na(x$longitude))) {
    pattern <- "\\(\\s*([+-]?[0-9]+(?:\\.[0-9]+)?)\\s*,\\s*([+-]?[0-9]+(?:\\.[0-9]+)?)\\s*\\)"
    matched <- regmatches(x$location, regexec(pattern, x$location, perl = TRUE))
    x[, latitude := vapply(matched, function(m) if (length(m)==3L) m[2L] else NA_character_, character(1))]
    x[, longitude := vapply(matched, function(m) if (length(m)==3L) m[3L] else NA_character_, character(1))]
  }
  x[, c("latitude", "longitude") := lapply(.SD, function(v) suppressWarnings(as.numeric(v))), .SDcols=c("latitude","longitude")]
  x[!is.finite(latitude) | abs(latitude) > 90 | !is.finite(longitude) | abs(longitude) > 180,
    `:=`(latitude=NA_real_, longitude=NA_real_)]
  x[, location := NULL]
  x[, certified_bed_count := payroll_number(certified_bed_count, integer_only = TRUE)$value]
  ratings <- grep("_rating$", names(x), value = TRUE)
  for (field in ratings) {
    value <- payroll_number(x[[field]], integer_only = TRUE)$value
    value[!value %in% 1:5] <- NA_real_
    set(x, j = field, value = value)
  }
  x[, provider_reported_nursing_hours_per_resident_day := payroll_number(provider_reported_nursing_hours_per_resident_day)$value]
  x[, hospital_affiliation := fcase(toupper(hospital_affiliation) %chin% c("Y","YES","1"), 1L,
                                     toupper(hospital_affiliation) %chin% c("N","NO","0"), 0L, default = NA_integer_)]
  x[, ownership_category := fcase(grepl("non profit|non-profit|not for profit|nonprofit", ownership_description, ignore.case=TRUE), 2L,
                                  grepl("for profit|for-profit", ownership_description, ignore.case=TRUE), 1L,
                                  grepl("government", ownership_description, ignore.case=TRUE), 3L, default=NA_integer_)]
  x[, state_code := unname(state_number[toupper(postal_state)])]
  x[, address_key := make_address_key(street, city, postal_state, postal_code)]
  x[, normalized_name := normalize_address_text(facility_name)]
  x[, c("street","city","postal_state","postal_code","facility_name") := NULL]
  x
}

repair_provider_identifiers <- function(provider) {
  valid <- grepl("^[A-Z0-9]{6}$", provider$original_identifier)
  provider[, facility_certification_number := original_identifier]
  if (all(valid)) return(provider)
  bad <- provider[!valid, .(normalized_name, address_key, original_identifier, provider_snapshot_date)]
  bad[, row := which(!valid)]
  good <- unique(provider[valid & address_key %chin% bad$address_key,
                           .(normalized_name, address_key, candidate = original_identifier, evidence_date = provider_snapshot_date)])
  matches <- good[bad, on=c("normalized_name","address_key"), allow.cartesian=TRUE, nomatch=NULL]
  numeric_identifier <- grepl("^[0-9]+$", matches$original_identifier)
  possible <- rep(TRUE, nrow(matches))
  possible[numeric_identifier] <- matches$candidate[numeric_identifier] ==
    sprintf("%06d", as.integer(matches$original_identifier[numeric_identifier]))
  matches <- matches[possible & evidence_date != provider_snapshot_date]
  matches[, gap := abs(as.integer(evidence_date) - as.integer(provider_snapshot_date))]
  decisions <- unique(matches[, .SD[gap == min(gap)], by=row][, .(row, candidate)])
  if (nrow(decisions) != nrow(bad) || anyDuplicated(decisions$row) || !setequal(decisions$row, bad$row)) {
    stop("A malformed provider identifier lacks unique dated name and address evidence")
  }
  set(provider, i=decisions$row, j="facility_certification_number", value=decisions$candidate)
  provider
}

coordinate_distance <- function(latitude, longitude, other_latitude, other_longitude) {
  radius <- 6371.0088
  conversion <- pi / 180
  arc <- sin((other_latitude-latitude)*conversion/2)^2 +
    cos(latitude*conversion) * cos(other_latitude*conversion) * sin((other_longitude-longitude)*conversion/2)^2
  2 * radius * asin(sqrt(pmax(0, pmin(1, arc))))
}

read_census_candidates <- function(input_path, response_path, priority_path) {
  fields <- c("record", "street", "city", "state", "zip")
  if (file.size(input_path) == 0 || file.size(response_path) == 0) return(NULL)
  incoming <- fread(input_path, header=FALSE, select=1:5, colClasses="character",
                    na.strings=NULL, showProgress=FALSE, fill=TRUE, encoding="UTF-8")
  setnames(incoming,fields)
  response <- fread(response_path, header=FALSE, colClasses="character", na.strings=NULL, fill=TRUE,
                    showProgress=FALSE, encoding="UTF-8")
  if (ncol(response) < 6L) return(NULL)
  setnames(response,1:6,c("record","input_text","status","match_type","matched_address","point"))
  response[, source_row := .I]
  response <- response[status == "Match" & match_type %chin% c("Exact","Non_Exact")]
  joined <- incoming[response,on="record",nomatch=NULL]
  if (!nrow(joined)) return(NULL)
  components <- strsplit(joined$matched_address, ",", fixed=TRUE)
  complete <- lengths(components)==4L
  joined <- joined[complete]
  if (!nrow(joined)) return(NULL)
  matched <- as.data.table(do.call(rbind,components[complete]))
  matched[, (names(matched)) := lapply(.SD,trimws)]
  joined[, address_key := make_address_key(street,city,state,substr(zip,1L,5L))]
  expected <- make_address_key(matched[[1L]],matched[[2L]],matched[[3L]],substr(matched[[4L]],1L,5L))
  joined <- joined[address_key==expected & state==matched[[3L]]]
  if (!nrow(joined)) return(NULL)
  coords <- tstrsplit(joined$point, ",", fixed=TRUE)
  if (length(coords)!=2L) stop("Invalid Census longitude and latitude")
  joined[, `:=`(longitude=as.numeric(coords[[1L]]),latitude=as.numeric(coords[[2L]]))]
  joined[is.finite(latitude) & abs(latitude)<=90 & is.finite(longitude) & abs(longitude)<=180,
         .(address_key, latitude,longitude,source_type="Census",priority=as.integer(match_type != "Exact"),
           source_path=priority_path,source_row)]
}

read_emergency_candidates <- function(path, priority_path) {
  features <- jsonlite::fromJSON(path, simplifyDataFrame=TRUE)$features
  if (is.null(features) || !length(features)) return(NULL)
  if (!is.data.frame(features)) stop("Invalid emergency feature collection")
  if (!nrow(features)) return(NULL)
  a <- as.data.table(features$attributes)
  required <- c("ADDRESS","CITY","STATE","ZIP","LATITUDE","LONGITUDE")
  if (!all(required %in% names(a)) || !all(c("y","x") %in% names(features$geometry))) return(NULL)
  a[, `:=`(latitude=suppressWarnings(as.numeric(LATITUDE)), longitude=suppressWarnings(as.numeric(LONGITUDE)),
           source_row=.I)]
  distance <- coordinate_distance(a$latitude,a$longitude,as.numeric(features$geometry$y),as.numeric(features$geometry$x))
  valid <- is.finite(a$latitude) & abs(a$latitude)<=90 & is.finite(a$longitude) & abs(a$longitude)<=180 &
    is.finite(distance) & distance<=0.01
  if ("VAL_METHOD" %in% names(a)) valid <- valid & !toupper(a$VAL_METHOD) %chin% c("ZIP CODE","ZIP","COUNTY","CITY","CENTROID")
  a[valid, .(address_key=make_address_key(ADDRESS,CITY,STATE,substr(as.character(ZIP),1L,5L)),
             latitude,longitude,source_type="Emergency",priority=0L,source_path=priority_path,source_row)]
}

coordinate_span_exceeds_limit <- function(latitude,longitude) {
  points <- unique(data.table(latitude=latitude,longitude=longitude)[is.finite(latitude) & is.finite(longitude)])
  if (nrow(points)<2L) return(FALSE)
  for (i in seq_len(nrow(points)-1L)) {
    remaining <- (i+1L):nrow(points)
    separation <- coordinate_distance(points$latitude[i],points$longitude[i],points$latitude[remaining],points$longitude[remaining])
    if (any(separation>0.250)) return(TRUE)
  }
  FALSE
}

resolve_provider_coordinates <- function(provider,candidates) {
  setorder(provider,facility_certification_number,provider_snapshot_date)
  provider[, address_spell := rleid(facility_certification_number,address_key)]
  spells <- unique(provider[,.(address_spell,address_key)])
  cms <- unique(provider[is.finite(latitude),.(address_spell,latitude,longitude)])
  census <- candidates[source_type=="Census"][spells,on="address_key",nomatch=NULL,allow.cartesian=TRUE]
  emergency <- candidates[source_type=="Emergency"][spells,on="address_key",nomatch=NULL,allow.cartesian=TRUE]
  setorder(census,priority,source_path,source_row)
  setorder(emergency,source_path,source_row)
  common <- c("address_spell","latitude","longitude")
  points <- unique(rbindlist(list(census[,..common],cms)))
  conflict <- points[,.(conflict=coordinate_span_exceeds_limit(latitude,longitude)),by=address_spell][conflict==TRUE,address_spell]
  provider[,coordinate_conflict := address_spell %in% conflict & is.na(latitude)]
  government <- emergency[!address_spell %in% points$address_spell]
  if (nrow(government)) {
    unsuitable <- government[,.(conflict=coordinate_span_exceeds_limit(latitude,longitude)),by=address_spell][conflict==TRUE,address_spell]
    government <- government[!address_spell %in% unsuitable]
  }
  fallback <- rbindlist(list(census[,..common],cms,government[,..common]))
  fallback <- unique(fallback[!address_spell %in% conflict],by="address_spell")
  need <- which(is.na(provider$latitude))
  index <- match(provider$address_spell[need],fallback$address_spell)
  set(provider,i=need,j="latitude",value=fallback$latitude[index])
  set(provider,i=need,j="longitude",value=fallback$longitude[index])
  provider[, c("address_spell","address_key") := NULL]
  provider
}

prepare_provider_snapshots <- function(source_paths,census_pairs,emergency_location_paths) {
  sources <- lapply(source_paths,function(path) with_source_csv(path,"provider[ _]?info.*\\.csv$",read_provider_csv))
  provider <- rbindlist(do.call(c,sources))
  if (!nrow(provider)) stop("No provider records")
  provider <- repair_provider_identifiers(provider)
  provider[, c("original_identifier","normalized_name") := NULL]
  keys <- c("facility_certification_number","provider_snapshot_date")
  duplicated_records <- duplicated(provider,by=keys) | duplicated(provider,by=keys,fromLast=TRUE)
  if (any(duplicated_records)) {
    conflict <- provider[duplicated_records,lapply(.SD,uniqueN),by=keys]
    if (any(as.matrix(conflict[,setdiff(names(conflict),keys),with=FALSE])>1)) stop("Conflicting versions of a dated provider record")
    provider <- unique(provider,by=keys)
  }
  candidates <- list(data.table(address_key=character(),latitude=numeric(),longitude=numeric(),source_type=character(),
                                priority=integer(),source_path=character(),source_row=integer()))
  for (i in seq_len(nrow(census_pairs))) {
    result <- read_census_candidates(census_pairs$input_path[i],census_pairs$response_path[i],census_pairs$priority_path[i])
    if (!is.null(result)) candidates[[length(candidates)+1L]] <- result
  }
  for (i in seq_along(emergency_location_paths)) {
    path <- unname(emergency_location_paths[i])
    priority <- if (is.null(names(emergency_location_paths))) path else names(emergency_location_paths)[i]
    result <- read_emergency_candidates(path,priority)
    if (!is.null(result)) candidates[[length(candidates)+1L]] <- result
  }
  resolve_provider_coordinates(provider,rbindlist(candidates))
}

baseline_provider_snapshot <- function(providers) {
  fields <- c("facility_certification_number","provider_snapshot_date","state_code","ownership_description",
              "certified_bed_count","hospital_affiliation","overall_quality_rating","health_inspection_rating",
              "quality_measure_rating","staffing_rating","provider_reported_nursing_hours_per_resident_day")
  baseline <- providers[provider_snapshot_date==as.IDate("2018-12-01"),..fields]
  if (!nrow(baseline) || anyDuplicated(baseline$facility_certification_number)) stop("Incomplete baseline source")
  baseline
}
