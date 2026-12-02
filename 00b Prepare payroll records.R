library(data.table)

state_number <- c(AL=1L, AK=2L, AZ=4L, AR=5L, CA=6L, CO=8L, CT=9L, DE=10L, DC=11L,
                  FL=12L, GA=13L, HI=15L, ID=16L, IL=17L, IN=18L, IA=19L, KS=20L,
                  KY=21L, LA=22L, ME=23L, MD=24L, MA=25L, MI=26L, MN=27L, MS=28L,
                  MO=29L, MT=30L, NE=31L, NV=32L, NH=33L, NJ=34L, NM=35L, NY=36L,
                  NC=37L, ND=38L, OH=39L, OK=40L, OR=41L, PA=42L, RI=44L, SC=45L,
                  SD=46L, TN=47L, TX=48L, UT=49L, VT=50L, VA=51L, WA=53L, WV=54L,
                  WI=55L, WY=56L, PR=72L, GU=66L, VI=78L, AS=60L, MP=69L)

with_source_csv <- function(path, file_pattern, reader) {
  if (!grepl("\\.zip$", path, ignore.case = TRUE)) return(list(reader(path)))
  members <- utils::unzip(path, list = TRUE)$Name
  members <- members[!grepl("(^/|^[A-Za-z]:|(^|[/\\\\])\\.\\.([/\\\\]|$)|__MACOSX)", members)]
  selected <- members[grepl(file_pattern, basename(members), ignore.case = TRUE)]
  if (any(grepl("providerinfo_download", selected, ignore.case = TRUE))) {
    selected <- selected[!grepl("providerinfo_display", selected, ignore.case = TRUE) |
                           !dirname(selected) %in% dirname(selected[grepl("providerinfo_download", selected, ignore.case = TRUE)])]
  }
  archives <- members[grepl("\\.zip$", members, ignore.case = TRUE)]
  if (!length(c(selected, archives))) stop("No matching source CSV in ", path)
  directory <- tempfile("official-records-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  utils::unzip(path, files = c(selected, archives), exdir = directory)
  direct <- lapply(file.path(directory, selected)[seq_along(selected)], reader)
  nested <- lapply(file.path(directory, archives)[seq_along(archives)], function(archive) {
    names_inside <- utils::unzip(archive, list = TRUE)$Name
    if (!any(grepl(file_pattern, basename(names_inside), ignore.case = TRUE)) &&
        !any(grepl("\\.zip$", names_inside, ignore.case = TRUE))) return(list())
    with_source_csv(archive, file_pattern, reader)
  })
  c(direct, do.call(c, nested))
}

read_source_fields <- function(path, aliases, optional = character()) {
  header <- names(fread(path, nrows = 0L, check.names = FALSE, showProgress = FALSE))
  simplify <- function(x) gsub("[^a-z0-9]", "", tolower(x))
  keys <- simplify(header)
  matching <- vapply(names(aliases), function(field) {
    found <- which(keys %in% simplify(aliases[[field]]))
    if (length(found) > 1L) stop("Ambiguous source field ", field, " in ", path)
    if (!length(found) && !field %in% optional) stop("Missing source field ", field, " in ", path)
    if (length(found)) header[found] else NA_character_
  }, character(1))
  present <- matching[!is.na(matching)]
  records <- fread(path, select = unname(present), colClasses = "character", na.strings = NULL,
                   check.names = FALSE, showProgress = FALSE)
  setnames(records, unname(present), names(present))
  text_fields <- names(records)[!vapply(records, function(x) all(validUTF8(x)), logical(1))]
  for (field in text_fields) {
    values <- records[[field]]
    invalid <- !validUTF8(values)
    values[invalid] <- iconv(values[invalid], from = "windows-1252", to = "UTF-8")
    set(records, j = field, value = values)
  }
  for (field in names(matching)[is.na(matching)]) set(records, j = field, value = NA_character_)
  records
}

payroll_number <- function(values, integer_only = FALSE) {
  text <- trimws(values)
  missing <- is.na(text) | text %chin% c("", "NA", "N/A", "NULL", "NaN", "nan")
  number <- suppressWarnings(as.numeric(text))
  invalid <- !missing & (!is.finite(number) | number < 0 | (integer_only & number != floor(number)))
  number[missing | invalid] <- NA_real_
  list(value = number, invalid = invalid)
}

build_facility_identifiers <- function(certification_numbers) {
  numbers <- sort(unique(unlist(certification_numbers, use.names = FALSE)), method = "radix")
  stopifnot(length(numbers) > 0L, all(grepl("^[A-Z0-9]{6}$", numbers)))
  data.table(facility_certification_number = numbers, facility_identifier = seq_along(numbers))
}

read_payroll_quarter <- function(source_path, year, quarter) {
  roles <- c(registered_nurse = "RN", licensed_practical_nurse = "LPN", certified_nursing_assistant = "CNA")
  aliases <- list(facility_certification_number = "PROVNUM", calendar_date = "WorkDate",
                  state_code = "STATE", county_code = "COUNTY_FIPS", resident_count = "MDScensus")
  for (role in names(roles)) {
    for (contract in c("", "employed_", "contract_")) {
      suffix <- switch(contract, employed_ = "_emp", contract_ = "_ctr", "")
      aliases[[paste0(contract, role, "_hours")]] <- paste0("Hrs_", roles[[role]], suffix)
    }
  }
  hours <- grep("_hours$", names(aliases), value = TRUE)
  pieces <- with_source_csv(source_path, "(PBJ.*Daily.*Nurs|Daily.*Nurse.*Staff).*\\.csv$",
                            function(path) read_source_fields(path, aliases))
  if (length(pieces) != 1L) stop("Expected one national nursing payroll file per quarter")
  records <- pieces[[1L]]
  records[, facility_certification_number := toupper(trimws(facility_certification_number))]
  national <- unique(records$facility_certification_number)
  if (any(!grepl("^[A-Z0-9]{6}$", national))) stop("Invalid certification number in national identifier register")
  records[, calendar_date := as.IDate(calendar_date, format = "%Y%m%d")]
  start <- as.IDate(sprintf("%04d-%02d-01", year, (quarter - 1L) * 3L + 1L))
  end <- seq(as.Date(start), by = "3 months", length.out = 2L)[2L]
  if (any(records$calendar_date < start | records$calendar_date >= end, na.rm = TRUE)) stop("Work date outside quarter")
  records[, state_code := unname(state_number[toupper(trimws(state_code))])]
  records <- records[!is.na(calendar_date) & state_code %in% setdiff(state_number, c(2L,15L,72L,66L,78L,60L,69L))]
  records[, days_since_time_origin := as.integer(calendar_date - as.IDate("1960-01-01"))]
  numeric_fields <- c("county_code", "resident_count", hours)
  for (field in numeric_fields) {
    parsed <- payroll_number(records[[field]], integer_only = field %in% c("resident_count", "county_code"))
    set(records, j = field, value = parsed$value)
    if (field == "resident_count" || field %in% hours) set(records, j = paste0("invalid_", field), value = parsed$invalid)
  }
  records[, county_code := fcase(county_code > 0 & county_code <= 999, as.integer(state_code * 1000 + county_code),
                                 county_code > 999 & floor(county_code / 1000) == state_code, as.integer(county_code),
                                 default = NA_integer_)]
  keys <- c("facility_certification_number", "calendar_date")
  repeated <- duplicated(records, by = keys) | duplicated(records, by = keys, fromLast = TRUE)
  if (any(repeated)) {
    for (field in c("state_code", numeric_fields)) {
      conflicts <- records[repeated, .(conflict = uniqueN(get(field)) > 1L), by = keys][conflict == TRUE]
      if (!nrow(conflicts)) next
      if (field == "state_code") stop("Conflicting states for one facility-day")
      records[conflicts, on = keys, (field) := NA]
      if (field != "county_code") records[conflicts, on = keys, (paste0("invalid_", field)) := TRUE]
    }
    records <- unique(records, by = keys)
  }
  records[, resident_count_quality_flag := fcase(invalid_resident_count, 3L, is.na(resident_count), 2L,
                                                resident_count == 0, 1L, default = 0L)]
  any_invalid <- Reduce(`|`, records[, paste0("invalid_", hours), with = FALSE])
  any_missing <- Reduce(`|`, lapply(records[, ..hours], is.na))
  records[, nursing_hours_quality_flag := fcase(any_invalid, 2L, any_missing, 1L, default = 0L)]
  split_differences <- lapply(names(roles), function(role) {
    total <- paste0(role, "_hours")
    abs(records[[total]] - records[[paste0("employed_", total)]] - records[[paste0("contract_", total)]])
  })
  split_disagrees <- Reduce(`|`, lapply(split_differences, function(x) x > 1e-6))
  records[, employment_type_quality_flag := fcase(any_missing, 2L, split_disagrees, 1L, default = 0L)]
  for (contract in c("", "employed_", "contract_")) {
    chosen <- paste0(contract, names(roles), "_hours")
    set(records, j = paste0("total_", contract, "nursing_hours"), value = Reduce(`+`, records[, ..chosen]))
  }
  records[, (grep("^invalid_", names(records), value = TRUE)) := NULL]
  setattr(records, "national_certification_numbers", national)
  records
}
