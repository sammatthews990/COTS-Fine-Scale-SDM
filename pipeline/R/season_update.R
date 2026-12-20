# Season update: rebuild the three dive and tow inputs of the cull-site
# ranking (20-37) from a newer COTS Control Program workbook (Manta, Cull
# sheets in the CSIRO/AIMS export format).
#
# The functions repeat the upstream code that built the frozen inputs, so a
# newer export yields the same tables with more rows:
#   season_cull_dives()   = upstream/cots_sdm_v2/R/io.R read_cull_observations()
#                           (frozen/prepared/cull_observations_clean.rds)
#   season_manta_tows()   = hmsc_geomorphic_v3/scripts/02 manta block +
#                           hmsc_corrected_v4/R/helpers.R classify_manta_evidence()
#                           with the v4 policy (strong: >= 2 scars or code "c";
#                           weak: 1 scar or code "p")
#                           (frozen/hmsc_v4/manta_footprints_120m.rds, columns
#                           read by 20-37 only)
#   season_tow_geometry() = hmsc_geomorphic_v3/R/footprints.R project_endpoints()
#                           and the endpoint-length fallback of line_cell_links()
#                           (frozen/hmsc_v3/footprint_links_120m.rds $manta,
#                           one row per tow with start_x/start_y/end_x/end_y)
# Tow ids are "<workbook file name>||<row>", as upstream; 34 reads the row as
# towing order. Tow ids from different exports therefore never match.

season_valid_lonlat <- function(longitude, latitude) {
  is.finite(longitude) & is.finite(latitude) &
    dplyr::between(longitude, 140, 160) & dplyr::between(latitude, -30, -5)
}

season_cull_dives <- function(path) {
  raw <- suppressWarnings(readxl::read_excel(path, sheet = "Cull"))
  need <- c("CrownOfThornsStarfishCullDiveId", "SurveyDate", "VoyageTitle", "ReefName", "CullSiteName",
            "Latitude", "Longitude", "Bottomtime", "Cohort1", "Cohort2", "Cohort3", "Cohort4")
  miss <- setdiff(need, names(raw))
  if (length(miss)) stop("Cull sheet is missing: ", paste(miss, collapse = ", "))
  raw |>
    dplyr::mutate(
      source_record_id = dplyr::row_number(),
      survey_date = as.Date(substr(as.character(.data$SurveyDate), 1, 10)),
      year = lubridate::year(.data$survey_date),
      month = lubridate::month(.data$survey_date),
      financial_year_start = dplyr::if_else(.data$month >= 7L, .data$year, .data$year - 1L),
      financial_year = sprintf("FY%02d/%02d", .data$financial_year_start %% 100, (.data$financial_year_start + 1L) %% 100),
      cohort_non_missing = rowSums(!is.na(dplyr::pick("Cohort1", "Cohort2", "Cohort3", "Cohort4"))),
      total_cots = rowSums(dplyr::pick("Cohort1", "Cohort2", "Cohort3", "Cohort4"), na.rm = TRUE),
      total_cots = dplyr::if_else(.data$cohort_non_missing == 0L, NA_real_, .data$total_cots),
      bottom_time = as.numeric(.data$Bottomtime),
      dive_cpue = .data$total_cots / .data$bottom_time,
      reef_name = trimws(as.character(.data$ReefName)),
      site_name = trimws(as.character(.data$CullSiteName)),
      longitude = as.numeric(.data$Longitude),
      latitude = as.numeric(.data$Latitude),
      site_id = paste(.data$reef_name, .data$site_name, sprintf("%.6f", .data$longitude),
                      sprintf("%.6f", .data$latitude), sep = "||")) |>
    dplyr::filter(!is.na(.data$survey_date), is.finite(.data$longitude), is.finite(.data$latitude),
                  !is.na(.data$bottom_time), .data$bottom_time > 0, !is.na(.data$total_cots))
}

# Manta rows as upstream (02 + v4 classification), tows with valid start
# coordinates only.
season_manta_raw <- function(path) {
  raw <- suppressWarnings(readxl::read_excel(path, sheet = "Manta"))
  need <- c("SurveyTime", "ReefName", "StartLatitude", "StartLongitude", "EndLatitude", "EndLongitude",
            "TowDistance", "CrownOfThornsStarfishCount", "FeedingScarCountRangeCode", "ScarsCount")
  miss <- setdiff(need, names(raw))
  if (length(miss)) stop("Manta sheet is missing: ", paste(miss, collapse = ", "))
  raw |>
    dplyr::transmute(
      visit_id = paste0(basename(path), "||", dplyr::row_number()),
      survey_date = as.Date(substr(as.character(.data$SurveyTime), 1, 10)),
      year = lubridate::year(.data$survey_date),
      reef_name = trimws(as.character(.data$ReefName)),
      start_latitude = as.numeric(.data$StartLatitude), start_longitude = as.numeric(.data$StartLongitude),
      end_latitude = as.numeric(.data$EndLatitude), end_longitude = as.numeric(.data$EndLongitude),
      tow_distance_m = as.numeric(.data$TowDistance),
      cots_count = as.numeric(.data$CrownOfThornsStarfishCount),
      scar_code = tolower(trimws(as.character(.data$FeedingScarCountRangeCode))),
      scar_count = as.numeric(.data$ScarsCount)) |>
    dplyr::mutate(informative = !is.na(.data$cots_count) & .data$scar_code %in% c("a", "p", "c"),
                  strict_negative = .data$informative & .data$cots_count == 0 & .data$scar_code == "a" &
                    (is.na(.data$scar_count) | .data$scar_count == 0)) |>
    dplyr::filter(!is.na(.data$survey_date), !is.na(.data$reef_name), .data$reef_name != "",
                  season_valid_lonlat(.data$start_longitude, .data$start_latitude))
}

season_manta_tows <- function(manta, strong_scar_count = 2L, strong_codes = c("c", "common"),
                              weak_codes = c("p", "present")) {
  code <- manta$scar_code
  direct <- dplyr::coalesce(manta$cots_count > 0, FALSE)
  multiple <- dplyr::coalesce(manta$scar_count >= strong_scar_count, FALSE)
  common <- code %in% strong_codes
  weak <- !direct & !multiple & !common & (dplyr::coalesce(manta$scar_count == 1, FALSE) | code %in% weak_codes)
  strict <- dplyr::coalesce(manta$strict_negative, FALSE)
  tibble::tibble(
    visit_id = manta$visit_id, survey_date = manta$survey_date, year = manta$year, reef_name = manta$reef_name,
    manta_strong_positive = direct | multiple | common, manta_weak_scar = weak, manta_strict_negative = strict,
    manta_evidence_class = dplyr::case_when(direct ~ "direct_cots", multiple ~ "multiple_counted_scars",
                                            common ~ "legacy_common_scars", weak ~ "weak_single_or_present_scar",
                                            strict ~ "strict_negative", TRUE ~ "uninformative"))
}

season_tow_geometry <- function(manta, target_crs) {
  start <- sf::sf_project("EPSG:4326", target_crs, as.matrix(manta[, c("start_longitude", "start_latitude")]))
  ok_end <- season_valid_lonlat(manta$end_longitude, manta$end_latitude)
  end <- sf::sf_project("EPSG:4326", target_crs, cbind(ifelse(ok_end, manta$end_longitude, manta$start_longitude),
                                                        ifelse(ok_end, manta$end_latitude, manta$start_latitude)))
  out <- tibble::tibble(visit_id = manta$visit_id, survey_date = manta$survey_date, year = manta$year,
                        reef_name = manta$reef_name, start_x = start[, 1], start_y = start[, 2],
                        end_x = end[, 1], end_y = end[, 2], geometry_fallback = !ok_end)
  # Endpoints more than 3x the reported tow distance apart: a point at the start.
  geometric <- sqrt((out$end_x - out$start_x)^2 + (out$end_y - out$start_y)^2)
  bad <- is.finite(manta$tow_distance_m) & manta$tow_distance_m > 0 & is.finite(geometric) &
    geometric / manta$tow_distance_m > 3
  out$end_x[bad] <- out$start_x[bad]
  out$end_y[bad] <- out$start_y[bad]
  out$geometry_fallback[bad] <- TRUE
  out
}
