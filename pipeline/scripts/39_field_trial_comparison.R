# Season update, step 2: how did the delivered 2027 classes do on the
# 2026 field-trial reefs, and what changes with the newer evidence?
#
# Question 1: the delivered density-aware v2 classes used dives and tows to
# 31 May 2026. On the Cairns-sector field-trial reefs, did the dives and tows
# made from 1 June to 11 October 2026 fall where those classes pointed?
# Question 2: with evidence to 11 October (38, then 20-37), how do the classes
# of these reefs change, and does the reef density part change?
#
# Design (question 1): strictly forward. Classes and site order from the
# archived previous version (outputs/site_ranking/archive/, script 40); outcomes are
# records after cfg season_update$previous_end, none of which the product saw.
# The product was made after these records (November 2026), so crews could not
# have used it, but the dives were still directed by tows and crew choice.
#   dives   matched to designated sites (site name, else nearest on the reef
#           within 100 m, as in 15-37). Outcome ghost (0 COTS), low
#           (< 0.02 COTS per minute) or problematic; > 0.04 the management
#           target. At the protocol's operating points (dive rule A-D, tow
#           zone A-C) the share of > 0.04 and problematic dives at sites in
#           the class cut, and of ghost and low dives outside it.
#   tows    midpoint linked to the nearest designated site on the same reef
#           within 300 m. Strong (COTS seen, >= 2 scars or common scars) vs
#           strict negative tows.
#   order   within-reef AUC of the delivered site order (site + visit rank),
#           weighted by positive x negative pairs.
# Baselines at the same effort: random sites (exact expectation: the share of
# the reef's designated sites in the cut, weighted by each reef's dives or
# tows) and, for tows, the share of all linked tows at sites in the cut (where
# crews towed, whatever they found).
# Design (question 2): old vs new class per designated site, reef density and
# class basis per reef. The new classes saw these records, so they cannot be
# scored on them.
# Outputs: tables/field_trial_*.csv; outputs/site_ranking/season_update_<tag>/
# with the renamed products and a light KMZ of the region for field use.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
source(file.path(cfg$final_dir, "R", "cull_sites.R"))
source(file.path(cfg$final_dir, "R", "density_classes.R"))
su <- cfg$season_update
sr <- cfg$site_ranking
strong_classes <- c("direct_cots", "multiple_counted_scars", "legacy_common_scars")
classes <- c("A", "B", "C", "D", "E")
cuts <- list(`A-C (tow zone)` = c("A", "B", "C"), `A-D (dive rule)` = c("A", "B", "C", "D"))
link_m <- 300
region_buffer_m <- 3000
simplify_m <- 3
site_dir <- file.path(cfg$dirs$outputs, "site_ranking")
out_dir <- file.path(site_dir, paste0("season_update_", su$tag))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Field-trial reefs (user list, 21 December 2026); groups as listed.
trial <- tibble::tribble(
  ~group, ~label,
  "Sudbury", "17-001a", "Briggs", "16-074", "Thetford", "16-068", "Moore", "16-071", "Milln", "16-067",
  "Arlington", "16-064", "Flynn", "16-065", "Breaking Patches", "16-042", "Michaelmas", "16-060",
  "Upolu / Vlasoff", "16-046", "Upolu / Vlasoff", "16-044b", "Green Island", "16-049",
  "Fitzroy Is.", "16-054a", "Fitzroy Is.", "16-054b", "Fitzroy Is.", "16-055",
  "Pellowe", "16-070", "Elford", "16-073", "Scott", "17-004")

# --- Classes: delivered (evidence to 31 May) and updated --------------------------
read_v2 <- function(path) utils::read.csv(path, stringsAsFactors = FALSE) |>
  dplyr::mutate(label = reef_id(.data$reef_name), key = paste(.data$reef_name, clean_site_name(.data$site_name), sep = "||"))
prev_dir <- file.path(site_dir, "archive", paste0("evidence_", format(su$previous_end, "%Y%m%d")))   # 40 writes it
old <- read_v2(file.path(prev_dir, "cots_cull_site_priority_density_v2_2027.csv"))
new <- read_v2(file.path(site_dir, "cots_cull_site_priority_density_v2_2027.csv"))
stopifnot(setequal(old$key, new$key), all(trial$label %in% old$label))
cmp <- old |>
  dplyr::filter(.data$label %in% trial$label) |>
  dplyr::transmute(group = trial$group[match(.data$label, trial$label)], label = .data$label, reef_name = .data$reef_name,
                   site_name = .data$site_name, cull_site_id = .data$cull_site_id, key = .data$key,
                   class_old = .data$priority_density_v2, rank_old = .data$site_visit_rank, sites_on_reef = .data$sites_on_reef,
                   density_old = .data$reef_density_v2, basis_old = .data$class_basis, evidence_old = .data$evidence,
                   within_old = .data$priority_within_reef)
m <- match(cmp$key, new$key)
cmp <- cmp |>
  dplyr::mutate(class_new = new$priority_density_v2[m], rank_new = new$site_visit_rank[m], density_new = new$reef_density_v2[m],
                basis_new = new$class_basis[m], evidence_new = new$evidence[m], within_new = new$priority_within_reef[m],
                untowed_new = new$untowed_12m[m],
                shift = match(.data$class_old, classes) - match(.data$class_new, classes))   # > 0: moved up

# --- Records after the delivered evidence end ----------------------------------------
sites_sf <- read_designated_sites(cfg)
site_xy <- sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(sf::st_geometry(sites_sf))))[, 1:2]
site_lab <- reef_id(sites_sf$reef_name)
dives_all <- matched_cull_dives(cfg, sites_sf)
dives_all$label <- reef_id(dives_all$reef_name)
after <- function(d) d$survey_date > su$previous_end & d$survey_date <= sr$evidence_end
dv <- dives_all[after(dives_all) & dives_all$label %in% trial$label, ]
dv$key <- sites_sf$site_key[dv$site_row]
dv$class_old <- cmp$class_old[match(dv$key, cmp$key)]
dv$rank_old <- cmp$rank_old[match(dv$key, cmp$key)]
dv$high <- dv$cpue > 0.04
dv$group <- trial$group[match(dv$label, trial$label)]

tows <- readRDS(checked_input(cfg, "manta_tows")) |>
  dplyr::select("visit_id", "survey_date", "reef_name", "manta_evidence_class") |>
  dplyr::inner_join(readRDS(checked_input(cfg, "footprint_links"))$manta |>
                      dplyr::transmute(.data$visit_id, x = (.data$start_x + .data$end_x) / 2, y = (.data$start_y + .data$end_y) / 2),
                    by = "visit_id") |>
  dplyr::mutate(label = reef_id(.data$reef_name))
tw <- tows[after(tows) & tows$label %in% trial$label & is.finite(tows$x), ]
tw$site_row <- NA_integer_
for (lab in unique(tw$label)) {
  i <- which(tw$label == lab)
  s <- which(site_lab == lab)
  if (!length(s)) next
  nn <- FNN::get.knnx(site_xy[s, , drop = FALSE], cbind(tw$x[i], tw$y[i]), k = 1)
  ok <- nn$nn.dist[, 1] <= link_m
  tw$site_row[i[ok]] <- s[nn$nn.index[ok, 1]]
}
tw$key <- sites_sf$site_key[tw$site_row]
tw$class_old <- cmp$class_old[match(tw$key, cmp$key)]
tw$rank_old <- cmp$rank_old[match(tw$key, cmp$key)]
tw$strong <- tw$manta_evidence_class %in% strong_classes
tw$negative <- tw$manta_evidence_class == "strict_negative"
tw$group <- trial$group[match(tw$label, trial$label)]

# Tow support for each dive: a strong tow within 100 m (the protocol's
# exemption distance) or 300 m in the 30 days up to the dive. Dives without
# it are the ones the A-D dive rule governs; the rest go ahead whatever the
# class. Dives on other intel (operator reports, crew knowledge) are not in the
# records, so they fall in "no strong-tow support" (user note, 21 December:
# Sudbury's dense sites were dived on other intel, not tows).
dxy <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(dv, coords = c("longitude", "latitude"), crs = 4326), sf::st_crs(sites_sf)))
st <- tows[tows$manta_evidence_class %in% strong_classes & is.finite(tows$x), ]
near_strong <- function(i, r) {
  s <- st$label == dv$label[i] & st$survey_date <= dv$survey_date[i] & st$survey_date > dv$survey_date[i] - 30
  any(sqrt((st$x[s] - dxy[i, 1])^2 + (st$y[s] - dxy[i, 2])^2) <= r)
}
dv$strong_tow_100m <- vapply(seq_len(nrow(dv)), near_strong, logical(1), r = 100)
dv$strong_tow_300m <- vapply(seq_len(nrow(dv)), near_strong, logical(1), r = 300)
dv$nearest_tow_30d_m <- vapply(seq_len(nrow(dv)), function(i) {
  s <- tows$label == dv$label[i] & tows$survey_date <= dv$survey_date[i] & tows$survey_date > dv$survey_date[i] - 30 & is.finite(tows$x)
  if (!any(s)) NA_real_ else round(min(sqrt((tows$x[s] - dxy[i, 1])^2 + (tows$y[s] - dxy[i, 2])^2)))
}, numeric(1))
write_table(dv |>
              dplyr::transmute(group = .data$group, reef_name = .data$reef_name, survey_date = .data$survey_date, site_name = .data$site_name,
                               voyage = .data$VoyageTitle, total_cots = .data$total_cots, bottom_time = .data$bottom_time,
                               cpue = round(.data$cpue, 4), outcome = .data$outcome, class_old = .data$class_old,
                               strong_tow_100m = .data$strong_tow_100m, strong_tow_300m = .data$strong_tow_300m,
                               nearest_tow_30d_m = .data$nearest_tow_30d_m) |>
              dplyr::arrange(.data$group, .data$survey_date), cfg, "field_trial_dives_since.csv")

# Last records per reef (checks the user's table; RHIS is not used by the ranking).
last_rec <- trial |>
  dplyr::mutate(last_tow = as.Date(vapply(.data$label, function(l) {
                  d <- tows$survey_date[tows$label == l]; if (length(d)) as.character(max(d)) else NA_character_ }, "")),
                last_dive = as.Date(vapply(.data$label, function(l) {
                  d <- dives_all$survey_date[dives_all$label == l]; if (length(d)) as.character(max(d)) else NA_character_ }, "")))

# --- Question 1: delivered classes against the new records -------------------------
auc_within <- function(score, y, g) {
  parts <- lapply(split(seq_along(y), g), function(i) {
    p <- sum(y[i]); n <- sum(!y[i])
    if (!p || !n) return(c(0, 0))
    r <- rank(score[i])
    c((sum(r[y[i]]) - p * (p + 1) / 2), p * n)
  })
  s <- Reduce(`+`, parts)
  if (s[2] == 0) NA_real_ else s[1] / s[2]
}
site_share <- function(lab, cls) {   # share of the reef's designated sites in the cut (old classes)
  x <- cmp$class_old[cmp$label == lab]
  mean(x %in% cls)
}
perf_rows <- function(d, what, g) {
  dplyr::bind_rows(lapply(names(cuts), function(cn) {
    cls <- cuts[[cn]]
    inn <- d$class_old %in% cls
    rnd <- vapply(d$label, site_share, numeric(1), cls = cls)
    if (what == "dives") {
      tibble::tibble(
        scope = g, records = "dives", cut = cn, dives = nrow(d), high = sum(d$high), problematic = sum(d$outcome == "problematic"),
        low = sum(d$outcome == "low"), ghost = sum(d$outcome == "ghost"),
        high_kept = mean(inn[d$high]), high_kept_random = mean(rnd[d$high]),
        problematic_kept = mean(inn[d$outcome == "problematic"]), problematic_kept_random = mean(rnd[d$outcome == "problematic"]),
        ghost_avoided = mean(!inn[d$outcome == "ghost"]), ghost_avoided_random = mean(1 - rnd[d$outcome == "ghost"]),
        low_avoided = mean(!inn[d$outcome == "low"]), low_avoided_random = mean(1 - rnd[d$outcome == "low"]),
        high_missed = sum(d$high & !inn), ghost_avoided_n = sum(d$outcome == "ghost" & !inn),
        auc_problematic_within_reef = auc_within(-d$rank_old, d$outcome == "problematic", d$label),
        auc_high_within_reef = auc_within(-d$rank_old, d$high, d$label))
    } else {
      inf <- d$strong | d$negative
      tibble::tibble(
        scope = g, records = "tows linked to a site", cut = cn, tows = nrow(d), strong = sum(d$strong), negative = sum(d$negative),
        weak = sum(d$manta_evidence_class == "weak_single_or_present_scar"),
        strong_in_cut = mean(inn[d$strong]), all_tows_in_cut = mean(inn), strong_in_cut_random_sites = mean(rnd[d$strong]),
        lift_vs_tow_effort = mean(inn[d$strong]) / mean(inn),
        negative_outside_cut = mean(!inn[d$negative]),
        auc_strong_vs_negative_within_reef = auc_within(-d$rank_old[inf], d$strong[inf], d$label[inf]))
    }
  }))
}
dvm <- dv[!is.na(dv$class_old), ]
twm <- tw[!is.na(tw$class_old), ]
log_message(nrow(dv), " dives after ", su$previous_end, " on trial reefs (", nrow(dvm), " at designated sites); ",
            nrow(tw), " tows (", nrow(twm), " within ", link_m, " m of a designated site)")
perf_dives <- dplyr::bind_rows(perf_rows(dvm, "dives", "all trial reefs"),
                               perf_rows(dvm[!dvm$strong_tow_100m, ], "dives", "all trial reefs, no strong tow within 100 m (dive rule applies)"),
                               perf_rows(dvm[dvm$group != "Sudbury", ], "dives", "trial reefs without Sudbury (dived on other intel)"),
                               dplyr::bind_rows(lapply(split(dvm, dvm$group), function(d) perf_rows(d, "dives", d$group[1]))))
perf_tows <- dplyr::bind_rows(perf_rows(twm, "tows", "all trial reefs"),
                              dplyr::bind_rows(lapply(split(twm, twm$group), function(d) perf_rows(d, "tows", d$group[1]))))
write_table(perf_dives, cfg, "field_trial_old_classes_dives.csv")
write_table(perf_tows, cfg, "field_trial_old_classes_tows.csv")
by_class <- dplyr::bind_rows(
  dvm |> dplyr::group_by(class = .data$class_old) |>
    dplyr::summarise(records = "dives", n = dplyr::n(), ghost = sum(.data$outcome == "ghost"), low = sum(.data$outcome == "low"),
                     problematic = sum(.data$outcome == "problematic"), high = sum(.data$high), mean_cpue = mean(.data$cpue),
                     sites_dived = dplyr::n_distinct(.data$key), .groups = "drop"),
  twm |> dplyr::group_by(class = .data$class_old) |>
    dplyr::summarise(records = "tows", n = dplyr::n(), strong = sum(.data$strong), negative = sum(.data$negative),
                     strong_rate = mean(.data$strong), sites_towed = dplyr::n_distinct(.data$key), .groups = "drop"))
by_class$designated_sites <- as.numeric(table(factor(cmp$class_old, classes))[by_class$class])
write_table(by_class, cfg, "field_trial_old_classes_by_class.csv")

# --- Question 2: what changes with the newer evidence --------------------------------
cnt <- function(x) as.list(table(factor(x, classes)))
reef_change <- cmp |>
  dplyr::group_by(.data$group, .data$label, .data$reef_name) |>
  dplyr::summarise(sites = dplyr::n(),
                   basis_old = dplyr::first(.data$basis_old), basis_new = dplyr::first(.data$basis_new),
                   density_old = dplyr::first(.data$density_old), density_new = dplyr::first(.data$density_new),
                   old_A = sum(.data$class_old == "A"), old_B = sum(.data$class_old == "B"), old_C = sum(.data$class_old == "C"),
                   old_D = sum(.data$class_old == "D"), old_E = sum(.data$class_old == "E"),
                   new_A = sum(.data$class_new == "A"), new_B = sum(.data$class_new == "B"), new_C = sum(.data$class_new == "C"),
                   new_D = sum(.data$class_new == "D"), new_E = sum(.data$class_new == "E"),
                   unchanged = sum(.data$shift == 0), up = sum(.data$shift > 0), down = sum(.data$shift < 0),
                   moved_2_or_more = sum(abs(.data$shift) >= 2), .groups = "drop") |>
  dplyr::mutate(dives_since = vapply(.data$label, function(l) sum(dv$label == l), integer(1)),
                problematic_dives_since = vapply(.data$label, function(l) sum(dv$label == l & dv$outcome == "problematic"), integer(1)),
                tows_since = vapply(.data$label, function(l) sum(tw$label == l), integer(1)),
                strong_tows_since = vapply(.data$label, function(l) sum(tw$label == l & tw$strong), integer(1)),
                last_tow = last_rec$last_tow[match(.data$label, last_rec$label)],
                last_dive = last_rec$last_dive[match(.data$label, last_rec$label)]) |>
  dplyr::arrange(match(.data$label, trial$label))
write_table(reef_change, cfg, "field_trial_class_changes_reefs.csv")
transitions <- as.data.frame.matrix(table(old = factor(cmp$class_old, classes), new = factor(cmp$class_new, classes)))
transitions <- tibble::as_tibble(cbind(old = rownames(transitions), transitions))
write_table(transitions, cfg, "field_trial_class_transitions.csv")
site_change <- cmp |>
  dplyr::mutate(dives_since = vapply(.data$key, function(k) sum(dv$key %in% k), integer(1)),
                problematic_dives_since = vapply(.data$key, function(k) sum(dv$key %in% k & dv$outcome == "problematic"), integer(1)),
                max_cpue_since = vapply(.data$key, function(k) { x <- dv$cpue[dv$key %in% k]; if (length(x)) round(max(x), 3) else NA_real_ }, 0),
                tows_since = vapply(.data$key, function(k) sum(tw$key %in% k), integer(1)),
                strong_tows_since = vapply(.data$key, function(k) sum(tw$key %in% k & tw$strong), integer(1))) |>
  dplyr::select(-"key") |>
  dplyr::arrange(match(.data$label, trial$label), .data$rank_new)
write_table(site_change, cfg, "field_trial_class_changes_sites.csv")

# --- Renamed products ----------------------------------------------------------------
stem <- paste0("cots_cull_site_priority_density_v2_2027_evidence", su$tag)
file.copy(file.path(site_dir, "cots_cull_site_priority_density_v2_2027.csv"), file.path(out_dir, paste0(stem, ".csv")), overwrite = TRUE)
file.copy(file.path(site_dir, "cots_cull_site_priority_density_v2_2027_reefs.csv"), file.path(out_dir, paste0(stem, "_reefs.csv")), overwrite = TRUE)
file.copy(file.path(site_dir, "cots_cull_site_priority_density_v2_2027.kmz"), file.path(out_dir, paste0(stem, ".kmz")), overwrite = TRUE)
file.copy(file.path(cfg$dirs$tables, "field_trial_class_changes_sites.csv"), file.path(out_dir, "field_trial_class_changes_sites.csv"), overwrite = TRUE)
file.copy(file.path(cfg$dirs$tables, "field_trial_class_changes_reefs.csv"), file.path(out_dir, "field_trial_class_changes_reefs.csv"), overwrite = TRUE)

# --- Light KMZ of the region for field use -------------------------------------------
# Every designated site within region_buffer_m of a trial reef's sites, coloured
# by the updated class; polygons simplified to simplify_m; short pop-ups; the
# exploration zones (21, updated tows) clipped to the region as a separate,
# initially hidden folder.
esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
trial_rows <- which(site_lab %in% trial$label)
box <- sf::st_as_sfc(sf::st_bbox(sites_sf[trial_rows, ])) |> sf::st_buffer(region_buffer_m)
in_region <- which(lengths(sf::st_intersects(sites_sf, box)) > 0)
reg <- sites_sf[in_region, ]
reg$key <- reg$site_key
reg$label <- reef_id(reg$reef_name)
mn <- match(reg$key, new$key)
mo <- match(reg$key, old$key)
reg$class_new <- new$priority_density_v2[mn]
reg$class_old <- old$priority_density_v2[mo]
reg$rank_new <- new$site_visit_rank[mn]
reg$sites_on_reef <- new$sites_on_reef[mn]
reg$density_new <- new$reef_density_v2[mn]
reg$evidence_new <- new$evidence[mn]
reg$cull_site_id <- new$cull_site_id[mn]
reg <- reg[!is.na(reg$class_new), ]
geom <- sf::st_simplify(sf::st_make_valid(sf::st_geometry(reg)), preserveTopology = TRUE, dTolerance = simplify_m) |>
  sf::st_transform(4326)
ring_kml <- function(m) paste(sprintf("%.6f,%.6f", m[, 1], m[, 2]), collapse = " ")
poly_kml <- function(g) {
  polys <- if (inherits(g, "MULTIPOLYGON")) lapply(seq_along(g), function(i) g[[i]]) else if (inherits(g, "POLYGON")) list(unclass(g)) else list()
  if (!length(polys)) return("")
  body <- vapply(polys, function(p) paste0(
    "<Polygon><outerBoundaryIs><LinearRing><coordinates>", ring_kml(p[[1]]), "</coordinates></LinearRing></outerBoundaryIs>",
    if (length(p) > 1) paste0(vapply(p[-1], function(r) paste0("<innerBoundaryIs><LinearRing><coordinates>", ring_kml(r),
                                                                  "</coordinates></LinearRing></innerBoundaryIs>"), ""), collapse = "") else "",
    "</Polygon>"), "")
  if (length(body) == 1) body else paste0("<MultiGeometry>", paste(body, collapse = ""), "</MultiGeometry>")
}
fill <- c(A = "cc4849e3", B = "cc3468eb", C = "9900a1ed", D = "8099e6f5", E = "4d818789")
styles <- paste0(vapply(classes, function(k) sprintf(
  "<Style id=\"p%s\"><LineStyle><color>ff000000</color><width>1</width></LineStyle><PolyStyle><color>%s</color></PolyStyle></Style>",
  k, fill[[k]]), ""), collapse = "")
styles <- paste0(styles, "<Style id=\"z\"><LineStyle><color>ffb48246</color><width>1</width></LineStyle><PolyStyle><color>30b48246</color></PolyStyle></Style>")
placemark <- function(i) {
  desc <- paste0(
    "Priority (evidence to ", format(sr$evidence_end, "%d %b %Y"), "): <b>", reg$class_new[i], "</b><br/>",
    "Previous priority (evidence to ", format(su$previous_end, "%d %b %Y"), "): ", reg$class_old[i], "<br/>",
    "Rank on reef: ", reg$rank_new[i], " of ", reg$sites_on_reef[i], "<br/>",
    "Reef density: ", round(100 * reg$density_new[i]), " % of dives expected problematic<br/>",
    "Last 12 months: ", esc(reg$evidence_new[i]),
    if (!is.na(reg$cull_site_id[i])) paste0("<br/>Cull site ID: ", reg$cull_site_id[i]) else "")
  sprintf("<Placemark><name>%s %s</name><styleUrl>#p%s</styleUrl><description><![CDATA[%s]]></description>%s</Placemark>",
          esc(reg$site_name[i]), reg$class_new[i], reg$class_new[i], desc, poly_kml(geom[[i]]))
}
reef_folders <- vapply(split(seq_len(nrow(reg)), reg$reef_name), function(i) {
  i <- i[order(reg$rank_new[i])]
  sprintf("<Folder><name>%s</name>%s</Folder>", esc(reg$reef_name[i[1]]), paste(vapply(i, placemark, ""), collapse = ""))
}, "")
is_trial <- names(reef_folders) %in% unique(reg$reef_name[reg$label %in% trial$label])
zones_kml <- ""
zpath <- file.path(site_dir, "cots_exploration_zones_2027.gpkg")
if (file.exists(zpath)) {
  z <- sf::st_read(zpath, quiet = TRUE)
  z <- suppressWarnings(sf::st_intersection(sf::st_transform(z, sf::st_crs(sites_sf)), box))
  if (nrow(z)) {
    zg <- sf::st_simplify(sf::st_geometry(z), preserveTopology = TRUE, dTolerance = 10) |> sf::st_transform(4326)
    zname <- paste0(reef_id(z$reef_name), ": ", z$zone)   # nested bands: overlaps shade darker
    zones_kml <- sprintf("<Folder><name>Exploration zones (high-ranked habitat away from cull sites and recent tows)</name><visibility>0</visibility>%s</Folder>",
                         paste(vapply(seq_len(nrow(z)), function(i) sprintf("<Placemark><name>%s</name><visibility>0</visibility><styleUrl>#z</styleUrl>%s</Placemark>",
                                                                            esc(zname[i]), poly_kml(zg[[i]])), ""), collapse = ""))
  }
}
kml <- paste0(
  "<?xml version=\"1.0\" encoding=\"UTF-8\"?><kml xmlns=\"http://www.opengis.net/kml/2.2\"><Document>",
  "<name>COTS cull site priority 2027 (density-aware v2), Cairns field-trial region, evidence to ", format(sr$evidence_end, "%d %b %Y"), "</name>",
  "<description>A red, B orange, C yellow, D pale yellow, E grey. Dive rule: A-D without strong manta evidence; follow-up tow zone: A-C.</description>",
  styles,
  "<Folder><name>Field-trial reefs</name>", paste(reef_folders[is_trial], collapse = ""), "</Folder>",
  "<Folder><name>Other reefs in the region</name>", paste(reef_folders[!is_trial], collapse = ""), "</Folder>",
  zones_kml, "</Document></kml>")
stage <- file.path(cfg$dirs$cache, "field_trial_kmz")
dir.create(stage, showWarnings = FALSE)
writeLines(kml, file.path(stage, "doc.kml"), useBytes = TRUE)
kmz <- file.path(out_dir, paste0(stem, "_cairns_trial_region.kmz"))
if (file.exists(kmz)) file.remove(kmz)
old_wd <- setwd(stage)
utils::zip(normalizePath(kmz, winslash = "/", mustWork = FALSE), "doc.kml", flags = "-q9X")
setwd(old_wd)
log_message("Wrote ", kmz, " (", round(file.info(kmz)$size / 1e3), " kB; ", nrow(reg), " sites on ",
            length(reef_folders), " reefs, ", sum(is_trial), " trial reefs)")

print(perf_dives[perf_dives$scope == "all trial reefs", ], width = Inf)
print(perf_tows[perf_tows$scope == "all trial reefs", ], width = Inf)
print(by_class, width = Inf)
print(transitions)
print(as.data.frame(reef_change[, c("group", "label", "sites", "density_old", "density_new", "basis_new", "old_A", "old_B", "old_C",
                                    "new_A", "new_B", "new_C", "up", "down", "dives_since", "tows_since", "strong_tows_since")]))
