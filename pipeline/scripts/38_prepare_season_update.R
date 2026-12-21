# Season update, step 1: rebuild the dive and tow inputs of the cull-site
# ranking from the newer program workbook (cfg input season_workbook).
#
# Question: what do the 2027 classes look like with the dives and tows
# recorded after the frozen export (29 May 2026)?
#
# Method: R/season_update.R repeats the upstream code that built the three
# frozen inputs (cull dives, manta tow evidence classes, tow endpoints) and
# applies it to the newer workbook. On the frozen workbook it reproduces all
# three exactly (49,130 dives, 214,319 tows, identical classes and endpoints
# to 0 m; checked 21 December 2026).
#
# Outputs (cache/season_update/, git-ignored; config.R pins them by SHA-256
# as assessment_dives, manta_tows and footprint_links for this branch):
#   cull_observations_<tag>.rds   as frozen/prepared/cull_observations_clean.rds
#   manta_tows_<tag>.rds          the columns of manta_footprints_120m.rds read
#                                 by 20-37
#   footprint_links_<tag>.rds     list(manta = one row per tow with start_x,
#                                 start_y, end_x, end_y in the predictor CRS)
# Then: 20 -> 20b -> 33 -> 34 -> 36 -> 37 -> 21 with cfg evidence_end at the
# last record, and 39 for the field-trial comparison.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
source(file.path(cfg$final_dir, "R", "season_update.R"))
su <- cfg$season_update
out_dir <- file.path(cfg$dirs$cache, "season_update")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
wb <- checked_input(cfg, "season_workbook")

dives <- season_cull_dives(wb)
manta <- season_manta_raw(wb)
tows <- season_manta_tows(manta)
geom <- season_tow_geometry(manta, terra::crs(terra::rast(checked_input(cfg, "predictor_stack_clean"))))

paths <- c(dives = file.path(out_dir, paste0("cull_observations_", su$tag, ".rds")),
           tows = file.path(out_dir, paste0("manta_tows_", su$tag, ".rds")),
           geom = file.path(out_dir, paste0("footprint_links_", su$tag, ".rds")))
saveRDS(dives, paths[["dives"]])
saveRDS(tows, paths[["tows"]])
saveRDS(list(manta = geom), paths[["geom"]])

summary <- tibble::tibble(
  table = c("cull dives", "manta tows", "tow endpoints"),
  rows = c(nrow(dives), nrow(tows), nrow(geom)),
  first = c(min(dives$survey_date), min(tows$survey_date), min(geom$survey_date)),
  last = c(max(dives$survey_date), max(tows$survey_date), max(geom$survey_date)),
  after_previous_version = c(sum(dives$survey_date > su$previous_end), sum(tows$survey_date > su$previous_end),
                          sum(geom$survey_date > su$previous_end)),
  file = basename(paths),
  sha256 = unname(vapply(paths, sha256_file, "")))
write_table(summary, cfg, "season_update_inputs.csv")
print(summary, width = Inf)
print(table(tows$manta_evidence_class[tows$survey_date > su$previous_end]))
