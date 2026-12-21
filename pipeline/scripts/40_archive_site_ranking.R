# Archive one version of the cull-site ranking products.
#
# Question: none; bookkeeping. The 2027 products are re-made each time new
# dive and tow records arrive (38, then 20-37, 21). Every version is kept so a
# crew's KMZ can be traced to the evidence it used, and 39 can score the
# previous version on the records that came after it.
#
# Method: copies the products in --source (default outputs/site_ranking/, the
# current version) to outputs/site_ranking/archive/evidence_<YYYYMMDD>/, named
# by the version's evidence end, with VERSION.json: evidence end, inputs and
# their checksums, git commit, and every archived file's checksum. An existing
# archive folder is never overwritten (pass --overwrite=1 to replace it).
#   --source=<dir>             folder holding the products to archive
#   --evidence_end=YYYY-MM-DD  default cfg$site_ranking$evidence_end
#   --inputs=frozen            record the frozen 29 May inputs (backfilling the
#                              delivered version); default: the current inputs
# The archive folder is git-ignored. Publishing it to the data store
# (products/site_ranking/archive/) is a separate, deliberate step.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
args <- script_args()
site_dir <- file.path(cfg$dirs$outputs, "site_ranking")
source_dir <- if (is.null(args$source)) site_dir else normalizePath(args$source, winslash = "/", mustWork = TRUE)
evidence_end <- as.Date(if (is.null(args$evidence_end)) cfg$site_ranking$evidence_end else args$evidence_end)
frozen <- identical(args$inputs, "frozen")
dest <- file.path(site_dir, "archive", paste0("evidence_", format(evidence_end, "%Y%m%d")))
if (dir.exists(dest) && !identical(args$overwrite, "1")) stop("Archive exists, not overwritten: ", dest)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)

# Products: the three 2027 rankings (within-reef 20, density-aware 20b, v2 37)
# with their per-reef tables and KMZs, the class table, exploration zones (21)
# and any regional field KMZs (39).
files <- list.files(source_dir, pattern = "^cots_(cull_site_priority|exploration_zones).*[.](csv|kmz|gpkg)$", full.names = TRUE)
upd <- file.path(source_dir, paste0("season_update_", cfg$season_update$tag))
if (!frozen && dir.exists(upd)) files <- c(files, list.files(upd, pattern = "_region[.]kmz$", full.names = TRUE))
if (!length(files)) stop("No products found in ", source_dir)
ok <- file.copy(files, dest, overwrite = TRUE)
if (!all(ok)) stop("Copy failed: ", paste(basename(files[!ok]), collapse = ", "))

pin <- function(name) list(file = basename(cfg$inputs[[name]]$path), sha256 = cfg$inputs[[name]]$sha256)
inputs <- if (frozen) {
  list(workbook = pin("manta_workbook"), assessment_dives = pin("assessment_dives_frozen_20260529"),
       manta_tows = pin("manta_tows_frozen_20260529"), footprint_links = pin("footprint_links_frozen_20260529"))
} else {
  list(workbook = pin("season_workbook"), assessment_dives = pin("assessment_dives"), manta_tows = pin("manta_tows"),
       footprint_links = pin("footprint_links"), season_tag = cfg$season_update$tag)
}
commit <- tryCatch(system2("git", c("-C", shQuote(cfg$repo_root), "rev-parse", "HEAD"), stdout = TRUE), error = function(e) NA_character_)
version <- list(
  product = "COTS cull-site priority 2027 (current classes: density-aware v2; also within-reef and density-aware v1)",
  evidence_end = format(evidence_end), evidence_days = cfg$site_ranking$evidence_days, archived = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
  git_commit = commit[1], inputs = inputs,
  files = lapply(stats::setNames(nm = basename(files)), function(f) list(bytes = file.info(file.path(dest, f))$size, sha256 = sha256_file(file.path(dest, f)))))
jsonlite::write_json(version, file.path(dest, "VERSION.json"), auto_unbox = TRUE, pretty = TRUE)
log_message("Archived ", length(files), " files to ", dest)
print(basename(files))
