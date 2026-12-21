# Field-trial brief maps: Briggs and Sudbury reefs.
#
# Question: how does the proposed on-water procedure, and the January 2027
#   field-trial asks, look on the reefs the trial voyage is likely to visit?
# Method: the density-aware v2 classes (37) and exploration zones (21) over
#   Esri imagery, in the same colours as the 2027 KMZ (A red, B orange,
#   C yellow, D pale yellow, E grey; zones purple, darker = better habitat),
#   with manta tows of the last five seasons, the follow-up A-C tow zone and
#   numbered callouts keyed to the procedure printed beside each map.
# Validation: none; an illustration for the dive-supervisor brief. It shows
#   the rules, not measured performance. Re-run after 37 -> 21 when the
#   classes are refreshed.
#
# Output: outputs/figures/field_trial_brief_<reef>[_<tag>].png (one per reef).
#
# Arguments (all optional; default = this checkout's pinned inputs):
#   --ranking_dir=  folder with cots_cull_site_priority_density_v2_2027.csv and
#                   cots_exploration_zones_2027.gpkg (e.g. an archive/evidence_<date> folder)
#   --tows=, --links=  season-update manta_tows_<tag>.rds and footprint_links_<tag>.rds (38)
#   --evidence_end=YYYY-MM-DD  last date of evidence behind the classes
#   --tag=          suffix for the output files

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

reefs <- c(briggs = "16-074", sudbury = "17-001a")
map_crs <- sf::st_crs(7855)   # GDA2020 / MGA zone 55, as the predictor stacks
args <- script_args()
ranking_dir <- if (is.null(args$ranking_dir)) file.path(cfg$dirs$outputs, "site_ranking") else args$ranking_dir
evidence_end <- if (is.null(args$evidence_end)) cfg$site_ranking$evidence_end else as.Date(args$evidence_end)
tows_path <- if (is.null(args$tows)) checked_input(cfg, "manta_tows") else args$tows
links_path <- if (is.null(args$links)) checked_input(cfg, "footprint_links") else args$links
out_tag <- if (is.null(args$tag)) "" else paste0("_", args$tag)

# KMZ colours (R/site_selection.R priority_kml; same hex as fig17/fig22).
priority_cols <- c(A = "#e34948", B = "#eb6834", C = "#eda100", D = "#f2d98d", E = "#898781")
zone_fill <- "#7b68d9"
zone_alpha <- 0.28

# --- inputs ------------------------------------------------------------------------
sites_v2 <- utils::read.csv(file.path(ranking_dir, "cots_cull_site_priority_density_v2_2027.csv"), stringsAsFactors = FALSE)
cull_sites <- sf::st_read(file.path(cfg$dirs$cache, "cull_sites_designated.gpkg"), quiet = TRUE)
cull_sites <- cull_sites[!duplicated(paste(cull_sites$reef_name, cull_sites$site_name)), ]
k <- match(paste(cull_sites$reef_name, cull_sites$site_name), paste(sites_v2$reef_name, sites_v2$site_name))
cull_sites$class <- sites_v2$priority_density_v2[k]
cull_sites$rank_on_reef <- sites_v2$rank_on_reef[k]
cull_sites <- sf::st_transform(cull_sites, map_crs)

explore <- sf::st_transform(sf::st_read(file.path(ranking_dir, "cots_exploration_zones_2027.gpkg"), quiet = TRUE), map_crs)
zone_levels <- unique(explore$zone[order(explore$habitat_floor)])
explore$zone <- factor(explore$zone, zone_levels)

features <- sf::st_transform(sf::st_read(checked_input(cfg, "reef_features"), quiet = TRUE), map_crs)

tow_geom <- readRDS(links_path)$manta |>
  dplyr::group_by(.data$visit_id) |>
  dplyr::summarise(sx = dplyr::first(.data$start_x), sy = dplyr::first(.data$start_y),
                   ex = dplyr::first(.data$end_x), ey = dplyr::first(.data$end_y), .groups = "drop")
tows <- readRDS(tows_path) |>
  dplyr::select("visit_id", "survey_date", "manta_evidence_class") |>
  dplyr::inner_join(tow_geom, by = "visit_id") |>
  dplyr::filter(is.finite(.data$sx), .data$survey_date > evidence_end - 365 * 5, .data$survey_date <= evidence_end)
strong_classes <- c("direct_cots", "multiple_counted_scars", "legacy_common_scars")
tow_levels <- c("Strong (COTS or 2+ scars)", "Weak (single scar)", "Nothing seen")
tows$evidence <- factor(ifelse(tows$manta_evidence_class %in% strong_classes, tow_levels[1],
                               ifelse(tows$manta_evidence_class == "weak_single_or_present_scar", tow_levels[2], tow_levels[3])),
                        tow_levels)
tows <- tows[order(as.integer(tows$evidence), decreasing = TRUE), ]   # strong drawn on top

tile_dir <- file.path(cfg$dirs$cache, "tiles")
dir.create(tile_dir, recursive = TRUE, showWarnings = FALSE)

# --- procedure text, keyed to the numbered callouts ---------------------------------
steps <- c(
  "1  Manta sweep first, as now. Tow the reef before diving.",
  "2  Strong tow evidence or an open site: dive as now, whatever the class.",
  "3  Single scar near an A-C site (red, orange, yellow): dive as now.\n    The proposed rule keeps these (and D sites too).",
  "4  TRIAL - single scar near a D-E site (pale yellow, grey): please\n    dive it. The proposed rule would skip these. Take the next one\n    in tow order, about 2 a day; log as a trial dive.",
  "5  TRIAL - about 1 extra tow per 10 in the purple exploration zones,\n    darkest first, spread across patches. Record nil results too.",
  "Later visits only (not this trip): the proposed rule tows just the\ndashed A-C zone, plus open sites and sites near earlier strong tows."
)
# Steps sit below the map in two columns: current practice left, trial asks right.
steps_panel <- function() {
  x <- c(0, 0, 0, 0.52, 0.52, 0.52)
  y <- c(0.80, 0.64, 0.48, 0.80, 0.50, 0.26)
  ggplot() +
    annotate("text", x = 0, y = 1.02, label = "Procedure on each reef", hjust = 0, vjust = 1,
             fontface = "bold", size = 4, family = report_font) +
    annotate("text", x = x, y = y, label = steps, hjust = 0, vjust = 1, size = 3.2, lineheight = 0.95,
             family = report_font, colour = c(rep(ink$primary, 3), "#b2182b", "#5b47c4", ink$secondary),
             fontface = c(rep("plain", 3), "bold", "bold", "italic")) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
    theme_void()
}

# Tow and zone keys on a sea-coloured background so white lines show.
dark_key <- theme(legend.key = element_rect(fill = "#24384d", colour = NA))

# A point inside the largest piece of a set of polygons.
largest_piece_point <- function(g) {
  parts <- sf::st_cast(sf::st_union(g), "POLYGON")
  sf::st_point_on_surface(parts[which.max(sf::st_area(parts))])
}

reef_map <- function(label) {
  polygon <- features[features$LABEL_ID == label & features$FEAT_NAME == "Reef", ]
  in_reef <- function(x) grepl(paste0("(", label, ")"), x, fixed = TRUE)
  sites_r <- cull_sites[in_reef(cull_sites$reef_name), ]
  frame <- sf::st_bbox(sf::st_buffer(sf::st_union(rbind(sf::st_sf(geometry = sf::st_geometry(polygon)),
                                                        sf::st_sf(geometry = sf::st_geometry(sites_r)))), 300))
  span <- max(frame[3] - frame[1], frame[4] - frame[2])
  imagery <- maptiles::get_tiles(sf::st_as_sfc(frame), provider = "Esri.WorldImagery", zoom = if (span < 4000) 16 else 14,
                                 crop = TRUE, project = TRUE, cachedir = tile_dir)
  explore_r <- explore[in_reef(explore$reef_name), ]
  zone_c <- sf::st_sf(geometry = sf::st_union(sf::st_buffer(sites_r[sites_r$class %in% c("A", "B", "C"), ], 100)))
  tows_r <- tows[tows$sx > frame[1] & tows$sx < frame[3] & tows$sy > frame[2] & tows$sy < frame[4], ]

  # Callouts: 1 reef edge (north-east), 2-3 best-ranked site, 4 a D-E site,
  # 5 the largest piece of the best exploration band present.
  # Callout 1 sits on the north-easternmost recent tow (the reef edge if none).
  if (nrow(tows_r)) {
    mid <- cbind((tows_r$sx + tows_r$ex) / 2, (tows_r$sy + tows_r$ey) / 2)
    p1 <- mid[which.max(mid[, 1] + mid[, 2]), ]
  } else {
    edge <- sf::st_coordinates(sf::st_cast(sf::st_boundary(sf::st_union(polygon)), "POINT"))
    p1 <- edge[which.max(edge[, 1] + edge[, 2]), 1:2]
  }
  best <- sites_r[which.min(sites_r$rank_on_reef), ]
  low <- sites_r[sites_r$class %in% c("D", "E"), ]
  low_pt <- largest_piece_point(sf::st_buffer(low, 150))
  low_site <- low[which.min(sf::st_distance(low, low_pt)), ]
  top_band <- if (nrow(explore_r)) explore_r[explore_r$habitat_floor == max(explore_r$habitat_floor), ] else explore_r
  callouts <- data.frame(n = c("1", "2-3", "4", "5"), rbind(
    p1, sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(best))),
    sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(low_site))),
    if (nrow(top_band)) sf::st_coordinates(largest_piece_point(top_band)) else c(NA, NA)))
  names(callouts)[2:3] <- c("x", "y")
  callouts <- callouts[is.finite(callouts$x), ]
  callouts$fill <- c("white", "white", "#fde0dd", "#e3ddfb")[seq_len(nrow(callouts))]

  counts <- table(factor(sites_r$class, names(priority_cols)))
  name <- sub(" \\(.*", "", polygon$GBR_NAME[1])
  ggplot() +
    tidyterra::geom_spatraster_rgb(data = imagery, maxcell = 3e6) +
    geom_sf(data = polygon, fill = NA, colour = "white", linewidth = 0.3) +
    geom_sf(data = explore_r[order(explore_r$habitat_floor), ], aes(alpha = zone), fill = zone_fill, colour = NA) +
    geom_sf(data = sites_r, aes(fill = class), colour = NA, alpha = 0.85, show.legend = FALSE) +
    # Off-frame tiles of every class so the legend shows all five on every reef.
    geom_tile(data = data.frame(class = names(priority_cols), x = frame[[1]] - 1e5, y = frame[[2]] - 1e5),
              aes(x, y, fill = class), alpha = 0.85) +
    geom_segment(data = tows_r, aes(x = sx, y = sy, xend = ex, yend = ey, colour = evidence, linewidth = evidence)) +
    geom_sf(data = zone_c, aes(linetype = "A-C follow-up tow zone (later visits)"), fill = NA, colour = "white", linewidth = 0.6) +
    geom_point(data = callouts, aes(x, y), shape = 21, size = 6.8, fill = callouts$fill, colour = "black", stroke = 0.5) +
    geom_text(data = callouts, aes(x, y, label = n), size = ifelse(nchar(callouts$n) > 1, 2.2, 3), fontface = "bold",
              family = report_font) +
    annotate("text", x = frame[3], y = frame[2], label = "Imagery: Esri World Imagery", hjust = 1.03, vjust = -0.6,
             size = 2.1, colour = "white", family = report_font) +
    scale_fill_manual(values = priority_cols, limits = names(priority_cols), name = "Site class (KMZ colours)",
                      na.translate = FALSE, drop = FALSE) +
    scale_colour_manual(values = stats::setNames(c("#2ee6ff", "#ffffff", "#9ec5f4"), tow_levels), limits = tow_levels,
                        name = sprintf("Manta tows %s-%s", format(evidence_end - 365 * 5, "%Y"), format(evidence_end, "%Y")),
                        drop = FALSE) +
    scale_linewidth_manual(values = stats::setNames(c(1, 0.7, 0.25), tow_levels), guide = "none") +
    scale_linetype_manual(values = c(`A-C follow-up tow zone (later visits)` = "22"), name = NULL) +
    scale_alpha_manual(values = stats::setNames(rep(zone_alpha, length(zone_levels)), zone_levels),
                       name = "Exploration zones (habitat band)", drop = FALSE) +
    coord_sf(crs = map_crs, xlim = frame[c(1, 3)], ylim = frame[c(2, 4)], expand = FALSE, datum = NA) +
    labs(title = sprintf("%s (%s): %d designated sites", name, label, nrow(sites_r)),
         subtitle = paste0(paste(sprintf("%s %d", names(counts), as.integer(counts)), collapse = "   "),
                           "      (classes from data to ", format(evidence_end, "%d %b %Y"), ")")) +
    theme_map(10) +
    guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = 0.9, fill = unname(priority_cols))),
           colour = guide_legend(order = 2, nrow = 1, override.aes = list(linewidth = c(1, 0.8, 0.5)), theme = dark_key),
           linetype = guide_legend(order = 3, override.aes = list(colour = "white"), theme = dark_key),
           alpha = guide_legend(order = 4, nrow = 1, override.aes = list(
             fill = zone_fill, alpha = 1 - (1 - zone_alpha)^seq_along(zone_levels))))
}

for (slug in names(reefs)) {
  map <- reef_map(reefs[[slug]])
  bb <- map$coordinates$limits
  aspect <- diff(bb$y) / diff(bb$x)
  fig <- (map / steps_panel()) + plot_layout(heights = grid::unit(c(1, 2), c("null", "in"))) &
    theme(legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 8),
          legend.title = element_text(size = 8.5), legend.spacing.y = grid::unit(0.05, "cm"),
          legend.margin = margin(0, 0, 0, 0))
  width <- 9
  path <- file.path(cfg$dirs$figures, sprintf("field_trial_brief_%s%s.png", slug, out_tag))
  ggsave(path, fig, width = width, height = width * aspect + 4.4, dpi = 200, device = ragg::agg_png, bg = "white")
  log_message("Wrote ", path)
}
