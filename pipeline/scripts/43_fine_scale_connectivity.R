# Question: what does the 2022-23 fine-scale larval connectivity matrix
# (O. Stewart, QUT, 21 December 2026; 2,895 sub-reef sites, Lizard Island to
# Cape Bedford) say about larval supply and retention, once the three caveats
# agreed with the modellers are handled?
#   1. Particles leave the model domain: sites near its north and south limits
#      have truncated out- and in-strength (an artefact of the domain).
#   2. Supply metrics mean little unless weighted by source population.
#   3. Clusters are a visual, not a management unit.
# And: does site-level larval supply rank where COTS were found within reefs?
#
# Method:
#   - Matrix /100 (the file is in percent; confirmed 21 Dec). Production per
#     site w = site area x the reef's 2022-23 outbreak probability (GBR-wide
#     hybrid model, Stewart et al. 2026; no population estimates exist).
#     Sensitivity: manta COTS per tow on the 2022-23 spawners (tows 1 June
#     2022 - 31 May 2023), calibrated to the hindcast for untowed reefs.
#     Constant density (w = area) is kept alongside.
#   - Edge truncation: the along-shelf kernel observed by sites for which a
#     displacement lies inside the domain gives each site's expected share of
#     settlement (out) or supply (in) beyond the domain limits.
#   - Site metrics: local retention P_ii; off-reef out-strength; off-reef
#     supply per unit area; reef self-retention, self-recruitment.
#   - Within-reef concentration of off-reef supply (share received by the top
#     20 % of reef area), against a distance-only control (isotropic kernel
#     fitted to this matrix, same source totals).
#   - Communities (constant-density connection intensity), on the 2,895
#     sites (primary; no reef forced whole) and on reefs (comparison):
#     resolution scan of Louvain modularity (clusters, stability, coherence
#     vs distance); groups at gamma 1 plus consensus cores at the gammas where
#     partitions lose stability; Infomap test and Jacobi et al. (2012) split
#     at reef level. Scored by
#     coherence (raw, edge-adjusted, distance control), self-recruitment,
#     stability under lognormal link noise (CV 1, 200 runs), node roles.
#   - COTS link: dives 2024-26 matched to the nearest sub-reef site on the same
#     reef; within reef-year AUC for CPUE >= 0.02 and > 0.04, against habitat
#     (out-of-fold, site held out within reef) and the distance control,
#     paired cluster bootstrap over reef-years, on dives with all scores.
#
# Validation: one season, one hydrodynamic and biological configuration; all
# network metrics are descriptive. The COTS link is held-out in the sense
# that the matrix used no COTS data, but dives record where crews chose to
# dive, and the reef densities that weight sources come from the same
# program's tows (2022-23, before the test dives).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
source(file.path(cfg$final_dir, "R", "connectivity.R"))
source(file.path(cfg$final_dir, "R", "season_update.R"))
suppressPackageStartupMessages({library(sf); library(dplyr); library(tidyr); library(igraph); library(patchwork)})
sf_use_s2(FALSE)
cc <- cfg$connectivity
set.seed(43)

# ---- 1. Inputs -------------------------------------------------------------
mat_path <- checked_input(cfg, "connectivity_matrix")
checked_input(cfg, "connectivity_subreefs_zip")
p_cache <- file.path(cfg$dirs$cache, paste0("connectivity_matrix_", substr(cfg$inputs$connectivity_matrix$sha256, 1, 8), ".rds"))
if (!file.exists(p_cache)) {
  saveRDS(unname(as.matrix(data.table::fread(mat_path, header = FALSE))) * cc$matrix_scale, p_cache)
}
P <- readRDS(p_cache)
shp_dir <- file.path(cfg$unpack$connectivity_subreefs_zip, "farNorthGbrSubreefsV2")
utm <- st_read(file.path(shp_dir, "farNorthGbrSubreefsV2Utm.shp"), quiet = TRUE)
ll <- st_read(file.path(shp_dir, "farNorthGbrSubreefsV2LL.shp"), quiet = TRUE)
stopifnot(nrow(P) == ncol(P), nrow(P) == nrow(utm), identical(utm$indexV2, seq_len(nrow(utm))),
          identical(ll$indexV2, utm$indexV2), all(P >= 0), max(rowSums(P)) < 1)
st_crs(utm) <- 32755
zones <- read.csv(checked_input(cfg, "larval_report_zones"))
sites <- utm |> st_drop_geometry() |>
  transmute(indexV2, site_id, reef = GBRMPA_ID, area_m2 = area, x = xCentroid, y = yCentroid,
            lon = ll$xCentroid, lat = ll$yCentroid) |>
  left_join(zones |> select(reef = GBRMPA_ID, reef_name = name, zone, dist_coast_km), by = "reef")
stopifnot(!anyNA(sites$zone))
n <- nrow(sites)
same_reef <- outer(sites$reef, sites$reef, "==")
external <- !same_reef
d_km <- sqrt(outer(sites$x, sites$x, "-")^2 + outer(sites$y, sites$y, "-")^2) / 1000
a <- sites$area_m2
sites$stratum <- ifelse(sites$zone %in% c("Ribbon Reefs", "Outer barrier N of Lizard"), "outer", "shelf")

# ---- 2. Matrix checks ------------------------------------------------------
w_flux <- P / sum(P)
o <- order(d_km)
cum <- cumsum(w_flux[o])
dq <- vapply(c(0.5, 0.75, 0.9, 0.95), function(q) d_km[o][which(cum >= q)[1]], numeric(1))
dy <- outer(sites$y, sites$y, function(a, b) b - a) / 1000
dx <- outer(sites$x, sites$x, function(a, b) b - a) / 1000
qc <- tibble::tibble(
  n_sites = n, n_reefs = n_distinct(sites$reef),
  lat_min = min(sites$lat), lat_max = max(sites$lat), domain_length_km = diff(range(sites$y)) / 1000,
  settle_success_median = median(rowSums(P)), settle_success_min = min(rowSums(P)), settle_success_max = max(rowSums(P)),
  share_same_site = sum(diag(P)) / sum(P), share_same_reef = sum(P[same_reef]) / sum(P),
  links_nonzero = mean(P > 0),
  dispersal_km_p50 = dq[1], dispersal_km_p75 = dq[2], dispersal_km_p90 = dq[3], dispersal_km_p95 = dq[4],
  mean_displacement_north_km = sum(w_flux * dy), mean_displacement_east_km = sum(w_flux * dx))
write_table(qc, cfg, "connectivity_matrix_checks.csv")
log_message(sprintf("Settlement success per larva: median %.3f (%.3f-%.3f); same reef %.1f %%; 95 %% within %.0f km; mean drift %.1f km north",
                    qc$settle_success_median, qc$settle_success_min, qc$settle_success_max, 100 * qc$share_same_reef,
                    qc$dispersal_km_p95, qc$mean_displacement_north_km))

# ---- 3. Source populations (caveat 2) --------------------------------------
# Primary (Owen's approach): production = site area x the reef's 2022-23
# outbreak probability from the GBR-wide hybrid model (Stewart et al. 2026);
# there are no population estimates. Sensitivity: manta COTS per tow on the
# 2022-23 spawners, calibrated to the hindcast for untowed reefs.
manta_cache <- file.path(cfg$dirs$cache, paste0("connectivity_manta_", substr(cfg$inputs$season_workbook$sha256, 1, 8), ".rds"))
if (!file.exists(manta_cache)) saveRDS(season_manta_raw(checked_input(cfg, "season_workbook")), manta_cache)
manta <- readRDS(manta_cache) |> mutate(reef = reef_id_from_name(reef_name)) |> filter(reef %in% sites$reef)
spawn_tows <- manta |> filter(survey_date >= cc$spawn_window[1], survey_date <= cc$spawn_window[2], !is.na(cots_count)) |>
  group_by(reef) |> summarise(tows = n(), cots_per_tow = mean(cots_count), .groups = "drop")
hind <- read.csv(checked_input(cfg, "reef_forecast_hindcast")) |> mutate(reef = reef_id_from_name(reefName)) |>
  filter(reef %in% sites$reef, year %in% 2022:2023) |> group_by(reef) |> summarise(outbreak_prob = mean(outbrProb), .groups = "drop")
reefs <- sites |> group_by(reef, reef_name, zone, stratum) |>
  summarise(sites = n(), lat = weighted.mean(lat, area_m2), lon = weighted.mean(lon, area_m2), area_m2 = sum(area_m2),
            dist_coast_km = first(dist_coast_km), .groups = "drop") |>
  left_join(spawn_tows, by = "reef") |> left_join(hind, by = "reef")
# Calibrate COTS per tow on the hindcast probability over towed reefs
# (quasi-Poisson, weighted by tows), then fill untowed reefs.
fit_dat <- reefs |> filter(!is.na(cots_per_tow), !is.na(outbreak_prob))
pop_fit <- glm(cots_per_tow ~ qlogis(outbreak_prob), family = quasipoisson(), weights = tows, data = fit_dat)
fill <- predict(pop_fit, newdata = reefs |> mutate(outbreak_prob = coalesce(outbreak_prob, median(outbreak_prob, na.rm = TRUE))),
                type = "response")
# Towed reefs: shrink the tow mean toward the calibrated prediction with a
# prior worth cc$prior_tows tows, so a few zero tows do not mean no adults.
reefs <- reefs |> mutate(density_source = ifelse(is.na(cots_per_tow), "hindcast", "manta 2022-23"),
                         density = ifelse(is.na(cots_per_tow), fill,
                                          (cots_per_tow * tows + cc$prior_tows * fill) / (tows + cc$prior_tows)))
pop_check <- tibble::tibble(
  n_reefs = nrow(reefs), n_reefs_towed = sum(!is.na(reefs$cots_per_tow)), tows = sum(reefs$tows, na.rm = TRUE),
  area_share_towed = sum(reefs$area_m2[!is.na(reefs$cots_per_tow)]) / sum(reefs$area_m2),
  slope_logit = unname(coef(pop_fit)[2]), slope_p = summary(pop_fit)$coefficients[2, 4],
  spearman_towed = cor(fit_dat$cots_per_tow, fit_dat$outbreak_prob, method = "spearman"),
  production_share_filled = with(reefs, sum((density * area_m2)[density_source == "hindcast"]) / sum(density * area_m2)))
reefs <- reefs |> mutate(outbreak_filled = is.na(outbreak_prob),
                         outbreak_prob = coalesce(outbreak_prob, median(outbreak_prob, na.rm = TRUE)))
pop_check$reefs_outbreak_filled <- sum(reefs$outbreak_filled)
pop_check$spearman_outbreak_vs_manta_density <- cor(reefs$outbreak_prob, reefs$density, method = "spearman")
write_table(pop_check, cfg, "connectivity_population_weights_check.csv")
sites <- sites |> left_join(reefs |> select(reef, outbreak_prob, density, density_source), by = "reef")
weights <- list(constant = a, population = a * sites$outbreak_prob, manta = a * sites$density)

# ---- 4. Edge truncation (caveat 1) -----------------------------------------
limits <- range(sites$y)
edge_out <- edge_truncation(P, sites$y, limits = limits, stratum = sites$stratum, bin_km = cc$bin_km)
edge_in <- edge_truncation(t(a * P), sites$y, limits = limits, stratum = sites$stratum, bin_km = cc$bin_km)
sites$edge_out_share <- edge_out$share
sites$edge_in_share <- edge_in$share
write_table(bind_rows(edge_out$kernels |> mutate(direction = "out (where larvae settle)"),
                      edge_in$kernels |> mutate(direction = "in (where settlers came from)")), cfg,
            "connectivity_edge_kernels.csv")

# ---- 5. Distance-only control ----------------------------------------------
dn <- distance_null(P, d_km, a, external)
N <- dn$matrix
write_table(dn$kernel, cfg, "connectivity_distance_kernel.csv")

# ---- 6. Site metrics -------------------------------------------------------
supply <- function(M, w, mask) colSums((w * M) * mask) / a      # settlers per m2 per unit production
sites <- sites |> mutate(
  settle_success = rowSums(P),
  local_retention = diag(P),
  own_reef_out = rowSums(P * same_reef),
  off_reef_out = rowSums(P * external),
  off_reef_out_adj = off_reef_out + settle_success * edge_out_share / (1 - edge_out_share),
  supply_off_const = supply(P, weights$constant, external),
  supply_off_pop = supply(P, weights$population, external),
  supply_own_pop = supply(P, weights$population, same_reef),
  supply_off_pop_adj = supply_off_pop / (1 - edge_in_share),
  supply_off_pop_null = supply(N, weights$population, external),
  export_off_pop = weights$population * off_reef_out_adj) |>
  group_by(reef) |>
  mutate(across(c(supply_off_const, supply_off_pop, supply_off_pop_null, local_retention, off_reef_out),
                ~ percent_rank(.x), .names = "{.col}_reef_pct")) |>
  ungroup()

# ---- 7. Reef metrics -------------------------------------------------------
F_const <- group_sum(weights$constant * P, sites$reef)
F_pop <- group_sum(weights$population * P, sites$reef)
F_manta <- group_sum(weights$manta * P, sites$reef)
prod_const <- tapply(weights$constant, sites$reef, sum)[rownames(F_const)]
prod_pop <- tapply(weights$population, sites$reef, sum)[rownames(F_pop)]
area_r <- tapply(a, sites$reef, sum)[rownames(F_const)]
edge_r <- sites |> group_by(reef) |>
  summarise(edge_out_share = weighted.mean(edge_out_share, area_m2), edge_in_share = weighted.mean(edge_in_share, area_m2))
reef_metrics <- tibble::tibble(
  reef = rownames(F_const),
  self_retention = diag(F_const) / prod_const,
  self_recruitment_const = diag(F_const) / colSums(F_const),
  self_recruitment_pop = diag(F_pop) / colSums(F_pop),
  supply_off_const = (colSums(F_const) - diag(F_const)) / area_r,
  supply_off_pop = (colSums(F_pop) - diag(F_pop)) / area_r,
  supply_off_manta = (colSums(F_manta) - diag(F_manta)) / area_r,
  off_reef_out = (rowSums(F_const) - diag(F_const)) / prod_const,
  export_off_pop = rowSums(F_pop) - diag(F_pop)) |>
  left_join(reefs, by = "reef") |> left_join(edge_r, by = "reef") |>
  mutate(supply_off_pop_adj = supply_off_pop / (1 - edge_in_share),
         off_reef_out_adj = off_reef_out + (rowSums(F_const) / prod_const) * edge_out_share / (1 - edge_out_share),
         export_off_pop_adj = outbreak_prob * area_m2 * off_reef_out_adj,
         export_off_manta_adj = density * area_m2 * off_reef_out_adj)
# Self-retention rises with reef size; the residual on log area says which
# reefs retain more than their size predicts.
# Reefs with no self-retention (single tiny sites) are left out of the fit.
sr_ok <- reef_metrics$self_retention > 0
sr_fit <- lm(qlogis(self_retention) ~ log(area_m2), data = reef_metrics[sr_ok, ])
reef_metrics$self_retention_size_resid <- NA_real_
reef_metrics$self_retention_size_resid[sr_ok] <- resid(sr_fit)
reef_metrics <- reef_metrics |>
  mutate(edge_affected = edge_in_share > 0.25 | edge_out_share > 0.25,
         rank_supply_const = rank(-supply_off_const), rank_supply_pop = rank(-supply_off_pop),
         rank_supply_pop_adj = rank(-supply_off_pop_adj), rank_export_pop_adj = rank(-export_off_pop_adj),
         rank_self_retention = rank(-self_retention), rank_self_retention_resid = rank(-self_retention_size_resid, na.last = "keep"))
write_table(reef_metrics |> arrange(desc(supply_off_pop_adj)), cfg, "connectivity_reef_metrics.csv")
write_table(sites, cfg, "connectivity_site_metrics.csv")

# How much do the caveats change the picture? Rank agreement between versions.
sens <- tibble::tibble(
  comparison = c("reef off-reef supply: constant vs population-weighted",
                 "reef off-reef supply: outbreak-prediction vs manta-density weights",
                 "reef export (edge-adjusted): outbreak-prediction vs manta-density weights",
                 "reef off-reef supply: population-weighted, raw vs edge-adjusted",
                 "reef export: per larva vs population-weighted (edge-adjusted)",
                 "reef self-retention vs reef area",
                 "site off-reef supply within reefs: hydrodynamic vs distance control (median reef rho)",
                 "site off-reef supply within reefs: constant vs population-weighted (median reef rho)",
                 "site off-reef supply vs site area (all sites)"),
  spearman = c(
    with(reef_metrics, cor(supply_off_const, supply_off_pop, method = "spearman")),
    with(reef_metrics, cor(supply_off_pop, supply_off_manta, method = "spearman")),
    with(reef_metrics, cor(export_off_pop_adj, export_off_manta_adj, method = "spearman")),
    with(reef_metrics, cor(supply_off_pop, supply_off_pop_adj, method = "spearman")),
    with(reef_metrics, cor(off_reef_out, export_off_pop_adj, method = "spearman")),
    with(reef_metrics, cor(self_retention, area_m2, method = "spearman")),
    sites |> group_by(reef) |> filter(n() >= cc$min_reef_sites) |>
      summarise(r = cor(supply_off_pop, supply_off_pop_null, method = "spearman")) |> pull(r) |> median(na.rm = TRUE),
    sites |> group_by(reef) |> filter(n() >= cc$min_reef_sites) |>
      summarise(r = cor(supply_off_const, supply_off_pop, method = "spearman")) |> pull(r) |> median(na.rm = TRUE),
    with(sites, cor(supply_off_pop, area_m2, method = "spearman"))))
write_table(sens, cfg, "connectivity_caveat_sensitivity.csv")

# ---- 8. Within-reef concentration of off-reef supply ------------------------
conc <- sites |> group_by(reef, reef_name, zone) |> filter(n() >= cc$min_reef_sites) |>
  group_modify(function(d, k) {
    h <- area_concentration(d$supply_off_pop * d$area_m2, d$area_m2)
    nl <- area_concentration(d$supply_off_pop_null * d$area_m2, d$area_m2)
    tibble::tibble(sites = nrow(d), top20_share_hydro = h[["top_share"]], gini_hydro = h[["gini"]],
                   top20_share_distance = nl[["top_share"]], gini_distance = nl[["gini"]],
                   rho_hydro_distance = cor(d$supply_off_pop, d$supply_off_pop_null, method = "spearman"))
  }) |> ungroup()
write_table(conc |> arrange(desc(top20_share_hydro)), cfg, "connectivity_within_reef_concentration.csv")
conc_summary <- conc |> summarise(reefs = n(), top20_share_hydro_median = median(top20_share_hydro),
                                  top20_share_distance_median = median(top20_share_distance),
                                  reefs_hydro_more_concentrated = mean(top20_share_hydro > top20_share_distance),
                                  rho_hydro_distance_median = median(rho_hydro_distance, na.rm = TRUE))
write_table(conc_summary, cfg, "connectivity_within_reef_concentration_summary.csv")

# ---- 9. Communities (caveat 3: a visual, with stability) -------------------
# Methods follow the marine connectivity literature (README, 22 Dec):
#   - Infomap on the directed flux: provinces exist only if flow stays in them
#     (Rossi et al. 2014; Ser-Giacomi et al. 2015). The test.
#   - Louvain modularity on symmetrised flux with a resolution parameter
#     (Thomas et al. 2014), scanned over gamma: number of clusters, stability
#     under link noise and coherence against the distance control show which
#     scales the matrix supports (stable plateaus), rather than imposing one.
#   - Two-level result: the gamma = 1 groups, plus consensus cores
#     (Lancichinetti & Fortunato 2012) over the gammas where full partitions
#     lose stability (cc$core_gammas, co-assignment averaged over them): reefs
#     that the perturbed runs keep putting together (mean co-assignment >=
#     cc$core_co, >= cc$min_core_reefs reefs). Reefs outside a core have no
#     consistent finer group. Visuals.
#   - Jacobi et al. (2012) split of the directed settlement matrix, which
#     minimises leakage between groups (ConnMatTools). Directed alternative.
# Every partition is scored the same way: coherence (share of a cluster's
# settling larvae that settle inside it; Rossi's coherence ratio on
# settlement), coherence with the edge-truncated settlement added to the
# denominator, the same partition's coherence under the distance-only control,
# self-recruitment, stability under link noise, and node roles (participation
# coefficient and within-cluster strength z; Guimera & Amaral 2005).
no_loops <- function(Fr) { diag(Fr) <- 0; Fr }
infomap_modules <- function(Fr) {
  g <- graph_from_adjacency_matrix(no_loops(Fr), mode = "directed", weighted = TRUE)
  length(unique(membership(cluster_infomap(g, e.weights = E(g)$weight, nb.trials = 10))))
}
# Modularity runs on connection intensity, I[R, S] = F[R, S] / (area_R x
# area_S): settlers per m2 of destination per larva released at constant
# density. Raw flux scales with both reefs' areas, so large reefs dominate
# and small ones split off; normalising by source only (shares) groups reefs
# by the large sink they share, giving scattered clusters. The equal-cell flow
# networks of Rossi et al. (2014) avoid both by construction.
shares <- function(Fr) { I <- Fr / outer(area_r[rownames(Fr)], area_r[colnames(Fr)]); I / max(I) }
sym_graph <- function(Fr) {
  Q <- shares(Fr)
  graph_from_adjacency_matrix(no_loops(Q + t(Q)), mode = "undirected", weighted = TRUE)
}
reef_xy <- sites |> group_by(reef) |> summarise(x = weighted.mean(x, area_m2), y = weighted.mean(y, area_m2), .groups = "drop")
reef_xy <- reef_xy[match(rownames(F_const), reef_xy$reef), ]
D_r <- as.matrix(dist(reef_xy[, c("x", "y")])) / 1000
dimnames(D_r) <- list(rownames(F_const), rownames(F_const))
louvain_partition <- function(Fr, resolution = 1, tries = 20) {
  g <- sym_graph(Fr)
  best <- NULL
  best_q <- -Inf
  for (k in seq_len(tries)) {
    cl <- cluster_louvain(g, weights = E(g)$weight, resolution = resolution)
    q <- modularity(g, membership(cl), weights = E(g)$weight, resolution = resolution)
    if (q > best_q) { best <- cl; best_q <- q }
  }
  stats::setNames(as.integer(membership(best)), rownames(Fr))
}
modularity_of <- function(Fr, part, resolution = 1) {
  g <- sym_graph(Fr)
  modularity(g, part[rownames(Fr)], weights = E(g)$weight, resolution = resolution)
}
# Number clusters north to south for stable labels.
relabel <- function(part) {
  lat <- tapply(reefs$lat[match(names(part), reefs$reef)], part, mean)
  stats::setNames(match(part, as.integer(names(sort(lat, decreasing = TRUE)))), names(part))
}
ari <- function(a, b) compare(a, b[names(a)], method = "adjusted.rand")
noise_matrix <- function(Fr) {
  matrix(rlnorm(length(Fr), -0.5 * log(1 + cc$perturb_cv^2), sqrt(log(1 + cc$perturb_cv^2))), nrow(Fr))
}
co_assignment <- function(runs) {
  co <- Reduce(`+`, lapply(seq_len(ncol(runs)), function(r) outer(runs[, r], runs[, r], "=="))) / ncol(runs)
  dimnames(co) <- list(rownames(runs), rownames(runs))
  co
}
perturbed_runs <- function(Fr, resolution, n) {
  runs <- vapply(seq_len(n), function(r) louvain_partition(Fr * noise_matrix(Fr), resolution, tries = 3), integer(nrow(Fr)))
  rownames(runs) <- rownames(Fr)
  runs
}
# Consensus cores: cluster the co-assignment matrix (links >= 0.5), then trim
# each consensus group, dropping its least consistent reef until every member
# is grouped with the rest in >= cc$core_co of runs on average.
consensus_cores <- function(co, min_size = cc$min_core_reefs) {
  W <- co * (co >= 0.5)
  diag(W) <- 0
  g <- graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE)
  cons <- membership(cluster_louvain(g, weights = E(g)$weight))
  core <- stats::setNames(rep(NA_integer_, nrow(co)), rownames(co))
  k <- 0L
  for (grp in split(rownames(co), cons)) {
    m <- grp
    while (length(m) > 1) {
      mc <- (rowSums(co[m, m, drop = FALSE]) - 1) / (length(m) - 1)
      if (min(mc) >= cc$core_co) break
      m <- m[-which.min(mc)]
    }
    if (length(m) >= min_size) { k <- k + 1L; core[m] <- k }
  }
  core
}
F_null <- group_sum(weights$constant * N, sites$reef)
trunc_r <- tapply(weights$constant * sites$settle_success * sites$edge_out_share / (1 - sites$edge_out_share),
                  sites$reef, sum)[rownames(F_const)]
cluster_metrics <- function(part, label) {
  lapply(sort(unique(part)), function(k) {
    m <- names(part)[part == k]
    within <- sum(F_const[m, m])
    tibble::tibble(
      partition = label, cluster = k, n_reefs = length(m), area_km2 = sum(area_r[m]) / 1e6,
      coherence = within / sum(F_const[m, ]),
      coherence_edge_adj = within / (sum(F_const[m, ]) + sum(trunc_r[m])),
      coherence_distance = sum(F_null[m, m]) / sum(F_null[m, ]),
      coherence_pop = sum(F_pop[m, m]) / sum(F_pop[m, ]),
      self_recruitment = within / sum(F_const[, m]),
      self_recruitment_pop = sum(F_pop[m, m]) / sum(F_pop[, m]),
      outbreak_prob_mean = mean(reefs$outbreak_prob[match(m, reefs$reef)]),
      lat = mean(reefs$lat[match(m, reefs$reef)]),
      members = paste(head(reefs$reef_name[match(m, reefs$reef)][order(-reefs$lat[match(m, reefs$reef)])], 6), collapse = "; "))
  }) |> bind_rows()
}
node_roles <- function(part) {
  W <- no_loops(F_const)
  S <- W + t(W)                                      # in + out flux, larvae exchanged
  k <- rowSums(S)
  own <- vapply(seq_along(part), function(i) sum(S[i, part == part[i]]), numeric(1))
  share <- vapply(sort(unique(part)), function(c) rowSums(S[, part == c, drop = FALSE]), numeric(length(part))) / k
  tibble::tibble(reef = names(part), participation = 1 - rowSums(share^2), own_strength = own) |>
    mutate(cluster = part) |> group_by(cluster) |>
    mutate(within_z = if (n() > 1 && sd(own_strength) > 0) (own_strength - mean(own_strength)) / sd(own_strength) else 0) |>
    ungroup() |> select(-own_strength, -cluster)
}

# 9a. Infomap: do provinces exist at all?
infomap_hydro <- infomap_modules(F_const)
infomap_null <- infomap_modules(F_null)

# 9b. Resolution scan: which scales does the matrix support?
gammas <- seq(0.5, 3, by = 0.1)
profile <- lapply(gammas, function(g) {
  ph <- louvain_partition(F_const, g)
  pn <- louvain_partition(F_null, g)
  co_h <- cluster_metrics(ph, "x")
  runs <- perturbed_runs(F_const, g, cc$profile_runs)
  tibble::tibble(resolution = g, clusters = length(unique(ph)), singletons = sum(table(ph) == 1),
                 median_reefs = median(table(ph)),
                 stability_ari = median(apply(runs, 2, function(r) compare(ph, r, method = "adjusted.rand"))),
                 modularity = modularity_of(F_const, ph, 1), modularity_distance = modularity_of(F_null, pn, 1),
                 leakage = 1 - weighted.mean(co_h$coherence, co_h$n_reefs),
                 leakage_same_partition_distance = 1 - weighted.mean(co_h$coherence_distance, co_h$n_reefs),
                 clusters_distance = length(unique(pn)), ari_hydro_distance = ari(ph, pn))
}) |> bind_rows()
write_table(profile, cfg, "connectivity_cluster_resolution.csv")

# 9c. Groups (gamma = 1) and consensus cores (co-assignment averaged over
# cc$core_gammas; each gamma alone as sensitivity). Cores numbered north to south.
coarse_part <- relabel(louvain_partition(F_const, 1))
coarse_null <- relabel(louvain_partition(F_null, 1))
runs_coarse <- perturbed_runs(F_const, 1, cc$infomap_runs)
co <- co_assignment(runs_coarse)
core_runs <- lapply(stats::setNames(cc$core_gammas, cc$core_gammas), function(g) co_assignment(perturbed_runs(F_const, g, cc$infomap_runs)))
core_sets <- lapply(core_runs, consensus_cores)
co_core <- Reduce(`+`, core_runs) / length(core_runs)
core_part <- consensus_cores(co_core)
core_part[!is.na(core_part)] <- relabel(core_part[!is.na(core_part)])
co_core_null <- Reduce(`+`, lapply(cc$core_gammas, function(g) co_assignment(perturbed_runs(F_null, g, cc$infomap_runs)))) / length(cc$core_gammas)
core_null <- consensus_cores(co_core_null)
own_co <- function(part, co) vapply(names(part), function(r) {
  m <- setdiff(names(part)[!is.na(part) & part == part[[r]]], r)
  if (!is.na(part[[r]]) && length(m)) mean(co[r, m]) else NA_real_
}, numeric(1))

# 9d. Jacobi et al. (2012): ConnMatTools orients C[i, j] as dispersal j -> i.
invisible(utils::capture.output(
  jac <- ConnMatTools::optimalSplitConnMat(t(F_const), normalize.cols = TRUE, make.symmetric = "mean",
                                           cycles = 2, steps = 20)))
jac_n <- as.integer(names(jac$best.splits))
jac_pick <- jac$best.splits[[which(jac_n == min(jac_n[jac_n > 1]))]]$index   # coarsest split
jac_part <- relabel(stats::setNames(jac$subpops[, jac_pick], rownames(F_const)))
jac_profile <- tibble::tibble(clusters = jac_n, leakage = vapply(jac$best.splits, function(b) jac$qualities[b$index], numeric(1)))
write_table(jac_profile, cfg, "connectivity_cluster_jacobi_profile.csv")

core_only <- function(part) part[!is.na(part)]
partitions <- list(group = coarse_part, core = core_only(core_part), jacobi = jac_part)
cm <- bind_rows(lapply(names(partitions), function(p) cluster_metrics(partitions[[p]], p)))
stab <- list(group = own_co(coarse_part, co), core = own_co(core_only(core_part), co_core))
cm <- cm |> left_join(bind_rows(lapply(names(stab), function(p) {
  tibble::tibble(partition = p, cluster = partitions[[p]][names(stab[[p]])], co = stab[[p]]) |>
    group_by(partition, cluster) |> summarise(co_assignment = mean(co, na.rm = TRUE), .groups = "drop")
})), by = c("partition", "cluster")) |>
  mutate(span_km = vapply(seq_len(n()), function(i) {
    m <- names(partitions[[partition[i]]])[partitions[[partition[i]]] == cluster[i]]
    if (length(m) > 1) max(D_r[m, m]) else 0
  }, numeric(1)),
  group = vapply(seq_len(n()), function(i) {
    m <- names(partitions[[partition[i]]])[partitions[[partition[i]]] == cluster[i]]
    paste(sort(unique(coarse_part[m])), collapse = "+")
  }, character(1)))
write_table(cm, cfg, "connectivity_cluster_metrics.csv")

core_sens <- bind_rows(lapply(names(core_sets), function(g) {
  cs <- core_only(core_sets[[g]])
  if (!length(cs)) return(NULL)
  cluster_metrics(cs, paste0("core, gamma ", g)) |>
    left_join(tibble::tibble(cluster = cs, co = own_co(cs, core_runs[[g]])[names(cs)]) |>
                group_by(cluster) |> summarise(co_assignment = mean(co), .groups = "drop"), by = "cluster")
}), cluster_metrics(core_only(core_part), "core, averaged") |> mutate(co_assignment = cm$co_assignment[cm$partition == "core"]),
cluster_metrics(core_only(core_null), "distance-only cores, averaged") |>
  mutate(coherence = coherence_distance))
write_table(core_sens, cfg, "connectivity_cluster_cores_sensitivity.csv")

comm <- tibble::tibble(reef = names(coarse_part), group = coarse_part, core = core_part[names(coarse_part)],
                       cluster_jacobi = jac_part[names(coarse_part)], group_distance = coarse_null[names(coarse_part)],
                       co_assignment_group = stab$group[names(coarse_part)],
                       co_assignment_core = own_co(core_part, co_core)[names(coarse_part)],
                       best_partner_co_core = apply(co_core - diag(nrow(co_core)), 1, max)[names(coarse_part)]) |>
  left_join(node_roles(coarse_part), by = "reef") |>
  left_join(reefs |> select(reef, reef_name, zone, lat, lon, outbreak_prob), by = "reef")
write_table(comm, cfg, "connectivity_communities.csv")

# Flux between units (groups, cores, other reefs): share of each source's settlement.
unit <- ifelse(is.na(core_part), paste0("G", coarse_part, " other"), paste0("C", core_part))[match(rownames(F_const), names(core_part))]
flux_units <- group_sum(F_const, unit)
flux_units <- flux_units / rowSums(flux_units)
write_table(as.data.frame(as.table(flux_units)) |> setNames(c("from_unit", "to_unit", "share")), cfg,
            "connectivity_cluster_flux.csv")

comm_check <- tibble::tibble(
  partition = c("groups (Louvain, gamma 1)", sprintf("consensus cores (gamma %s)", paste(cc$core_gammas, collapse = ", ")),
                "Jacobi et al. 2012 (coarsest split)"),
  clusters = c(length(unique(coarse_part)), length(unique(core_only(core_part))), length(unique(jac_part))),
  reefs_assigned = c(length(coarse_part), sum(!is.na(core_part)), length(jac_part)),
  median_reefs = c(median(table(coarse_part)), median(table(core_only(core_part))), median(table(jac_part))),
  infomap_modules_hydro = infomap_hydro, infomap_modules_distance = infomap_null,
  modularity = c(modularity_of(F_const, coarse_part, 1), NA, modularity_of(F_const, jac_part, 1)),
  modularity_distance = c(modularity_of(F_null, coarse_null, 1), NA, NA),
  coherence = vapply(names(partitions), function(p) with(cm[cm$partition == p, ], weighted.mean(coherence, n_reefs)), 1),
  coherence_edge_adj = vapply(names(partitions), function(p) with(cm[cm$partition == p, ], weighted.mean(coherence_edge_adj, n_reefs)), 1),
  coherence_same_partition_distance = vapply(names(partitions), function(p) with(cm[cm$partition == p, ], weighted.mean(coherence_distance, n_reefs)), 1),
  ari_with_distance_partition = c(ari(coarse_part, coarse_null), NA, NA),
  ari_perturbed_median = c(median(apply(runs_coarse, 2, function(r) compare(coarse_part, r, method = "adjusted.rand"))), NA, NA),
  distance_only_cores = c(NA, length(unique(core_only(core_null))), NA),
  distance_only_core_reefs = c(NA, sum(!is.na(core_null)), NA))
write_table(comm_check, cfg, "connectivity_community_check.csv")

# 9e. Site level (primary). The same method on the 2,895 sites, so no reef is
# forced to stay whole: intensity P[i, j] / area_j, symmetrised; groups at
# gamma = 1; resolution scan; consensus cores over cc$site_core_gammas
# (where site-level partitions lose stability). Sparsifying the graph changed
# the partitions (ARI 0.4-0.5 against the full graph), so the full graph is
# used and results are cached (about 40 min to compute).
site_ids <- as.character(sites$indexV2)
site_W <- function(Pm) {
  W <- sweep(Pm, 2, sites$area_m2, "/")
  W <- W + t(W)
  diag(W) <- 0
  dimnames(W) <- list(site_ids, site_ids)
  W / max(W)
}
louvain_W <- function(W, resolution, tries) {
  g <- graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE)
  best <- NULL
  best_q <- -Inf
  for (k in seq_len(tries)) {
    cl <- cluster_louvain(g, weights = E(g)$weight, resolution = resolution)
    q <- modularity(g, membership(cl), weights = E(g)$weight, resolution = resolution)
    if (q > best_q) { best <- cl; best_q <- q }
  }
  stats::setNames(as.integer(membership(best)), rownames(W))
}
site_runs <- function(Pm, resolution, n) {
  runs <- vapply(seq_len(n), function(r) louvain_W(site_W(Pm * noise_matrix(Pm)), resolution, 1), integer(nrow(Pm)))
  rownames(runs) <- site_ids
  runs
}
relabel_sites <- function(part) {
  ok <- !is.na(part)
  lat <- tapply(sites$lat[ok], part[ok], mean)
  part[ok] <- match(part[ok], as.integer(names(sort(lat, decreasing = TRUE))))
  part
}
F_s <- sweep(P, 1, sites$area_m2, "*")
F_sn <- sweep(N, 1, sites$area_m2, "*")
group_flux <- function(Fm, part) {
  G <- Matrix::sparseMatrix(i = seq_along(part), j = as.integer(factor(part)), x = 1)
  as.matrix(Matrix::t(G) %*% Fm %*% G)
}
site_coherence <- function(part) {
  fh <- group_flux(F_s, part)
  fn <- group_flux(F_sn, part)
  w <- as.numeric(table(part))
  c(hydro = weighted.mean(diag(fh) / rowSums(fh), w), distance = weighted.mean(diag(fn) / rowSums(fn), w))
}
site_cache <- file.path(cfg$dirs$cache, paste0("connectivity_site_clusters_", substr(cfg$inputs$connectivity_matrix$sha256, 1, 8), ".rds"))
site_params <- cc[c("perturb_cv", "site_runs", "site_profile_runs", "site_scan_gammas", "site_core_gammas", "site_null_runs")]
site_res <- if (file.exists(site_cache)) readRDS(site_cache) else NULL
if (is.null(site_res) || !identical(site_res$params, site_params)) {
  log_message("Site-level clustering (full graph; about 40 min)...")
  W_h <- site_W(P)
  W_n <- site_W(N)
  scan <- lapply(cc$site_scan_gammas, function(g) {
    ph <- louvain_W(W_h, g, 2)
    pn <- louvain_W(W_n, g, 2)
    runs <- site_runs(P, g, cc$site_profile_runs)
    coh <- site_coherence(ph)
    big <- names(which(table(sites$reef) >= 5))
    tibble::tibble(resolution = g, clusters = length(unique(ph)), singletons = sum(table(ph) == 1),
                   clusters_20plus = sum(table(ph) >= 20),
                   stability_ari = median(apply(runs, 2, function(r) compare(ph, r, method = "adjusted.rand"))),
                   coherence = coh[["hydro"]], coherence_same_partition_distance = coh[["distance"]],
                   reefs_split = mean(tapply(ph, sites$reef, function(z) length(unique(z)))[big] > 1),
                   clusters_distance = length(unique(pn)), ari_hydro_distance = compare(ph, pn, method = "adjusted.rand"))
  }) |> bind_rows()
  log_message("  scan done")
  group <- louvain_W(W_h, 1, 5)
  group_null <- louvain_W(W_n, 1, 5)
  runs_group <- site_runs(P, 1, cc$site_runs)
  co_group <- co_assignment(runs_group)
  log_message("  groups done")
  co_core <- Reduce(`+`, lapply(cc$site_core_gammas, function(g) co_assignment(site_runs(P, g, cc$site_runs)))) / length(cc$site_core_gammas)
  co_core_null <- Reduce(`+`, lapply(cc$site_core_gammas, function(g) co_assignment(site_runs(N, g, cc$site_null_runs)))) / length(cc$site_core_gammas)
  site_res <- list(params = site_params, scan = scan, group = group, group_null = group_null,
                   group_ari = apply(runs_group, 2, function(r) compare(group, r, method = "adjusted.rand")),
                   co_group = co_group, co_core = co_core, co_core_null = co_core_null)
  saveRDS(site_res, site_cache)
  log_message("  site-level clustering cached")
}
write_table(site_res$scan, cfg, "connectivity_site_cluster_resolution.csv")
site_group <- relabel_sites(site_res$group)
site_group_null <- relabel_sites(site_res$group_null)
site_core <- consensus_cores(site_res$co_core, cc$min_core_sites)
site_core <- relabel_sites(site_core)
site_core_null <- consensus_cores(site_res$co_core_null, cc$min_core_sites)

trunc_s <- weights$constant * sites$settle_success * sites$edge_out_share / (1 - sites$edge_out_share)
site_unit_metrics <- function(part, label, co) {
  lapply(sort(unique(part[!is.na(part)])), function(k) {
    m <- which(!is.na(part) & part == k)
    within <- sum(F_s[m, m])
    rc <- sort(table(sites$reef_name[m]), decreasing = TRUE)
    xy <- cbind(sites$x[m], sites$y[m])
    hull <- if (length(m) > 2) xy[grDevices::chull(xy), , drop = FALSE] else xy
    tibble::tibble(
      partition = label, cluster = k, n_sites = length(m), n_reefs = length(unique(sites$reef[m])),
      area_km2 = sum(sites$area_m2[m]) / 1e6,
      coherence = within / sum(F_s[m, ]),
      coherence_edge_adj = within / (sum(F_s[m, ]) + sum(trunc_s[m])),
      coherence_distance = sum(F_sn[m, m]) / sum(F_sn[m, ]),
      self_recruitment = within / sum(F_s[, m]),
      co_assignment = if (length(m) > 1) mean(co[m, m][upper.tri(co[m, m])]) else NA_real_,
      span_km = max(as.matrix(dist(hull))) / 1000,
      group = paste(sort(unique(site_group[m])), collapse = "+"),
      lat = mean(sites$lat[m]),
      members = paste(sprintf("%s (%d)", names(rc), as.integer(rc))[seq_len(min(6, length(rc)))], collapse = "; "))
  }) |> bind_rows()
}
site_cm <- bind_rows(site_unit_metrics(site_group, "site group", site_res$co_group),
                     site_unit_metrics(site_core, "site core", site_res$co_core))
site_cm_null <- site_unit_metrics(site_core_null, "distance-only site core", site_res$co_core_null) |>
  mutate(coherence = coherence_distance)
write_table(bind_rows(site_cm, site_cm_null), cfg, "connectivity_site_cluster_metrics.csv")

site_comm <- tibble::tibble(indexV2 = sites$indexV2, reef = sites$reef, reef_name = sites$reef_name, lat = sites$lat, lon = sites$lon,
                            group = site_group, core = site_core, group_distance = site_group_null,
                            co_assignment_group = vapply(seq_along(site_group), function(i) {
                              m <- site_group == site_group[i]
                              if (sum(m) > 1) (sum(site_res$co_group[i, m]) - 1) / (sum(m) - 1) else NA_real_
                            }, 1),
                            reef_level_group = coarse_part[sites$reef], reef_level_core = core_part[sites$reef])
write_table(site_comm, cfg, "connectivity_site_communities.csv")
reef_site_summary <- site_comm |> group_by(reef, reef_name) |>
  summarise(sites = n(), site_group_majority = as.integer(names(which.max(table(group)))),
            majority_share = max(table(group)) / n(), groups = n_distinct(group),
            core_share = mean(!is.na(core)),
            site_core_majority = if (any(!is.na(core))) as.integer(names(which.max(table(core)))) else NA_integer_,
            reef_level_group = first(reef_level_group), reef_level_core = first(reef_level_core), .groups = "drop") |>
  mutate(split = groups > 1 & majority_share < 0.9)
write_table(reef_site_summary, cfg, "connectivity_reef_site_groups.csv")
site_check <- tibble::tibble(
  partition = c("site groups (Louvain, gamma 1)", sprintf("site cores (gamma %s)", paste(cc$site_core_gammas, collapse = ", "))),
  clusters = c(length(unique(site_group)), length(unique(stats::na.omit(site_core)))),
  sites_assigned = c(length(site_group), sum(!is.na(site_core))),
  reefs_touched = c(length(unique(sites$reef)), length(unique(sites$reef[!is.na(site_core)]))),
  coherence = c(with(site_cm[site_cm$partition == "site group", ], weighted.mean(coherence, n_sites)),
                with(site_cm[site_cm$partition == "site core", ], weighted.mean(coherence, n_sites))),
  coherence_same_partition_distance = c(with(site_cm[site_cm$partition == "site group", ], weighted.mean(coherence_distance, n_sites)),
                                        with(site_cm[site_cm$partition == "site core", ], weighted.mean(coherence_distance, n_sites))),
  ari_perturbed_median = c(median(site_res$group_ari), NA),
  ari_with_distance_partition = c(compare(site_group, site_group_null, method = "adjusted.rand"), NA),
  ari_with_reef_level_groups = c(compare(site_group, coarse_part[sites$reef], method = "adjusted.rand"), NA),
  reefs_split = c(sum(reef_site_summary$split[reef_site_summary$sites >= 5]), NA),
  distance_only_cores = c(NA, length(unique(stats::na.omit(site_core_null)))))
write_table(site_check, cfg, "connectivity_site_community_check.csv")
base_part <- coarse_part

# ---- 10. COTS link: does site supply rank where COTS were found? -----------
# Dives matched to the nearest sub-reef site on the same reef (within 500 m).
# 2024-26 is the window in which the 2022-23 settlers would be adults; earlier
# years test whether the (presumably persistent) supply pattern ranks dives
# regardless of cohort. Within reef-year AUC; random = 0.5.
dives <- readRDS(checked_input(cfg, "assessment_dives")) |>
  mutate(reef = reef_id_from_name(reef_name)) |> filter(reef %in% sites$reef, year >= 2016)
dpts <- st_as_sf(dives, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |> st_transform(32755)
site_poly <- utm |> select(indexV2) |> mutate(reef = sites$reef)
dives$indexV2 <- NA_integer_
dives$match_m <- NA_real_
for (r in unique(dives$reef)) {
  i <- which(dives$reef == r)
  pr <- site_poly[site_poly$reef == r, ]
  nn <- st_nearest_feature(dpts[i, ], pr)
  dives$indexV2[i] <- pr$indexV2[nn]
  dives$match_m[i] <- as.numeric(st_distance(dpts[i, ], pr[nn, ], by_element = TRUE))
}
# Habitat baseline: out-of-fold probabilities (site held out within its reef;
# RG static model) from the frozen exploratory runs. The deployed habitat
# layer is not used: it was fitted on these dives (in-sample).
hab <- readRDS(checked_input(cfg, "annual_rank_predictions")) |> filter(model == "annual_rg_static") |>
  distinct(site_id, habitat = probability)
dives <- dives |> left_join(hab, by = "site_id")
dv <- dives |> filter(match_m <= 500) |>
  left_join(sites |> select(indexV2, supply_off_pop, supply_off_const, supply_off_pop_null, supply_own_pop,
                            local_retention, area_m2), by = "indexV2") |>
  mutate(period = ifelse(year %in% cc$settle_years, "2024-26 (2022-23 cohort adult)", "2016-23 (earlier)"),
         reef_year = paste(reef, year), problematic = dive_cpue >= 0.02, high = dive_cpue > 0.04)
scores <- c(supply_off_pop = "Off-reef supply (population-weighted)",
            supply_off_const = "Off-reef supply (constant density)",
            supply_off_pop_null = "Distance-only control",
            supply_own_pop = "Own-reef supply",
            local_retention = "Site local retention",
            area_m2 = "Site area (nuisance)",
            habitat = "Habitat (held-out site)")
auc_rows <- list()
for (per in unique(dv$period)) for (out in c("problematic", "high")) {
  d <- dv |> filter(period == per, !is.na(habitat))
  y <- d[[out]]
  keep <- d$reef_year %in% (d |> group_by(reef_year) |> filter(any(y[cur_group_rows()]) & !all(y[cur_group_rows()])) |> pull(reef_year))
  d <- d[keep, ]
  y <- y[keep]
  for (s in names(scores)) {
    est <- auc_with_ci(d[[s]], y, d$reef_year, B = cc$bootstrap)
    auc_rows[[length(auc_rows) + 1]] <- tibble::tibble(period = per, outcome = out, score = s, label = scores[[s]],
                                                       dives = nrow(d), positives = sum(y), reef_years = n_distinct(d$reef_year),
                                                       reefs = n_distinct(d$reef), auc = est[["auc"]], lo = est[["lo"]], hi = est[["hi"]])
  }
  for (b in c("supply_off_pop_null", "habitat")) {
    df <- auc_difference(d$supply_off_pop, d[[b]], y, d$reef_year, B = cc$bootstrap)
    auc_rows[[length(auc_rows) + 1]] <- tibble::tibble(period = per, outcome = out, score = paste0("supply_off_pop - ", b),
                                                       label = paste("Difference: supply minus", scores[[b]]),
                                                       dives = nrow(d), positives = sum(y), reef_years = n_distinct(d$reef_year),
                                                       reefs = n_distinct(d$reef), auc = df[["diff"]], lo = df[["lo"]], hi = df[["hi"]])
  }
}
auc_tab <- bind_rows(auc_rows)
write_table(auc_tab, cfg, "connectivity_cots_within_reef_auc.csv")
write_table(tibble::tibble(dives_in_domain = nrow(dives), matched_500m = sum(dives$match_m <= 500),
                           match_m_median = median(dives$match_m), sites_dived = n_distinct(dv$indexV2)),
            cfg, "connectivity_cots_dive_matching.csv")

# Reef level (descriptive; spatially autocorrelated, one season): adult
# density in 2024-26 against 2022-23 supply, with the reef's own 2022-23
# density (persistence) and the distance control as comparisons.
later <- manta |> filter(year %in% cc$settle_years, !is.na(cots_count)) |> group_by(reef) |>
  summarise(tows_later = n(), cots_per_tow_later = mean(cots_count), .groups = "drop")
reef_test <- reef_metrics |> inner_join(later, by = "reef") |> filter(tows_later >= 20)
F_null_pop <- group_sum(weights$population * N, sites$reef)
null_supply <- (colSums(F_null_pop) - diag(F_null_pop)) / area_r
reef_test$supply_off_pop_null <- null_supply[reef_test$reef]
rho <- function(x) cor(x, reef_test$cots_per_tow_later, method = "spearman", use = "complete.obs")
write_table(tibble::tibble(
  score = c("supply_off_pop", "supply_off_pop_adj", "supply_off_pop_null", "density_2022_23 (towed reefs)", "density_2022_23 (incl. hindcast fill)"),
  reefs = c(rep(nrow(reef_test), 3), sum(!is.na(reef_test$cots_per_tow)), nrow(reef_test)),
  spearman_with_cots_per_tow_2024_26 = c(rho(reef_test$supply_off_pop), rho(reef_test$supply_off_pop_adj),
                                         rho(reef_test$supply_off_pop_null), rho(reef_test$cots_per_tow), rho(reef_test$density))),
  cfg, "connectivity_cots_reef_level.csv")
saveRDS(list(co = co, co_core = co_core, core_sets = core_sets, partitions = partitions, edge_out = edge_out, edge_in = edge_in, dv = dv),
        file.path(cfg$dirs$cache, "connectivity_network.rds"))
log_message("Part 2 (COTS link) done.")

# ---- 11. Preliminary figures (conn_*; move to 07 once chosen for the report)
features <- st_read(checked_input(cfg, "reef_features"), quiet = TRUE)
bbox <- st_as_sfc(st_bbox(c(xmin = 145.0, xmax = 146.0, ymin = -15.85, ymax = -14.2), crs = 4326))
land <- features |> filter(FEAT_NAME %in% c("Mainland", "Island")) |> st_transform(4326) |> st_make_valid()
land <- suppressWarnings(st_intersection(land, bbox))
site_ll <- ll |> select(indexV2) |> st_make_valid()
reef_ll <- site_ll |> mutate(reef = sites$reef) |> group_by(reef) |> summarise(.groups = "drop") |>
  left_join(reef_metrics, by = "reef") |> left_join(comm |> select(reef, group, core, co_assignment_group), by = "reef")
lizard_lat <- reefs$lat[reefs$reef == "14-116d"]
domain_map <- function(fill, title, legend, strongly = NULL) {
  p <- ggplot2::ggplot() + ggplot2::geom_sf(data = land, fill = ink$land, colour = NA) +
    ggplot2::geom_sf(data = reef_ll, ggplot2::aes(fill = {{ fill }}), colour = NA) +
    ggplot2::scale_fill_viridis_c(name = legend, option = "viridis", na.value = "grey85") +
    ggplot2::coord_sf(xlim = c(145.1, 145.9), ylim = c(-15.8, -14.27), expand = FALSE) +
    ggplot2::labs(title = title) + theme_map() +
    ggplot2::theme(legend.position = "bottom", legend.key.width = grid::unit(0.5, "in"), legend.key.height = grid::unit(0.08, "in"),
                   legend.title.position = "top")
  if (!is.null(strongly)) {
    pts <- reef_ll |> filter(.data[[strongly]] > 0.5) |> st_point_on_surface()
    p <- p + ggplot2::geom_sf(data = pts, shape = 4, size = 0.9, stroke = 0.4, colour = "black")
  }
  p
}

# Figure: the domain-edge caveat.
kern <- bind_rows(edge_out$kernels |> mutate(direction = "Out: where a site's larvae settle"),
                  edge_in$kernels |> mutate(direction = "In: where a site's settlers came from")) |>
  filter(stratum == "shelf") |> group_by(direction) |> mutate(share = mass / sum(mass)) |> ungroup()
pk <- ggplot2::ggplot(kern, ggplot2::aes(from_km + cc$bin_km / 2, share, colour = direction)) +
  ggplot2::geom_vline(xintercept = 0, colour = ink$muted, linewidth = 0.3) + ggplot2::geom_line(linewidth = 0.6) +
  ggplot2::scale_colour_manual(values = c(okabe_ito[["blue"]], okabe_ito[["vermillion"]]), name = NULL) +
  ggplot2::labs(x = "Along-shelf displacement (km; negative = south)", y = "Share of settlement per 5 km", tag = "a") +
  theme_report() + ggplot2::theme(legend.position = c(0.3, 0.85))
edge_long <- sites |> select(lat, edge_out_share, edge_in_share) |>
  pivot_longer(-lat, names_to = "direction", values_to = "share") |>
  mutate(direction = ifelse(direction == "edge_out_share", "Out: where a site's larvae settle", "In: where a site's settlers came from"))
pe <- ggplot2::ggplot(edge_long, ggplot2::aes(lat, share, colour = direction)) +
  ggplot2::geom_vline(xintercept = lizard_lat, colour = ink$muted, linewidth = 0.3, linetype = 2) +
  ggplot2::geom_point(size = 0.3, alpha = 0.25) +
  ggplot2::scale_colour_manual(values = c(okabe_ito[["blue"]], okabe_ito[["vermillion"]]), guide = "none") +
  ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  ggplot2::coord_flip() +
  ggplot2::annotate("text", x = lizard_lat + 0.03, y = 0.02, label = "Lizard Island", hjust = 0, size = 2.6, colour = ink$secondary) +
  ggplot2::labs(x = "Latitude", y = "Estimated share beyond the domain limits", tag = "b") + theme_report()
save_figure(pk + pe + patchwork::plot_layout(widths = c(1.2, 1)), cfg, "conn_edge_truncation.png", 7.5, 3.6)

# Figure: supply, export and self-retention by reef (population-weighted,
# edge-adjusted); x = more than half estimated beyond the domain.
pa <- domain_map(log10(supply_off_pop_adj), "Larval supply from other reefs", "log10 settlers per m2 (relative)", "edge_in_share") +
  ggplot2::labs(tag = "a")
pb <- domain_map(log10(export_off_pop_adj), "Larval export to other reefs", "log10 settlers (relative)", "edge_out_share") +
  ggplot2::labs(tag = "b")
pc <- domain_map(self_retention_size_resid, "Self-retention for reef size", "Residual (logit)") + ggplot2::labs(tag = "c")
save_figure(pa + pb + pc, cfg, "conn_supply_export_retention.png", 7.5, 5.4)

# Figure: within-reef pattern of off-reef supply, hydrodynamic vs distance
# control, with 2024-26 dives.
eg <- c("14-123" = "Martin Reef", "14-116d" = "Lizard Island (lagoon)", "15-024" = "Mackay Reefs")
within_panel <- function(r, col, title) {
  sp <- site_ll |> mutate(v = sites[[col]], reef = sites$reef) |> filter(reef == r)
  dd <- dv |> filter(reef == r, period == unique(dv$period)[grepl("2024", unique(dv$period))]) |>
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326)
  ggplot2::ggplot() + ggplot2::geom_sf(data = sp, ggplot2::aes(fill = v), colour = NA) +
    ggplot2::geom_sf(data = dd, ggplot2::aes(shape = problematic), size = 0.9, stroke = 0.35, colour = "black", fill = "white") +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = ">= 0.02", `FALSE` = "< 0.02"),
                                name = "2024-26 dive CPUE") +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1), name = "Within-reef percentile") +
    ggplot2::labs(title = title) + theme_map() + ggplot2::theme(plot.title = ggplot2::element_text(size = 8))
}
pw <- lapply(names(eg), function(r) list(within_panel(r, "supply_off_pop_reef_pct", paste(eg[[r]], "- hydrodynamic")),
                                         within_panel(r, "supply_off_pop_null_reef_pct", paste(eg[[r]], "- distance only"))))
save_figure(patchwork::wrap_plots(unlist(pw, recursive = FALSE), ncol = 2, guides = "collect") +
              patchwork::plot_annotation(tag_levels = "a"), cfg, "conn_within_reef_supply.png", 7.0, 8.5)

# Figure: two-level communities (a visual only). (a) groups: every unit
# assigned, gamma = 1; (b) cores: only those that cluster together
# consistently at finer resolution, the rest grey; (c) metrics for each unit.
# Site level is the primary figure; reef level (sites summed into reefs
# first) is the comparison.
group_cols <- unname(okabe_ito[c("orange", "skyblue", "green", "purple", "yellow")])
core_cols <- c("#0072B2", "#D55E00", "#000000", "#CC79A7", "#8C510A", "#01665E", "#762A83", "#B8860B", "#4D4D4D", "#C51B7D")
map_base <- function() ggplot2::ggplot() + ggplot2::geom_sf(data = land, fill = ink$land, colour = NA)
map_end <- function(p, tag, title) p +
  ggplot2::coord_sf(xlim = c(145.05, 145.95), ylim = c(-15.8, -14.27), expand = FALSE) +
  ggplot2::labs(tag = tag, title = title) + theme_map() +
  ggplot2::theme(legend.position = "bottom", legend.direction = "vertical", plot.title = ggplot2::element_text(size = 8.5))
community_figure <- function(polys, cmu, file, unit_word, lw) {
  gl <- sort(unique(polys$group_lab))
  cl <- sort(unique(stats::na.omit(polys$core_lab)))
  gcol <- stats::setNames(group_cols[seq_along(gl)], gl)
  ccol <- stats::setNames(rep(core_cols, length.out = length(cl)), cl)
  pg <- map_end(map_base() +
    ggplot2::geom_sf(data = polys, ggplot2::aes(fill = group_lab, colour = group_lab), linewidth = lw) +
    ggplot2::scale_fill_manual(values = gcol, name = NULL) + ggplot2::scale_colour_manual(values = gcol, guide = "none"),
    "a", sprintf("Groups (every %s assigned)", unit_word))
  pc <- map_end(map_base() +
    ggplot2::geom_sf(data = polys |> filter(is.na(core_lab)), fill = "grey85", colour = "grey70", linewidth = lw * 0.7) +
    ggplot2::geom_sf(data = polys |> filter(!is.na(core_lab)), ggplot2::aes(fill = core_lab, colour = core_lab), linewidth = lw * 1.2) +
    ggplot2::scale_fill_manual(values = ccol, name = NULL) + ggplot2::scale_colour_manual(values = ccol, guide = "none") +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = if (length(cl) > 5) 2 else 1)),
    "b", "Cores (grey: no consistent finer group)")
  cmu$unit <- factor(cmu$unit, rev(cmu$unit))
  cm_long <- cmu |> select(unit, level, `Coherence` = coherence, `Coherence, edge-adjusted` = coherence_edge_adj,
                           `Coherence, distance only` = coherence_distance, `Self-recruitment` = self_recruitment,
                           `Stability (co-assignment)` = co_assignment) |>
    pivot_longer(-c(unit, level), names_to = "metric", values_to = "value")
  pm <- ggplot2::ggplot(cm_long, ggplot2::aes(value, unit, colour = metric, shape = metric)) +
    ggplot2::geom_line(data = cm_long |> filter(metric %in% c("Coherence", "Coherence, distance only")),
                       ggplot2::aes(group = unit), colour = ink$muted, linewidth = 0.4) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_grid(level ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(`Coherence` = okabe_ito[["blue"]], `Coherence, edge-adjusted` = okabe_ito[["skyblue"]],
                                            `Coherence, distance only` = okabe_ito[["grey"]], `Self-recruitment` = okabe_ito[["vermillion"]],
                                            `Stability (co-assignment)` = "#000000"), name = NULL) +
    ggplot2::scale_shape_manual(values = c(`Coherence` = 16, `Coherence, edge-adjusted` = 16, `Coherence, distance only` = 1,
                                           `Self-recruitment` = 17, `Stability (co-assignment)` = 4), name = NULL) +
    ggplot2::scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    ggplot2::labs(x = "Share", y = NULL, tag = "c", title = "How well each unit holds its larvae") +
    theme_report() + ggplot2::theme(legend.position = "bottom", legend.direction = "vertical",
                                    strip.background = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 8.5))
  save_figure(pg + pc + pm + patchwork::plot_layout(widths = c(1, 1, 1.3)), cfg, file, 11, 6.2)
}
# Site level (primary).
site_polys <- site_ll |> mutate(group_lab = paste("Group", site_group),
                                core_lab = ifelse(is.na(site_core), NA, paste("Core", LETTERS[site_core])))
site_cmu <- site_cm |>
  mutate(unit = ifelse(partition == "site group", sprintf("Group %d (%d sites, %d reefs)", cluster, n_sites, n_reefs),
                       sprintf("Core %s (%d sites, %d reefs, in group %s)", LETTERS[cluster], n_sites, n_reefs, group)),
         level = factor(ifelse(partition == "site group", "Groups", "Cores"), c("Groups", "Cores")))
community_figure(site_polys, site_cmu, "conn_communities.png", "site", 0.2)
# Reef level (comparison).
reef_polys <- reef_ll |> mutate(group_lab = paste("Group", group), core_lab = ifelse(is.na(core), NA, paste("Core", LETTERS[core])))
reef_cmu <- cm |> filter(partition %in% c("group", "core")) |>
  mutate(unit = ifelse(partition == "group", sprintf("Group %d (%d reefs)", cluster, n_reefs),
                       sprintf("Core %s (%d reefs, in group %s)", LETTERS[cluster], n_reefs, group)),
         level = factor(ifelse(partition == "group", "Groups", "Cores"), c("Groups", "Cores")))
community_figure(reef_polys, reef_cmu, "conn_communities_reef_level.png", "reef", 0.3)

# Figure: resolution scans, site level (top) and reef level (bottom).
scan_panels <- function(pr, core_gammas, n_label, tags, title) {
  marks <- function(p) p + ggplot2::annotate("rect", xmin = min(core_gammas), xmax = max(core_gammas), ymin = -Inf, ymax = Inf,
                                             fill = ink$muted, alpha = 0.15) +
    ggplot2::geom_vline(xintercept = 1, linetype = 3, colour = ink$muted)
  coh_long <- pr |> select(resolution, Hydrodynamic = coherence, `Same partition, distance only` = coherence_same_partition_distance) |>
    pivot_longer(-resolution, names_to = "matrix", values_to = "coherence")
  p1 <- marks(ggplot2::ggplot(pr, ggplot2::aes(resolution))) +
    ggplot2::geom_step(ggplot2::aes(y = clusters, colour = "clusters")) +
    ggplot2::geom_step(ggplot2::aes(y = singletons, colour = "single-unit clusters")) +
    ggplot2::scale_colour_manual(values = c(clusters = okabe_ito[["blue"]], `single-unit clusters` = okabe_ito[["vermillion"]]), name = NULL) +
    ggplot2::labs(x = "Modularity resolution (gamma)", y = n_label, tag = tags[1], title = title) + theme_report() +
    ggplot2::theme(legend.position = c(0.35, 0.85), plot.title = ggplot2::element_text(size = 8.5))
  p2 <- marks(ggplot2::ggplot(pr, ggplot2::aes(resolution, stability_ari))) +
    ggplot2::geom_line(colour = "#000000", linewidth = 0.5) + ggplot2::geom_point(size = 0.8) +
    ggplot2::annotate("text", x = 1, y = 1.03, label = "groups", size = 2.6, colour = ink$secondary, hjust = 1.1) +
    ggplot2::annotate("text", x = max(core_gammas), y = 1.03, label = "cores", size = 2.6, colour = ink$secondary, hjust = -0.1) +
    ggplot2::scale_y_continuous(limits = c(0, 1.05)) +
    ggplot2::labs(x = "Modularity resolution (gamma)", y = "Stability (median ARI)", tag = tags[2]) + theme_report()
  p3 <- marks(ggplot2::ggplot(coh_long, ggplot2::aes(resolution, coherence, colour = matrix))) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::scale_colour_manual(values = c(Hydrodynamic = okabe_ito[["blue"]], `Same partition, distance only` = okabe_ito[["grey"]]), name = NULL) +
    ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    ggplot2::labs(x = "Modularity resolution (gamma)", y = "Mean coherence", tag = tags[3]) + theme_report() +
    ggplot2::theme(legend.position = c(0.6, 0.85))
  p1 + p2 + p3
}
reef_profile <- profile |> mutate(coherence = 1 - leakage, coherence_same_partition_distance = 1 - leakage_same_partition_distance) |>
  filter(resolution <= max(cc$site_scan_gammas))
save_figure(scan_panels(site_res$scan, cc$site_core_gammas, "Number (2,895 sites)", c("a", "b", "c"), "Site level (primary)") /
              scan_panels(reef_profile, cc$core_gammas, "Number (113 reefs)", c("d", "e", "f"), "Reef level (sites summed into reefs)"),
            cfg, "conn_cluster_resolution.png", 10, 6.6)

# Figure: within reef-year AUC for 2024-26 dives.
af <- auc_tab |> filter(grepl("2024", period), !grepl("^supply_off_pop - ", score)) |>
  mutate(outcome = ifelse(outcome == "problematic", "CPUE >= 0.02", "CPUE > 0.04"),
         label = factor(label, rev(unname(scores))))
pf <- ggplot2::ggplot(af, ggplot2::aes(auc, label, colour = outcome)) +
  ggplot2::geom_vline(xintercept = 0.5, colour = ink$muted, linewidth = 0.3) +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lo, xmax = hi), position = ggplot2::position_dodge(width = 0.5), size = 0.2) +
  ggplot2::scale_colour_manual(values = c(okabe_ito[["blue"]], okabe_ito[["vermillion"]]), name = NULL) +
  ggplot2::labs(x = "Within reef-year AUC (2024-26 dives)", y = NULL) + theme_report() + ggplot2::theme(legend.position = "top")
save_figure(pf, cfg, "conn_cots_within_reef_auc.png", 5.5, 3.4)
log_message("Figures done.")
