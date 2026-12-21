# Question: what do the completed 21 October calibration and projection runs show?
# Method: import the dated report snapshot; preserve the October 15 results.
# Validation: verify pinned metadata and all member figures/tables; no refitting.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "R", "common.R"))
cfg <- initialise_final()
cal_path <- checked_input(cfg, "calibration_report_20261021")
proj_path <- checked_input(cfg, "projection_report_20261021")
cal <- jsonlite::fromJSON(cal_path)
proj <- jsonlite::fromJSON(proj_path)
for (p in c(cal_path, proj_path)) {
  meta <- jsonlite::fromJSON(p)
  for (n in names(meta$outputs)) verify_frozen_input(file.path(dirname(p), n), meta$outputs[[n]])
}
write_table(read.csv(file.path(dirname(cal_path), "peak_timing_summary.csv")), cfg,
            "calibration_20261021_peaks.csv")
write_table(read.csv(file.path(dirname(proj_path), "culling_effects_2027_2050.csv")), cfg,
            "projection_20261021_reef_outcomes.csv")
write_table(data.frame(metric = c("base_seeds", "calibration_arms_per_cull_state", "projection_arms", "climate_models"),
                       value = c(length(cal$base_arms), cal$n_arms, proj$arms_used, length(proj$runs))),
            cfg, "calibration_20261021_summary.csv")
# Reefs outside the four-reef calibration score. Martin and Linnet test wave
# timing; the wave-exposure settlement term was designed after false outbreaks
# on Yonge, Carter and No Name, so those three only check the design. Baseline:
# the mean observed series of the four calibration reefs, with no model.
adria <- normalizePath(file.path(dirname(cal_path), "../../../../../.."), winslash = "/")
extra_path <- file.path(adria, gsub("\\\\", "/", cal$run), "trajectories_extra.csv")
obs_path <- file.path(adria, "sandbox/data/reef_cots.csv")
verify_frozen_input(extra_path, cal$inputs[["trajectories_extra.csv"]])
verify_frozen_input(obs_path, cal$inputs[["reef_cots.csv"]])
q_manta <- 0.015
irruption_cpue <- 0.22
extra <- read.csv(extra_path)
extra <- extra[extra$treatment %in% cal$base_arms & extra$year >= 1992 & extra$year <= 2026, ]
model <- aggregate(adults_ha ~ reef_name + year, extra, mean)
model$cpue <- q_manta * model$adults_ha
obs <- aggregate(cotsptow ~ reef_name + year, read.csv(obs_path), mean)
calibration_mean <- aggregate(cotsptow ~ year, obs[obs$reef_name %in% c("Lizard Isles", "Macgillivray Reef", "North Direction Island", "Eyrie Reef"), ], mean)
tss <- function(pred, truth) {
  if (!any(truth) || all(truth)) return(NA_real_)
  mean(pred[truth]) - mean(pred[!truth])
}
fit_row <- function(reef, group) {
  m <- model[model$reef_name == reef, ]
  o <- obs[obs$reef_name == reef & obs$year >= 1992 & obs$year <= 2026, ]
  o$model <- m$cpue[match(o$year, m$year)]
  o$baseline <- calibration_mean$cotsptow[match(o$year, calibration_mean$year)]
  o <- o[is.finite(o$model) & is.finite(o$baseline), ]
  rho <- function(x) if (stats::sd(o$cotsptow) > 0 && stats::sd(x) > 0) stats::cor(x, o$cotsptow, method = "spearman") else NA_real_
  data.frame(reef = reef, group = group, surveys = nrow(o), obs_max_cpue = max(o$cotsptow), model_max_cpue = max(m$cpue),
             obs_years_irruption = sum(o$cotsptow >= irruption_cpue), model_years_irruption = sum(o$model >= irruption_cpue),
             mae = mean(abs(o$model - o$cotsptow)), baseline_mae = mean(abs(o$baseline - o$cotsptow)),
             spearman = rho(o$model), baseline_spearman = rho(o$baseline),
             tss = tss(o$model >= irruption_cpue, o$cotsptow >= irruption_cpue),
             baseline_tss = tss(o$baseline >= irruption_cpue, o$cotsptow >= irruption_cpue))
}
write_table(rbind(fit_row("Martin Reef", "irruption history"), fit_row("Linnet Reef", "irruption history"),
                  fit_row("Yonge Reef", "almost no COTS"), fit_row("Carter Reef", "almost no COTS"),
                  fit_row("No Name Reef", "almost no COTS")),
            cfg, "calibration_20261021_additional_reefs.csv")

# Fairer per-reef scores (review 21), for the four calibration reefs (in
# sample) and the five reefs outside the score, on surveyed years 1992-2026:
# - irruptions within +/-1 year: an observed irruption year (>= 0.22 COTS/tow)
#   is a hit when the series reaches 0.22 in that year or either neighbour; a
#   false irruption is a surveyed year below 0.22 where the series reaches 0.22
#   and no survey within +/-1 year does;
# - AUC: how well the series ranks observed irruption years above the rest;
# - MAE and bias (model minus observed) in COTS per tow. Log-scale error was
#   tried and dropped (review 21): it weights the gap between small modelled
#   densities and zero counts heavily, although manta tows often record zero
#   at low densities, so those zeros carry most of the error;
# - peak timing and height for waves with an observed peak >= 0.22, from the
#   source peak summary.
# quiet_bias_model: bias in surveyed years below 0.22.
# Baselines: the regional mean (mean observed series of the four calibration
# reefs) and its leave-one-out version, which drops the reef being scored; the
# two are identical for reefs outside the score.
traj_path <- file.path(adria, gsub("\\\\", "/", cal$run), "trajectories.csv")
verify_frozen_input(traj_path, cal$inputs[["trajectories.csv"]])
cal_obs_names <- c("Lizard Island Reef" = "Lizard Isles", "MacGillivray Reef" = "Macgillivray Reef",
                   "North Direction Reef" = "North Direction Island", "Eyrie Reef" = "Eyrie Reef")
traj <- read.csv(traj_path)
traj <- traj[traj$treatment %in% cal$base_arms & traj$year >= 1992 & traj$year <= 2026, ]
model_all <- rbind(aggregate(adults_ha ~ reef_name + year, traj, mean), model[, c("reef_name", "year", "adults_ha")])
model_all$cpue <- q_manta * model_all$adults_ha
obs_cal <- obs[obs$reef_name %in% cal_obs_names & obs$year >= 1992 & obs$year <= 2026, ]
peaks <- read.csv(file.path(dirname(cal_path), "peak_timing_summary.csv"))
auc <- function(score, truth) {
  if (!any(truth) || all(truth)) return(NA_real_)
  r <- rank(score)
  (sum(r[truth]) - sum(truth) * (sum(truth) + 1) / 2) / (sum(truth) * sum(!truth))
}
tolerant <- function(series_years, series, obs_years, obs_cpue) {
  hit_any <- function(y, yrs, x) any(x[abs(yrs - y) <= 1] >= irruption_cpue)
  irr <- obs_cpue >= irruption_cpue
  hits <- vapply(obs_years[irr], hit_any, logical(1), series_years, series)
  model_on <- series[match(obs_years, series_years)] >= irruption_cpue
  obs_near <- vapply(obs_years, hit_any, logical(1), obs_years, obs_cpue)
  c(observed = sum(irr), hits = sum(hits), false = sum(!irr & model_on & !obs_near))
}
score_row <- function(reef, obs_name, group) {
  o <- obs[obs$reef_name == obs_name & obs$year >= 1992 & obs$year <= 2026, ]
  m <- model_all[model_all$reef_name == reef, ]
  regional <- aggregate(cotsptow ~ year, obs_cal, mean)
  loo <- aggregate(cotsptow ~ year, obs_cal[obs_cal$reef_name != obs_name, ], mean)
  o$model <- m$cpue[match(o$year, m$year)]
  o$regional <- regional$cotsptow[match(o$year, regional$year)]
  o$loo <- loo$cotsptow[match(o$year, loo$year)]
  o <- o[is.finite(o$model) & is.finite(o$regional) & is.finite(o$loo), ]
  truth <- o$cotsptow >= irruption_cpue
  tm <- tolerant(m$year, m$cpue, o$year, o$cotsptow)
  tr <- tolerant(regional$year, regional$cotsptow, o$year, o$cotsptow)
  tl <- tolerant(loo$year, loo$cotsptow, o$year, o$cotsptow)
  pk <- peaks[peaks$reef == reef & is.finite(peaks$obs_peak) & peaks$obs_peak >= irruption_cpue, ]
  data.frame(reef = reef, group = group, surveys = nrow(o),
             obs_irruption_years = tm[["observed"]],
             hits_model = tm[["hits"]], false_model = tm[["false"]],
             hits_regional = tr[["hits"]], false_regional = tr[["false"]],
             hits_loo = tl[["hits"]], false_loo = tl[["false"]],
             auc_model = auc(o$model, truth), auc_regional = auc(o$regional, truth), auc_loo = auc(o$loo, truth),
             mae_model = mean(abs(o$model - o$cotsptow)), mae_regional = mean(abs(o$regional - o$cotsptow)),
             mae_loo = mean(abs(o$loo - o$cotsptow)),
             bias_model = mean(o$model - o$cotsptow), bias_regional = mean(o$regional - o$cotsptow),
             bias_loo = mean(o$loo - o$cotsptow),
             quiet_bias_model = mean(o$model[!truth] - o$cotsptow[!truth]),
             peak_waves = nrow(pk),
             peak_waves_labels = paste(pk$wave, collapse = ";"),
             peak_year_offsets = paste(pk$model_peak_year - pk$obs_peak_year, collapse = ";"),
             peak_height_ratios = paste(sprintf("%.2f", pk$model_peak / pk$obs_peak), collapse = ";"),
             mean_abs_peak_offset = if (nrow(pk)) mean(abs(pk$model_peak_year - pk$obs_peak_year)) else NA_real_,
             median_peak_height_ratio = if (nrow(pk)) stats::median(pk$model_peak / pk$obs_peak) else NA_real_)
}
write_table(rbind(
  score_row("Lizard Island Reef", "Lizard Isles", "calibration"),
  score_row("MacGillivray Reef", "Macgillivray Reef", "calibration"),
  score_row("North Direction Reef", "North Direction Island", "calibration"),
  score_row("Eyrie Reef", "Eyrie Reef", "calibration"),
  score_row("Martin Reef", "Martin Reef", "irruption history"),
  score_row("Linnet Reef", "Linnet Reef", "irruption history"),
  score_row("Yonge Reef", "Yonge Reef", "almost no COTS"),
  score_row("Carter Reef", "Carter Reef", "almost no COTS"),
  score_row("No Name Reef", "No Name Reef", "almost no COTS")),
  cfg, "calibration_20261021_reef_scores.csv")

# Coral cover on the calibration reefs (review 21): standard MAE, Spearman rank
# correlation and bias (model minus observed) of the five-seed no-culling mean
# against LTMP manta hard-coral medians, matched by report year as plotted in
# Figure 22. Modelled cover is relative to habitable area, so part of the bias
# is definitional. Baseline: leave-one-out mean observed series.
manta_path <- file.path(adria, "sandbox/data/reef_manta.csv")
verify_frozen_input(manta_path, cal$inputs[["reef_manta.csv"]])
manta <- read.csv(manta_path)
manta <- manta[manta$variable == "HC" & manta$reef_name %in% cal_obs_names, ]
manta <- aggregate(median ~ reef_name + report_year, manta, mean)
coral_model <- aggregate(coral_cover ~ reef_name + year, traj, mean)
coral_row <- function(reef, obs_name) {
  o <- manta[manta$reef_name == obs_name & manta$report_year >= 1992 & manta$report_year <= 2026, ]
  loo <- aggregate(median ~ report_year, manta[manta$reef_name != obs_name, ], mean)
  m <- coral_model[coral_model$reef_name == reef, ]
  o$model <- m$coral_cover[match(o$report_year, m$year)]
  o$loo <- loo$median[match(o$report_year, loo$report_year)]
  o <- o[is.finite(o$model) & is.finite(o$loo), ]
  data.frame(reef = reef, surveys = nrow(o),
             mae_model = mean(abs(o$model - o$median)), mae_loo = mean(abs(o$loo - o$median)),
             spearman_model = stats::cor(o$model, o$median, method = "spearman"),
             spearman_loo = stats::cor(o$loo, o$median, method = "spearman"),
             bias_model = mean(o$model - o$median), bias_loo = mean(o$loo - o$median))
}
write_table(do.call(rbind, Map(coral_row, names(cal_obs_names), cal_obs_names)),
            cfg, "calibration_20261021_coral_scores.csv")
log_message("21 October snapshot imported; run 07 --calibration_report_only=1 next.")
