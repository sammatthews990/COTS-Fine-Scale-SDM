# Configuration for the final COTS fine-scale SDM pipeline.
#
# Every input below is frozen: it was produced by the exploratory work in
# cots_sdm_v2 (see README.md, "Provenance") and is pinned by SHA-256 so that a
# silently regenerated upstream file stops the pipeline rather than changing a
# delivered layer.
#
# Inputs live in the project data store (CCIP-BR-13 SharePoint "Data" folder,
# synced through OneDrive), laid out as raw/, predictors/, frozen/ and
# products/; DATA_MANIFEST.csv lists every file with its checksum and origin.
# Set COTS_DATA_DIR to use a copy elsewhere. Script 00a staged the store.

final_config <- function(final_dir) {
  repo_root <- find_repo_root(final_dir)
  data_root <- Sys.getenv("COTS_DATA_DIR", file.path(
    Sys.getenv("USERPROFILE"), "Australian Institute of Marine Science", "AIMS Decision Support - General",
    "01_PROJECTS", "CCIP Projects", "CCIP-BR-13-Fine Scale", "Data"))
  # ADRIA.jl run files behind the metacommunity reporting (22, 25). Their
  # paths exceed Windows' 260-character limit under the SharePoint root, so
  # the store holds one zip (input adria_snapshot) that initialise_final()
  # extracts here, keeping ADRIA-relative paths.
  adria_dir <- file.path(final_dir, "cache", "adria")
  outputs <- file.path(final_dir, "outputs")
  # Season update in use (38): names the rebuilt dive and tow inputs. Each
  # update: new workbook -> season_workbook, new tag, 38, re-pin the three
  # checksums below, set site_ranking$evidence_end (README "Updating the
  # rankings with new data").
  season_tag <- "20261011"
  list(
    repo_root = repo_root,
    final_dir = final_dir,
    data_root = data_root,
    # Folders read whole: ReefScan monthly exports (10) and the eReefs current
    # slices (08). Their files are checksummed in DATA_MANIFEST.csv.
    data = list(
      reefscan = file.path(data_root, "raw", "reefscan"),
      ereefs = file.path(data_root, "frozen", "ereefs"),
      adria = adria_dir
    ),
    # Stored zipped (ADRIA paths are too long for the SharePoint root; SharePoint
    # rewrites Office files' metadata on upload): initialise_final() unpacks
    # each zip input into its folder when the folder is missing.
    unpack = list(
      adria_snapshot = adria_dir,
      manta_workbook_zip = file.path(final_dir, "cache", "unpacked", "manta_workbook"),
      connectivity_subreefs_zip = file.path(final_dir, "cache", "unpacked", "fngbr_subreefs")
    ),
    dirs = list(
      outputs = outputs,
      layers = file.path(outputs, "layers"),
      tables = file.path(outputs, "tables"),
      figures = file.path(outputs, "figures"),
      models = file.path(final_dir, "models"),
      cache = file.path(final_dir, "cache"),
      logs = file.path(final_dir, "logs")
    ),

    inputs = list(
      ranking_deployed_habitat = list(
        path = file.path(data_root, "frozen/final_pins/cots_legacy_rg_year2026_clean_fallback_30m.tif"),
        sha256 = "876a6b7d1dbc7282651498e64a241063c5ebfdc55ca1214ce239f63aed0343b2"
      ),
      ranking_train_site_years = list(
        path = file.path(data_root, "frozen/prepared/site_year_all.rds"),
        sha256 = "05a3e784c0b486b5ac96f18f0245f4109a6d824b6632eb6e2f611518cf173b9c"
      ),
      ranking_site_sample_points = list(
        path = file.path(data_root, "frozen/final_pins/cull_sites_points.rds"),
        sha256 = "c2b803450573de551ef1823e85f326ec7f24c19d7a300e907516c504c6ac2218"
      ),
      # Review 09: geometry of the domain used by the 21 October population
      # model; the calibration store now holds the archived ADRIA sandbox data.
      report_metapop_domain = list(
        path = file.path(data_root, "frozen/cotsmod/lizard_cluster.gpkg"),
        sha256 = "f2ddd55b0ccefebf7aa8003623a20977125cb9ea3a8f7df745c35f0c488098f9"
      ),
      # Review 06: completed concentration analysis, 23 October 2026.
      # Freeze attribute data as well as geometry; concentrations are in DBF.
      larval_report_summary = list(
        path = file.path(data_root, "frozen/connectivity_lizard/reef_concentration_summary.csv"),
        sha256 = "4d7472bd822407388a2a57cb0ccbc915edb6283ecd1bde7211405587f8cef2e2"
      ),
      larval_report_zones = list(
        path = file.path(data_root, "frozen/connectivity_lizard/reef_zones.csv"),
        sha256 = "48bed3b51d26636c76c3670fcc5aa609218948a03a42c300974f411b523f4d55"
      ),
      larval_report_releases = list(
        path = file.path(data_root, "frozen/connectivity_lizard/zone_by_release.csv"),
        sha256 = "20e62dc04e7b022f8e8852bd79332aa69f7c08c78cecafc0a0b4ae6518cdf650"
      ),
      larval_report_latitude = list(
        path = file.path(data_root, "frozen/connectivity_lizard/latitude_trend.csv"),
        sha256 = "8e15a3b4723c8248c6f7957c3ec2c6932e2e238701674ec29b9a4005603124f5"
      ),
      larval_report_day10_shp = list(
        path = file.path(data_root, "raw/larval_concentration/fngbr_reef_daily_means_day10.shp"),
        sha256 = "99a8f5a81849fac2b4fac083e6a5af639af25b9bcc1a17233709153040ae0cd9"
      ),
      larval_report_day10_dbf = list(
        path = file.path(data_root, "raw/larval_concentration/fngbr_reef_daily_means_day10.dbf"),
        sha256 = "217e1e637c8eb4a62a9d8a2602dda1ddba16e661fabaad16ccb1747d61cdf5a9"
      ),
      larval_report_day10_shx = list(
        path = file.path(data_root, "raw/larval_concentration/fngbr_reef_daily_means_day10.shx"),
        sha256 = "b5a16f068ce92466d272acd3a322100064897ea24b887317e875720e72d187c9"
      ),
      larval_report_day10_prj = list(
        path = file.path(data_root, "raw/larval_concentration/fngbr_reef_daily_means_day10.prj"),
        sha256 = "a02a27b1d1982c8516d83398e85a3c8b1aef1713c13ef4d84d7bde17430c07c4"
      ),
      # 21 October report snapshot. Each pinned metadata file also freezes its
      # constituent figures/data by SHA-256; script 25 and the figure builder
      # verify those member checksums before using them. Keep October 15 intact.
      calibration_report_20261021 = list(
        path = file.path(adria_dir, "sandbox/data/derived/calibration_report_figures/2026-10-21_wwave_lf04/calibration/metadata.json"),
        sha256 = "b7f8c8dbb82a5b5f77456932182ea6c4f39e30e55f63199a7b7fefb615739917"
      ),
      projection_report_20261021 = list(
        path = file.path(adria_dir, "sandbox/data/derived/calibration_report_figures/2026-10-21_wwave_lf04/projections_2050/metadata.json"),
        sha256 = "ca67abdf433b3cbe998bda0daad4fb2ed47cfb5d75f19b0042ef34e19dd7a4a6"
      ),
      # Review 03: frozen source records and existing ranking snapshots for a
      # threshold-only reassessment. Refresh these pins explicitly after reruns.
      # First-visit site-years (09b, 10) and the exploratory out-of-fold annual
      # ranks (12), read directly before the data store; pinned 10 November.
      site_year_first_visit = list(
        path = file.path(data_root, "frozen/prepared/site_year_first_visit.rds"),
        sha256 = "bbf7cd1401d65de32cc39ae79fc800cb6cc41ba2264bb7137befcbc04ba9a244"
      ),
      annual_rank_predictions = list(
        path = file.path(data_root, "frozen/prepared/annual_rank_predictions.rds"),
        sha256 = "564c403e16b22f8f09d1297c2359c704cb0d9acad6f97891529fdf014f912caa"
      ),
      # Current season update (38, tag below): rebuilt from season_workbook.
      # The frozen 29 May input stays pinned as assessment_dives_frozen_20260529.
      assessment_dives = list(
        path = file.path(final_dir, "cache/season_update", paste0("cull_observations_", season_tag, ".rds")),
        sha256 = "fc8176c14f358f990c4e4a779903c5bfa2c58dade0e0d40139f2625e568deef5"
      ),
      assessment_dives_frozen_20260529 = list(
        path = file.path(data_root, "frozen/prepared/cull_observations_clean.rds"),
        sha256 = "995a566f09559b507cf1f2dd7e0d95a034692e48a87ff9403b4bb1332e718767"
      ),
      assessment_sites = list(
        path = file.path(data_root, "frozen/final_pins/cull_sites_designated.gpkg"),
        sha256 = "14b0b292bfc163d425d90e87cde39aef4a1256ba16c165802c2cf426880e9176"
      ),
      assessment_evidence = list(
        path = file.path(data_root, "frozen/final_pins/cull_site_evidence_scores.rds"),
        sha256 = "9774b06af7ab11674bec49d13dc7d0ea70054eb5fb173162fa2c10b97ebe740e"
      ),
      assessment_manta_sites = list(
        path = file.path(data_root, "frozen/final_pins/manta_response_site_ranks.rds"),
        sha256 = "fe68b13539404cd37c9cd119f1612cd2391bec338014a1844bcd7034de68c2ac"
      ),
      assessment_forward = list(
        path = file.path(data_root, "frozen/final_pins/site_ranking_forward.rds"),
        sha256 = "2fabc8d6e888eef58e4aef3b94f19bc0119f9a9c7ac3443ecbf8bf6a94056ba5"
      ),
      # Explicit frozen coefficients for replaying all candidate-site ranks,
      # including never-dived sites, without refitting the forward models.
      assessment_forward_coefficients = list(
        path = file.path(data_root, "frozen/final_pins/site_ranking_forward_coefficients.csv"),
        sha256 = "a82524e8309b55f14a4acbc2ba303be2fe2e2bd74e47354a509ec9a77ce6924b"
      ),
      # ADRIA snapshot (21 October report folders, their metadata-listed run
      # files, and the 15 October runs below), extracted to cache/adria.
      adria_snapshot = list(
        path = file.path(data_root, "frozen/adria_snapshot_20261021.zip"),
        sha256 = "3165dd1e4104336c2fbe8b8462dea4a5fb5189569822a9036814e230acdd3807"
      ),
      # Metacommunity reporting snapshot, 15 October 2026. Archived run files;
      # these pins do not select or promote a biological configuration.
      mc_candidates_candidates_audit = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_48_candidates_1991_v2/candidates_audit.csv"),
        sha256 = "fba377b700c63f2526f50e1a886086455b3337cf61ee1b08a75bafc6394b7cf4"
      ),
      mc_candidates_candidates_audit_json = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_48_candidates_1991_v2/candidates_audit.json"),
        sha256 = "73fce61126f3b459be215b758100b9503ab6da10817130302ba60d3b9abdb52e"
      ),
      mc_candidates_candidates_replicates = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_48_candidates_1991_v2/candidates_replicates.csv"),
        sha256 = "06261c108c8e5ada5ee535e1f429b40393675c245651d5e646b1f43baae1153b"
      ),
      mc_candidates_trajectories = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_48_candidates_1991_v2/trajectories.csv"),
        sha256 = "a65e73532586c1142fcd5b643ee977907cc8f77a976127b2f8a7616068cd000b"
      ),
      mc_culling_culling_audit = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_42_culling_1991_v1/culling_audit.csv"),
        sha256 = "991320244274b8092391c61e577bf7ffdbfef3e4f59c2cd47ca920a2a9bc59c4"
      ),
      mc_culling_culling_removals = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261014T_42_culling_1991_v1/culling_removals.csv"),
        sha256 = "dba0f86f1decfc623b4d3d00bd50547c0f055b447c34e08fc26b90034a025496"
      ),
      mc_original_trajectories = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_08_chl_survival_owen_global_2018_2023_1991_v1/trajectories.csv"),
        sha256 = "b0f8c7f334cf5c6514fae8d385b9d64c21f1c70269f70b1cfd2969437c1d798c"
      ),
      mc_original_metadata = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_08_chl_survival_owen_global_2018_2023_1991_v1/metadata.toml"),
        sha256 = "ce849387524bd2fab62f27e7a584929f5410065f722e645491a08610cdd15113"
      ),
      mc_corrected_trajectories = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_09_chl_survival_owen_global_2018_2023_corrected_1991_v1/trajectories.csv"),
        sha256 = "c00edaaa84a7354c43300a50a96249e0fc1b0574ea36d36e4cc3cd14f67b4883"
      ),
      mc_corrected_metadata = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_09_chl_survival_owen_global_2018_2023_corrected_1991_v1/metadata.toml"),
        sha256 = "9e09ba1a6d07bd6dd6f3084aab3d22d8d44f3a19e1a13600fd5eeb119c16e56f"
      ),
      mc_original_score_detectability_scores = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_10_rescore_chl_survival_original/detectability_scores.csv"),
        sha256 = "d39b61af63846a3dca2f5c2bc3abdfdd97f474222396f72b213f5a2c4c504892"
      ),
      mc_corrected_score_detectability_scores = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_12_rescore_chl_survival_corrected/detectability_scores.csv"),
        sha256 = "8f46320e10f5e6b0692d7c8f7a25a8bddc603f0b9c584b1c36bd7b7bd0e7ae71"
      ),
      mc_original_gate_gate_g2prime = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_11_gate_chl_survival_original/gate_g2prime.csv"),
        sha256 = "b3b4a44e29941aa35871019a8856f6bcf132a41baf85be2295e4d2511c517879"
      ),
      mc_corrected_gate_gate_g2prime = list(
        path = file.path(adria_dir, "sandbox/calibration/runs/20261015T_13_gate_chl_survival_corrected/gate_g2prime.csv"),
        sha256 = "5cd7dc7b207ef83bcaf36e1760ad7a12f64c55140d364d5ca204c1748772bbad"
      ),
      # The 15 October ADRIA observations (COTSMod-Calibration archive); the
      # 21 October snapshot carries the later version.
      mc_observations = list(
        path = file.path(data_root, "frozen/cotsmod/reef_cots_20261015.csv"),
        sha256 = "0d8871dd90a5e0f6f883fbd22a4c92d0f036d85f7e2dd484197ee7f8ffeeaef5"
      ),
      predictor_stack_clean = list(
        path = file.path(data_root, "predictors/predictors_clean_12layer.tif"),
        sha256 = "dd9e201242f3c367357fcfe911159cf1baeff20782f12924289d687691ba2a8e"
      ),
      predictor_stack_rg = list(
        path = file.path(data_root, "predictors/predictors_terra_30m_full_extended.tif"),
        sha256 = "3bc1c1b4d4939f45a3043c2a083e1e9a908a9e9e563d8ab3452073a5e41085bb"
      ),
      geomorphic = list(
        path = file.path(data_root, "raw/geomorphic/GBR10 GBRMP Geomorphic.tif"),
        sha256 = "291627f0c15d4ece1910149abd915b0926bd8fdf4d436ba2f0b91435f1f88646"
      ),
      reef_features = list(
        path = file.path(data_root, "raw/reef_features/Great_Barrier_Reef_Features.gpkg"),
        sha256 = "1bc36b741064e106fd46a2a51aeb2a490e3af122f4041ca9824afbae2ac891b4"
      ),
      legacy_clean_model = list(
        path = file.path(data_root, "frozen/legacy_sdm/fitted_model_clean_20260820_1041.rds"),
        sha256 = "2943dc9c21b15d5a2f7e2871ac5816b06634591d8e49f1d333079f7f58388d93"
      ),
      legacy_clean_raster = list(
        path = file.path(data_root, "frozen/legacy_sdm/COTS_prob_0.02_cpue_year2026_clean_20260820_1041.tif"),
        sha256 = "cd75e8997ffacaa2b540012464dcc26b1be9680aa07d337d3803a9fbece6ee9f"
      ),
      legacy_clean_metrics = list(
        path = file.path(data_root, "frozen/legacy_sdm/model_performance_metrics_clean_20260820_1041.rds"),
        sha256 = "547ef4f1f800d7a487d968499d5092b97bc972268b53b6d1b1753dd5973d5aad"
      ),
      legacy_rg_model = list(
        path = file.path(data_root, "frozen/legacy_sdm/fitted_model_withRG_20260820_1217.rds"),
        sha256 = "a88177cced079c7b5c1d0b8e14dd71841d7ffb0520eb2ea9cb20f5a26c1164e1"
      ),
      legacy_rg_metrics = list(
        path = file.path(data_root, "frozen/legacy_sdm/model_performance_metrics_withRG_20260820_1217.rds"),
        sha256 = "4f517ee99a5a6b36896d5152feb15c0f753844b1a37f00c84fbad8d3547da9c1"
      ),
      hmsc_enhanced_joint = list(
        path = file.path(data_root, "frozen/hmsc_v4/enhanced_joint_fit_data_120m.rds"),
        sha256 = "168078eb35d92d481c00540b16ecf0a7f925433b4b6c7c24c8b0deed32e31ec4"
      ),
      hmsc_clean_joint = list(
        path = file.path(data_root, "frozen/hmsc_v4/clean_joint_fit_data_120m.rds"),
        sha256 = "ad70a28fbc26dfe1cc54124155dc2a6617430fb0e3730555c95543de9a83b876"
      ),
      hmsc_clean_native_joint = list(
        path = file.path(data_root, "frozen/hmsc_v4/clean_native_joint_fit_data_120m.rds"),
        sha256 = "8e4527272b5e93cd3519e9801bf372bccee789981b0e904177c857026dc6e11e"
      ),
      hmsc_reference_cells = list(
        path = file.path(data_root, "frozen/hmsc_v4/corrected_cell_units_120m.rds"),
        sha256 = "c66ce09757ef52c52660d5a72e5b408af0d1a49f140c223a058a6422dbb388e4"
      ),
      # Manta tows (evidence class, active reef-year) and their 120 m footprint
      # links; used only for the independent cross-layer check in the figures.
      # Current season update (38, tag below): rebuilt from season_workbook.
      # The frozen 29 May input stays pinned as manta_tows_frozen_20260529.
      manta_tows = list(
        path = file.path(final_dir, "cache/season_update", paste0("manta_tows_", season_tag, ".rds")),
        sha256 = "c92d06aea0eaa4abb64fa9423a48dc4a79cb77ad4074c71aa6a3732938e92d88"
      ),
      manta_tows_frozen_20260529 = list(
        path = file.path(data_root, "frozen/hmsc_v4/manta_footprints_120m.rds"),
        sha256 = "34079b26740473ec3a901547980b06e858d8da8417cd478e002e09d4e4e14154"
      ),
      # Manta sheet of the CSIRO workbook. The footprint tows above are its rows
      # (visit_id = file||row); read only for the tow coral cover codes (24).
      manta_workbook_zip = list(
        path = file.path(data_root, "raw/cull_manta/260529-COTS-Manta-Cull-RHIS-Lawrence-CSIRO.xlsx.zip"),
        sha256 = "784d75d960b0874731e5ecd0d1ea34b0bb7b31dc872f6f8f7cdfa35d903013a4"
      ),
      # Season update (38): the newer program workbook, 22 Feb 2002 - 11 Oct
      # 2026 (AIMS export, placed in the store 26 October 2026). Same sheets
      # and columns as the frozen CSIRO export. 38 rebuilds the dive and tow
      # inputs (assessment_dives, manta_tows, footprint_links) from it.
      season_workbook = list(
        path = file.path(data_root, "raw/cull_manta/2026-COTS-Cull-Manta-RHIS-AIMS-Matthews.xlsx"),
        sha256 = "8452083eb8154630d5d3a1324a20b6c78f04318f2d81fb789b54fed4ae5f344a"
      ),
      manta_workbook = list(
        path = file.path(final_dir, "cache/unpacked/manta_workbook/260529-COTS-Manta-Cull-RHIS-Lawrence-CSIRO.xlsx"),
        sha256 = "950f5296f6bf206bb95e16fe0e5fa391bfa8f6cf4065988ecc9d022164109b04"
      ),
      # Designated cull sites (one polygon per site, one KML layer per reef),
      # including sites that have never been dived.
      cull_sites_kmz = list(
        path = file.path(data_root, "raw/cull_sites/Eotr_CotsCullSites_2025_11_19_1_58_PM_1.kmz"),
        sha256 = "9ff89578a76a2220009c5250b8965a1eac4640be197f01c7d05d051790d8c3b2"
      ),
      # GBR-wide reef outbreak probability (Stewart et al. hybrid model), one
      # row per reef and target year. The 2026 file is a one-year-ahead
      # forecast; the 1991-2025 file holds hindcasts (probably in-sample).
      # Reef-level density only, for the density-aware classes (20b).
      reef_forecast_2026 = list(
        path = file.path(data_root, "raw/reef_forecast/gbrPreds2026Adj_20262408.csv"),
        sha256 = "66fb80ace6188ad559e55ad4a65dfc6d1176d1a7d635baf454d6ec59c9541480"
      ),
      reef_forecast_hindcast = list(
        path = file.path(data_root, "raw/reef_forecast/gbrPredsAdj_20262408.csv"),
        sha256 = "3de391611addd2d19cdd4012078d0073de463e5bc3146cf4512b76c01ddebde8"
      ),
      # Current season update (38, tag below): rebuilt from season_workbook.
      # The frozen 29 May input stays pinned as footprint_links_frozen_20260529.
      footprint_links = list(
        path = file.path(final_dir, "cache/season_update", paste0("footprint_links_", season_tag, ".rds")),
        sha256 = "122c5adddd72cc75457d37b5f939f0e6d74287cd67d3952ed0bee607816add7b"
      ),
      footprint_links_frozen_20260529 = list(
        path = file.path(data_root, "frozen/hmsc_v3/footprint_links_120m.rds"),
        sha256 = "8aad8b68a79b5b8d8ab67357037e04ae7cb008e68a3cea0c10be5b7d9a8c61dd"
      ),
      # Fine-scale larval connectivity (O. Stewart, QUT, 21 December 2026):
      # unweighted mean of the 120 release-time matrices of the 2022-23
      # spawning season, rows = source sub-reef, columns = destination, in
      # indexV2 order of the sub-reef shapefile below. Values are in percent
      # (rows sum to 0.5-10.8; /100 reproduces Owen's out- and in-strength
      # maps). Read by 43.
      connectivity_matrix = list(
        path = file.path(data_root, "raw/fine_scale_connectivity/conMatFngbrTc9(in).csv"),
        sha256 = "be1462285751d29bc55f0c3dca4edcb59eba1a3a90a39bb5eb786b2a50e1efb5"
      ),
      # The 2,895 sub-reef sites (indexV2) of the matrix; LL and UTM (zone 55S)
      # shapefiles, unpacked to cache/unpacked/fngbr_subreefs.
      connectivity_subreefs_zip = list(
        path = file.path(data_root, "raw/fine_scale_connectivity/farNorthGbrSubreefsV2.zip"),
        sha256 = "8c7dba0996a6cfcd15543be290bcf3618534cf3552adc0da1c13248064a03e4d"
      )
    ),

    # Fine-scale connectivity appraisal (43). One season's matrix; every
    # metric is descriptive. Production per site = area x reef 2022-23 outbreak
    # probability (manta density as sensitivity); communities use constant density.
    connectivity = list(
      matrix_scale = 0.01,                   # file is in percent
      spawn_window = as.Date(c("2022-06-01", "2023-05-31")),  # tows describing the 2022-23 spawners
      settle_years = 2024:2026,              # dives 1.5-3.5 years after settlement
      bin_km = 5,                            # along-shelf bins for the edge-truncation estimate
      infomap_runs = 200,                    # perturbed matrices for community stability
      core_gammas = c(1.2, 1.3, 1.4),        # resolutions where full partitions lose stability; cores from their averaged co-assignment
      core_co = 0.6,                         # min mean co-assignment of a core member with the rest of its core
      min_core_reefs = 5,                    # smallest core reported
      profile_runs = 25,                     # perturbed runs per gamma in the resolution scan
      site_scan_gammas = seq(0.6, 2, by = 0.2),  # site-level resolution scan
      site_profile_runs = 5,                 # perturbed runs per gamma in the site scan (each run ~10 s)
      site_runs = 30,                        # perturbed runs for site-level groups and per core gamma
      site_null_runs = 10,                   # perturbed distance-only runs per core gamma
      site_core_gammas = c(1.4, 1.6, 1.8),   # site-level resolutions where partitions lose stability (scan, 22 Dec)
      min_core_sites = 20,                   # smallest site-level core reported
      perturb_cv = 1,                        # lognormal noise on each link (between-release scale)
      min_reef_sites = 5,                    # reefs with fewer sites skip within-reef summaries
      prior_tows = 10,                       # shrinkage of towed reef density toward the hindcast-calibrated value
      bootstrap = 1000
    ),

    legacy = list(
      predict_year = 2026L,
      cpue_threshold = 0.02,
      # Layer names the RG workflow was trained with (fit_predict_cots_sdm.R).
      rg_layer_names = c(
        "BPI", "EAST", "HCU", "NORTH", "SLO", "SVF", "VCU", "VRM", "DEM",
        "AhyaD", "Aspat", "Aten",
        "RG_bathy", "RG_slope", "RG_turbid", "RG_waves_Hs", "RG_waves_Tp"
      )
    ),

    hmsc = list(
      support_m = 120L,
      target_response = "cull_high_density",
      # Fallback priority: first component with a complete predictor set wins.
      components = c("enhanced_joint", "clean_joint", "clean_native_joint"),
      production = list(samples = 1000L, thin = 30L, transient = 5000L, chains = 4L),
      seed = 20261001L,
      gates = list(min_ess = 400, max_psrf_upper = 1.1),
      posterior_draws_for_maps = 400L
    ),

    # History kernel + habitat blend. Fixed before the forward validation was
    # run (09b); it beat the nested per-year selection overall and where
    # history is sparse, so it is the deployed setting.
    history = list(sigma_m = 500, tau_years = Inf, kappa = 2),

    # Operational efficiency scenarios (12). Cost rate as used in the earlier
    # validation report (SDM_Validation_Report.qmd); hours are reported too.
    operations = list(
      diver_hour_cost_aud = 950,
      keep_fractions = c(1, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3),
      headline_keep = 0.6,
      random_reps = 200L,
      bootstrap_reps = 200L
    ),

    # Cull-site ranking for the next season (20). Chosen from the forward test
    # (19): cull-trained habitat rank + previous-season evidence; the manta
    # ensemble and "both ranks" variants performed the same, and training on
    # all earlier seasons matched the last 5 and beat the last 3.
    ranking_candidates = list(
      half_life_days = 90,
      habitat_quantile = 0.90,
      bootstrap_reps = 500L,
      evaluation_years = 2019:2026,
      recent_years = 2024:2026
    ),
    site_ranking = list(
      target_season = 2027L,
      habitat = "cull",               # cull | ensemble | both
      forward_window = "all",         # column in 19's results that matches
      training_years = c(2019L, 2026L),
      # Calendar 2026 holds only Jan-May, so "last season" for 2027 is the
      # most recent 12 months of dives and tows.
      # Evidence end of the current product: the last record of season_workbook
      # (season update 21 December 2026; delivered version 2026-05-31, archived
      # in outputs/site_ranking/archive/ and the store's products/site_ranking/archive/).
      evidence_end = as.Date("2026-10-11"),
      evidence_days = 365L,
      kernel_sigma_m = 300,
      # Priority classes by share of the reef's designated sites, from the top;
      # the last class (E) takes the rest. C/D split 50-80 % so A-C (top 66 %)
      # is the dive-rule setting in the protocol (35).
      priority_breaks = c(A = 0.2, B = 0.5, C = 0.66, D = 0.8),
      # Density-aware classes (20b): the same breaks become fixed cut-offs on
      # P(problematic dive), calibrated over the reef-years culled in these
      # seasons, so reefs with fewer COTS get fewer A-C sites.
      density_calibration_years = c(2019L, 2026L),
      density_forecast_lag = 1L        # forecast for T - 1 informs season T
    ),

    # Season update (38-39). tag names the rebuilt inputs and products;
    # frozen_end is the evidence end of the delivered 2027 products.
    season_update = list(
      tag = season_tag,
      previous_end = as.Date("2026-05-31")   # evidence end of the archived version 39 compares against
    ),

    figures = list(
      # Four-reef comparison panels (fig02, fig02b, fig10): GBR reef-feature
      # LABEL_IDs, north to south.
      four_reefs = c(
        eyrie = "14-118",
        batt = "16-029",
        broadhurst = "18-100a",
        lady_musgrave = "23-082a"
      ),
      # Optional display windows (MGA55 m). Lady Musgrave's reef polygon
      # includes a large western platform; the window shows the ring reef
      # around the island. Percentiles are still ranked over the whole polygon.
      four_reef_windows = list(
        lady_musgrave = c(xmin = 1048300, ymin = 7343800, xmax = 1054100, ymax = 7348700)
      )
    )
  )
}

input_path <- function(cfg, name) {
  entry <- cfg$inputs[[name]]
  if (is.null(entry)) stop("Unknown input: ", name)
  entry$path
}

# Verify a frozen input's checksum (skipped for the multi-GB stacks unless
# full = TRUE; 00_check_inputs.R verifies everything).
checked_input <- function(cfg, name, full = FALSE) {
  entry <- cfg$inputs[[name]]
  large <- file.exists(entry$path) && file.info(entry$path)$size > 1e9
  verify_frozen_input(entry$path, if (large && !full) NA_character_ else entry$sha256)
}
