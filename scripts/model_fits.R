# Model fits (output/models/<name>.rds) that ms/ms.qmd and ms/supplement.qmd read and that git does
# not track. This is the single list of fits on OSF: scripts/osf_publish.R uploads exactly these
# (models.zip) and scripts/fetch_artifacts.R checks for them. Add a fit here when a document starts
# reading it, and run scripts/check_model_fits.R to compare the list with the documents. Three small
# tutorial fits the supplement also reads are tracked by git instead (sim_4pl_binomial_v2,
# sim_4pl_betabinomial_v2 and sim_4pl_ext_betabin_DEFAULT_strong_v1). Fits the documents do not read
# do not belong in output/models (archive them in output/models_archive).
MODEL_FITS <- c(
  "aphid_species", "aphid_species_age",
  "fit_dsuzukii_coma_4pl", "fit_dsuzukii_coma_linear",
  "fit_dsuzukii_mortality_4pl_F", "fit_dsuzukii_mortality_4pl_M",
  "fit_dsuzukii_mortality_sex_direct", "fit_dsuzukii_mortality_sex_joint",
  "fit_dsuzukii_prod_hurdle_gamma", "fit_dsuzukii_prod_hurdle_lognormal",
  "fit_leaf_recovery_4pl_cens", "fit_leaf_recovery_4pl_cens_run_array",
  "sim_4pl_direct", "zf_oxygen_normhyper", "zf_oxygen_tank", "zf_oxygen_tank_bothdays",
  # alternative dose-response curves (supplement curve-comparison section)
  paste0(rep(c("zf_oxygen_tank", "aphid_species",
               "fit_dsuzukii_mortality_4pl_F", "fit_dsuzukii_mortality_4pl_M",
               "fit_leaf_recovery_4pl_cens_run_array"), each = 3),
         c("_lognormal", "_weibull1", "_weibull2")),
  # prior-sensitivity refits (supplement prior-sensitivity section)
  paste0(rep(c("zf_oxygen_tank", "aphid_species"), each = 2), c("_prior_weak", "_prior_strong")),
  paste0("zf_oxygen_tank", c("_prior_sdweak", "_prior_sdstrong")),   # tank SD prior halved/doubled
  # 2PL refits with both asymptotes fixed at 0 and 1 (supplement 2PL comparison)
  paste0(c("zf_oxygen_tank", "aphid_species", "fit_dsuzukii_mortality_4pl_F",
           "fit_dsuzukii_mortality_4pl_M", "fit_leaf_recovery_4pl_cens_run_array"), "_fixed01"),
  # sublethal fly 4PLs behind manuscript Figure 6 (supplement Section 10)
  "fit_dsuzukii_coma_4pl_temp", "fit_dsuzukii_coma_4pl_tempsex",
  "fit_dsuzukii_fertility_4pl", "fit_dsuzukii_fertility_4pl_temp", "fit_dsuzukii_fertility_4pl_tempsex",
  # robustness checks added 2026-11-29: zebrafish tank model with a clutch term (supplement 6.3) and
  # fly mortality models with an assay-temperature term (supplement 9.6)
  "zf_oxygen_tank_clutch",
  "fit_dsuzukii_mortality_sex_direct_temp", "fit_dsuzukii_mortality_sex_direct_tempsex",
  "fit_dsuzukii_mortality_4pl_F_temp", "fit_dsuzukii_mortality_4pl_M_temp",
  # snow gum sensitivity refits added 2026-12-15 (supplement Section 8): simpler terms
  # for the asymptotes and steepness (low, up and k)
  paste0("fit_leaf_recovery_4pl_", c("shape_recovery", "shape_shared"))
)
