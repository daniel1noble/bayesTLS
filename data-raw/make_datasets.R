# Build the analysis-ready case-study datasets shipped with bayesTLS from the
# raw CSVs in inst/extdata/. The CSVs are the canonical raw source; this script
# documents the (light) cleaning that turns each into the model-ready frame, and
# writes data/<name>.rda via usethis::use_data().
#
# Run from the package root:  Rscript data-raw/make_datasets.R
#
# Datasets created: snowgum_psii, dsuzukii, zebrafish_o2, aphid_tdt.
# Documented in R/data.R. (Earlier unpublished case studies were removed from the
# distributed package.)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# Resolve a raw file: prefer the in-tree inst/extdata (when running pre-install),
# fall back to the installed package location.
ext <- function(f) {
  p <- file.path("inst", "extdata", f)
  if (file.exists(p)) p else system.file("extdata", f, package = "bayesTLS")
}

## 1. Snow gum leaf — PSII functional impairment (continuous proportion) -----
# Arnold et al. (2026) preprint (bioRxiv 10.64898/2026.04.09.717599), Experiment 1
# (light vs dark recovery), snow gum (Eucalyptus pauciflora) slice. ~1 cm^2 leaf
# sections were heat-treated in a water bath under sub-saturating light (Temp 30-56 C
# x Time 5-120 min), then left for 90 min in moderate light OR in darkness post-heat
# (`Recovery_cond`), before a final Fv/Fm 16-24 h later. Response is retained PSII
# function, the ratio of post- to pre-heat Fv/Fm, recomputed here from the raw
# final/initial Fv/Fm so it is exact rather than the rounded raw column.
#
# The raw file holds Fv/Fm values that P. A. Arnold re-extracted in December 2026
# from the original Maxi-Imaging-PAM image files with fvfmR 1.0.0 (CRAN, running
# fvfmPy 1.1.0), which reads Fo and Fm for each leaf section. They replace the
# ImagingWin export in the authors' public repository (github.com/pieterarnold/
# TLS_FvFm, Data/Exp1_wide.csv; MIT licence; Zenodo 10.5281/zenodo.21403347).
# ImagingWin reports Fv/Fm as 0 whenever a section's fluorescence is too dim,
# whatever its real Fv/Fm (up to 0.41 here), and it never exported the initial
# images of one batch (day 2, 35 C x 5 min). Dead tissue gives fvfmR values between
# about -0.2 and +0.1, noise around zero, so every final Fv/Fm below 0.1 is stored
# as 0 (below the detection limit). 408 rows: 6 trees x 2 recovery treatments x 34
# heat runs.
#
# `Plant_rep` indexes the 6 replicate mature trees; `Measurement_Day` the two assay
# days. Light cleaning only: drop the constant `Species` column, recompute
# `fvfm_prop` from raw final/initial Fv/Fm, type the grouping factors. Five rows
# have post/pre Fv/Fm marginally above 1 (up to 1.031) where a leaf measured
# slightly higher after heat than before. Retained function cannot exceed 1, so
# their `fvfm_prop` is capped at 1, as the authors do in their own analysis. They
# are kept: dropping them would remove high readings at low doses only. With an
# upper detection limit (for example `detection_limit = list(upper = 0.99)` in
# standardize_data()) such readings are right-censored rather than taken as exact.
# All rows kept (before bayesTLS 1.4.0 the ImagingWin values were shipped and the
# rows above 1 dropped, leaving 394).
snowgum_psii <- read_csv(ext("data_function_PSII_TDT_snowgum.csv"),
                         show_col_types = FALSE) |>
  dplyr::transmute(
    Temp            = as.numeric(Temp),        # assay temperature (degrees C)
    Time            = as.numeric(Time),        # exposure duration (minutes)
    recovery        = factor(Recovery_cond,
                             levels = c("Dark", "Light")),  # post-heat light
    plant           = factor(Plant_rep,
                             levels = sort(unique(Plant_rep))),  # 6 trees
    meas_day        = factor(Measurement_Day,
                             levels = sort(unique(Measurement_Day))),  # 2 days
    initial_fvfm    = as.numeric(initial_fvfm),
    final_fvfm      = as.numeric(final_fvfm),
    fvfm_prop       = pmin(as.numeric(final_fvfm) / as.numeric(initial_fvfm), 1)  # 5 rows capped at 1
  ) |>
  as.data.frame()

## 2. Drosophila suzukii — multi-trait TDT, per individual -------------------
# Ørsted et al. (2024) open data (CC BY 4.0; Zenodo 10.5281/zenodo.10602268),
# long-format "all_data_long_R3.csv": one row per fly, three thermal-tolerance
# endpoints in a single frame — mortality (`dead`, aggregate to counts), heat
# coma (`t_coma`, a time-to-event; NA where no coma was recorded), and
# reproductive productivity (`prod`, offspring/female/day). Light cleaning only:
# fix column types and order; no rows dropped.
dsuzukii <- read_csv(ext("data_multitrait_TDT_drosophila_suzukii.csv"),
                     show_col_types = FALSE) |>
  dplyr::transmute(
    id     = as.character(id),
    temp   = as.numeric(temp),       # assay temperature (degrees C)
    lvl    = as.numeric(lvl),        # exposure as % of estimated median t_coma
    time   = as.numeric(time),       # exposure duration (minutes)
    sex    = factor(sex, levels = c("F", "M")),
    rep    = as.integer(rep),        # replicate vial within a temp x lvl x sex cell
    prod   = as.numeric(prod),       # offspring / female / day
    dead   = as.integer(dead),       # 1 = died, 0 = survived
    t_coma = as.numeric(t_coma)      # time to heat coma (minutes); NA if none recorded
  ) |>
  as.data.frame()

## 3. Zebrafish larvae — lethal TDT across an oxygen gradient (counts) --------
# Saruhashi et al. (2026) open data (CC BY 4.0; Zenodo 10.5281/zenodo.20075355),
# "Upper thermal limit" sheet. Survival of diploid/triploid larvae assayed at
# 26/38/39/40 C for 3.8-240 min under three oxygen treatments. The categorical
# moderator is `Treatment` (hypoxia/normoxia/hyperoxia); `O` is the nominal % air
# saturation it targets (25/100/225) and `oxygen` is the MEASURED saturation, both
# carried through for reference. `T` is the target assay temperature, `temperature`
# the measured one. Light cleaning only: relabel ploidy, type columns, no rows
# dropped. Full design (all ploidy x oxygen x temp incl. the 26 C control).
zebrafish_o2 <- read_csv(ext("data_lethal_TDT_zebrafish_oxygen.csv"),
                         show_col_types = FALSE) |>
  dplyr::rename(o2_measured = oxygen) |>      # raw measured % air saturation
  dplyr::transmute(
    cohort        = as.character(Cohort),
    ploidy        = factor(Ploidy, levels = c(2, 3),
                           labels = c("diploid", "triploid")),
    oxygen        = factor(Treatment,
                           levels = c("hypoxia", "normoxia", "hyperoxia")),
    o2_nominal    = as.integer(O),            # nominal % air saturation (25/100/225)
    o2_measured   = as.numeric(o2_measured),  # measured % air saturation
    temp          = as.numeric(T),            # target assay temperature (C)
    temp_measured = as.numeric(temperature),  # measured assay temperature (C)
    duration_min  = as.numeric(time),         # exposure duration (minutes)
    n_total       = as.integer(total),
    n_surv        = as.integer(survival)
  ) |>
  as.data.frame()

## 4. Cereal aphids — lethal TDT, three species x three ages (counts) ---------
# Li et al. (2023) open data (CC0; Dryad 10.5061/dryad.mcvdnck4j), surv.txt.
# Survival of three aphid species at three ages across a heat branch (34-40 C)
# and a cold branch (-11 to -3 C); `branch` flags which. Species codes are
# relabelled (MD/SA/RP; the README's "SD" is a typo for the data's SA). Light
# cleaning only: relabel, type, derive `branch`; no rows dropped. Full design.
aphid_tdt <- read_csv(ext("data_lethal_TDT_aphid.csv"), show_col_types = FALSE) |>
  dplyr::transmute(
    species      = factor(dplyr::recode(spec, MD = "M_dirhodum",
                                        SA = "S_avenae", RP = "R_padi"),
                          levels = c("M_dirhodum", "S_avenae", "R_padi")),
    age          = factor(age, levels = c(2, 6, 12)),
    branch       = factor(ifelse(temp >= 0, "heat", "cold"),
                          levels = c("heat", "cold")),
    temp         = as.numeric(temp),          # assay temperature (C)
    duration_min = as.numeric(dur),           # exposure duration (minutes)
    n_total      = as.integer(total),
    n_surv       = as.integer(surv)
  ) |>
  as.data.frame()

usethis::use_data(snowgum_psii, dsuzukii, zebrafish_o2, aphid_tdt,
                  overwrite = TRUE)
