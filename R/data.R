# Documentation for the case-study datasets shipped with bayesTLS.
# The datasets are built from the raw CSVs in inst/extdata/ by
# data-raw/make_datasets.R. Each is analysis-ready for the workflow
# standardize_data() -> fit_4pl() -> tls().

#' Snow gum leaf PSII functional-impairment thermal-tolerance data
#'
#' Chlorophyll-fluorescence (\eqn{F_v/F_m}) measurements on excised snow gum
#' (\emph{Eucalyptus pauciflora}) leaf sections before and 16--24 h after heat
#' exposure, from Experiment 1 (post-heat light vs dark recovery) of Arnold et al.
#' (2026). Short branches were cut from six mature trees grown outdoors in
#' Canberra, ACT. Leaf sections of about 1 cm\eqn{^2} were dark-adapted, given an
#' initial \eqn{F_v/F_m}, then submerged in a temperature-controlled water bath
#' under sub-saturating light across a grid of assay temperatures (30--56 degrees
#' C) and exposure durations (5--120 min). After heat, half of the sections were
#' held for 90 min in moderate light (about 700 \eqn{\mu}mol m\eqn{^{-2}}
#' s\eqn{^{-1}}) and then in darkness (\code{recovery = "Light"}), and the other
#' half went straight into darkness (\code{recovery = "Dark"}). A final
#' \eqn{F_v/F_m} was taken 16--24 h later. Both readings were taken with a
#' Maxi-Imaging-PAM (Heinz Walz GmbH, Effeltrich, Germany). The values were
#' extracted from the original image files with fvfmR, which reads the minimum
#' and maximum fluorescence (\eqn{F_o}, \eqn{F_m}) of each leaf section and
#' calculates \eqn{F_v/F_m} from them (see Source). The response
#' is the continuous proportion \code{fvfm_prop} (post/pre ratio), modelled with
#' a Beta likelihood. This is the model-ready frame for the leaf PSII case study
#' (sublethal, continuous-proportion endpoint). The light/dark contrast is a
#' two-group categorical moderator. Arnold et al. (2026) report that post-heat
#' light lowered the derived thermal-load-sensitivity metrics, including both
#' CTmax and z.
#'
#' The design is a split plot. Each heat run (one \code{Temp} x \code{Time}
#' combination on one \code{meas_day}; 34 runs) heated one array of 48 leaf
#' sections, which held all four species of the experiment. After heating, the
#' array was cut in half. One half recovered in the light and the other in the
#' dark. Each half held one snow gum section from each of the six trees, each
#' tree at a fixed position. The recovery treatment was therefore applied to
#' half-arrays, so the half-array, not the leaf section, is the unit of
#' replication for the light/dark contrast. The light half always held positions
#' 1--24 of the array and the dark half positions 25--48, so an effect of
#' position on the array cannot be separated from the light effect. Run and
#' half-array labels can be built from \code{Temp}, \code{Time},
#' \code{meas_day} and \code{recovery} (see the example).
#'
#' Five rows have post/pre \eqn{F_v/F_m} marginally above 1 (up to 1.03), where
#' a leaf measured slightly higher after heat than before. Retained function
#' cannot exceed 1, so their \code{fvfm_prop} is capped at 1. Before bayesTLS
#' 1.4.0 the package shipped the values exported by the instrument software
#' (ImagingWin) and dropped the rows above 1, leaving 394.
#'
#' @format A data frame with 408 rows and 8 variables:
#' \describe{
#'   \item{Temp}{Assay temperature (degrees C); 30, 35, 40, 44, 48, 52, 56.}
#'   \item{Time}{Exposure duration (minutes); 5, 15, 30, 60, 120.}
#'   \item{recovery}{Post-heat recovery light condition: \code{"Dark"} (darkness
#'         immediately after heat) or \code{"Light"} (90 min moderate light
#'         post-heat, then darkness). A two-level moderator.}
#'   \item{plant}{Replicate mature tree (factor, 6 levels); the natural random-effect
#'         grouping.}
#'   \item{meas_day}{Assay day (factor, 2 levels). Two levels only, so a poor
#'         random-effect grouping; better treated as fixed or omitted.}
#'   \item{initial_fvfm}{\eqn{F_v/F_m} measured before heat exposure.}
#'   \item{final_fvfm}{\eqn{F_v/F_m} measured 16--24 h after heat exposure.}
#'   \item{fvfm_prop}{Retained PSII function, \code{final_fvfm / initial_fvfm}
#'         capped at 1 (a proportion in the unit interval; 0 indicates complete
#'         loss of measurable PSII function).}
#' }
#' The 88 zero readings are final \eqn{F_v/F_m} values below 0.1, the
#' detection limit. Dead tissue gives fvfmR values between about -0.2 and +0.1,
#' which is noise around zero, so readings below 0.1 are stored as 0. On the
#' proportion scale the limit is \code{0.1 / initial_fvfm} for each row
#' (0.116--0.130 here). Readings at or above 0.99, including the five capped at
#' 1, can be treated as right-censored.
#' \code{standardize_data(detection_limit = )} does both (see the example),
#' instead of clamping zeros and ones to values just inside the unit interval.
#' @source Study: Arnold PA, Harris RJ, Aitken SM, Hoek MM, Cook AM, Leigh A,
#'   Nicotra AB (2026) Towards a standard approach to investigating the thermal
#'   load sensitivity of photosystem II via chlorophyll fluorescence. bioRxiv
#'   \doi{10.64898/2026.04.09.717599}. Data: Experiment 1, species
#'   \code{"Euc"}, re-extracted by P. A. Arnold in December 2026 from the
#'   original image files with fvfmR 1.0.0 (running fvfmPy 1.1.0). The values
#'   exported with the instrument software (ImagingWin) are in the authors'
#'   public data and code repository
#'   (\url{https://github.com/pieterarnold/TLS_FvFm}, file
#'   \code{Data/Exp1_wide.csv}, archived as \doi{10.5281/zenodo.21403347}; MIT
#'   licence, Copyright (c) 2026 Pieter Arnold, notice installed as
#'   \code{system.file("COPYRIGHTS", package = "bayesTLS")}). ImagingWin reports
#'   \eqn{F_v/F_m} as 0 whenever a section's fluorescence is too dim, whatever
#'   its real value, and it did not export the initial images of one batch, so
#'   the re-extracted values replace it. Raw file as shipped:
#'   \code{system.file("extdata", "data_function_PSII_TDT_snowgum.csv", package = "bayesTLS")}.
#' @examples
#' sg <- snowgum_psii
#' # The detection limit, a final Fv/Fm of 0.1, on the proportion scale row by row
#' sg$lower_limit <- 0.1 / sg$initial_fvfm
#' std <- standardize_data(sg, temp = "Temp", duration = "Time",
#'                         proportion = "fvfm_prop",
#'                         random_effects = "plant",
#'                         duration_unit = "minutes",
#'                         detection_limit = list(lower = "lower_limit",
#'                                                upper = 0.99))
#' table(std$censored)
#' # Split-plot labels: heat run (whole plot) and half-array (subplot)
#' std$run        <- interaction(std$Temp, std$Time, std$meas_day, drop = TRUE)
#' std$half_array <- interaction(std$Temp, std$Time, std$recovery, std$meas_day,
#'                               drop = TRUE)
"snowgum_psii"

#' Drosophila suzukii multi-trait thermal-tolerance data
#'
#' Per-individual thermal-tolerance assays for the spotted-wing fly
#' (\emph{Drosophila suzukii}), one row per fly, carrying three thermal-tolerance
#' endpoints measured under static heat exposures at 34--38 degrees C:
#' a lethal endpoint (\code{dead}), a sublethal knockdown time-to-event
#' (\code{t_coma}), and a sublethal reproductive endpoint (\code{prod}). The
#' model-ready frame for Case Study 4; aggregate \code{dead} to counts for the
#' beta-binomial lethal fit, or use \code{t_coma} / \code{prod} directly for the
#' sublethal endpoints. \code{lvl} indexes the exposure-duration grid as a
#' percentage of the estimated median time-to-coma from the authors' initial TDT
#' curves; \code{time} is the realised duration in minutes.
#'
#' @format A data frame with 1407 rows and 9 variables:
#' \describe{
#'   \item{id}{Unique individual identifier (\code{temp-lvl-sex-rep}).}
#'   \item{temp}{Assay temperature (degrees C).}
#'   \item{lvl}{Exposure duration as a percentage of the estimated median
#'         time-to-coma from the authors' initial TDT curves.}
#'   \item{time}{Exposure duration (minutes).}
#'   \item{sex}{Sex, a factor with levels \code{F}, \code{M}.}
#'   \item{rep}{Replicate vial within a temperature x lvl x sex cell.}
#'   \item{prod}{Reproductive productivity (offspring per female per day).}
#'   \item{dead}{Mortality indicator: \code{1} = died, \code{0} = survived.}
#'   \item{t_coma}{Time to heat coma (minutes); \code{NA} where no coma was
#'         recorded for that individual.}
#' }
#' @source \enc{Ørsted}{Orsted} M, Willot Q, Olsen AK, Kongsgaard V, Overgaard J
#'   (2024). Data for: Thermal limits of survival and reproduction depend on
#'   stress duration: a case study of \emph{Drosophila suzukii}. Zenodo,
#'   \doi{10.5281/zenodo.10602268} (distributed under CC BY 4.0). Associated
#'   article: \doi{10.1111/ele.14421}. Raw file:
#'   \code{system.file("extdata", "data_multitrait_TDT_drosophila_suzukii.csv", package = "bayesTLS")}.
#' @examples
#' # Lethal endpoint: aggregate per-individual deaths to cell counts, then
#' # standardise for the beta-binomial 4PL.
#' cells <- dplyr::summarise(
#'   dplyr::group_by(dsuzukii, temp, time, sex),
#'   n_total = dplyr::n(), n_dead = sum(dead), .groups = "drop")
#' std <- standardize_data(cells, temp = "temp", duration = "time",
#'                         n_total = "n_total", n_dead = "n_dead",
#'                         random_effects = "sex", duration_unit = "minutes")
"dsuzukii"

#' Zebrafish lethal-TDT data across an oxygen gradient
#'
#' Survival of zebrafish (\emph{Danio rerio}) larvae assayed for upper thermal
#' tolerance under three oxygen treatments, the model-ready frame for the
#' oxygen-gradient case study. Diploid and triploid larvae were held at assay
#' temperatures of 26 (control), 38, 39 and 40 degrees C for 3.8--240 minutes
#' under hypoxia, normoxia or hyperoxia, and scored alive/dead. One row per
#' assay group; \code{oxygen} is the categorical moderator. Fit \code{CTmax} and
#' \code{z} as functions of \code{oxygen} (optionally \code{ploidy}) in one joint
#' 4PL to compare thermal tolerance across the gradient with full posterior
#' uncertainty.
#'
#' @format A data frame with 905 rows and 10 variables:
#' \describe{
#'   \item{cohort}{Larval cohort identifier.}
#'   \item{ploidy}{Ploidy, a factor with levels \code{diploid}, \code{triploid}.}
#'   \item{oxygen}{Oxygen treatment, a factor with levels \code{hypoxia},
#'         \code{normoxia}, \code{hyperoxia} (the modelling moderator).}
#'   \item{o2_nominal}{Nominal oxygen target as percent air saturation
#'         (25 / 100 / 225).}
#'   \item{o2_measured}{Measured oxygen level (percent air saturation).}
#'   \item{temp}{Target assay temperature (degrees C).}
#'   \item{temp_measured}{Measured assay temperature (degrees C).}
#'   \item{duration_min}{Exposure duration (minutes).}
#'   \item{n_total}{Number of larvae in the assay group.}
#'   \item{n_surv}{Number surviving after exposure and recovery.}
#' }
#' @source Saruhashi S, Boerrigter JGJ, Hooymans MHL, Sinclair BJ, Verberk WCEP
#'   (2026). Data and code for: Oxygen availability and oxygen delivery but not
#'   oxidative stress shape heat tolerance in diploid and triploid zebrafish
#'   larvae. Zenodo, \doi{10.5281/zenodo.20075355} (distributed under CC BY 4.0).
#'   Associated article: \emph{Journal of Experimental Biology} 229(10): jeb251548,
#'   \doi{10.1242/jeb.251548}. Raw file:
#'   \code{system.file("extdata", "data_lethal_TDT_zebrafish_oxygen.csv", package = "bayesTLS")}.
#' @examples
#' \dontrun{
#' std <- standardize_data(zebrafish_o2, temp = "temp", duration = "duration_min",
#'                         n_total = "n_total", n_surv = "n_surv",
#'                         duration_unit = "minutes")
#' wf <- fit_4pl(std, ctmax = ~ 0 + oxygen, z = ~ 0 + oxygen, t_ref = 60)
#' tls(wf, by = "oxygen", lethal = TRUE)   # z, CTmax, T_crit per oxygen treatment
#' }
"zebrafish_o2"

#' Cereal-aphid lethal-TDT data, three species across three ages
#'
#' Survival of three cereal-aphid species across a broad range of stressful high
#' and low temperatures, the model-ready frame for the multi-species case study.
#' Aphids of three ages (2, 6, 12 days old) were exposed to a heat branch
#' (34--40 degrees C) or a cold branch (-11 to -3 degrees C) for a range of
#' durations and scored alive/dead after recovery. One row per assay group;
#' \code{branch} flags the heat vs cold series. Subset to one \code{branch} (and
#' typically one \code{age}) and fit \code{CTmax} and \code{z} as functions of
#' \code{species} in one joint 4PL to compare species with full posterior
#' uncertainty.
#'
#' @format A data frame with 3041 rows and 7 variables:
#' \describe{
#'   \item{species}{Species, a factor with levels \code{M_dirhodum}
#'         (\emph{Metopolophium dirhodum}), \code{S_avenae}
#'         (\emph{Sitobion avenae}), \code{R_padi}
#'         (\emph{Rhopalosiphum padi}).}
#'   \item{age}{Age in days, a factor with levels \code{2}, \code{6}, \code{12}.}
#'   \item{branch}{Stress branch, a factor with levels \code{heat}
#'         (34--40 degrees C), \code{cold} (-11 to -3 degrees C).}
#'   \item{temp}{Assay temperature (degrees C).}
#'   \item{duration_min}{Exposure duration (minutes).}
#'   \item{n_total}{Number of aphids treated.}
#'   \item{n_surv}{Number surviving after treatment and recovery.}
#' }
#' @source Li Y-J, Chen S-Y, \enc{Jørgensen}{Jorgensen} LB, Overgaard J, Renault D,
#'   Colinet H, Ma C-S (2023). Data for: Interspecific differences in thermal
#'   tolerance landscape explain aphid community abundance under climate change.
#'   Dryad, \doi{10.5061/dryad.mcvdnck4j} (Dryad CC0). Associated article:
#'   \emph{Journal of Thermal Biology} 114: 103583, \doi{10.1016/j.jtherbio.2023.103583}.
#'   Raw file:
#'   \code{system.file("extdata", "data_lethal_TDT_aphid.csv", package = "bayesTLS")}.
#' @examples
#' \dontrun{
#' a <- subset(aphid_tdt, branch == "heat" & age == "6")
#' std <- standardize_data(a, temp = "temp", duration = "duration_min",
#'                         n_total = "n_total", n_surv = "n_surv",
#'                         duration_unit = "minutes")
#' wf <- fit_4pl(std, ctmax = ~ 0 + species, z = ~ 0 + species, t_ref = 60)
#' tls(wf, by = "species", lethal = TRUE)   # z, CTmax, T_crit per species
#' }
"aphid_tdt"
