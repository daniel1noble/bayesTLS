#' Simulate thermal tolerance data with a known truth
#'
#' Draws survival counts (or continuous proportions) from the four-parameter
#' log-logistic model that [fit_4pl()] fits, on a full grid of temperatures by
#' exposure durations by replicates. Groups such as species or families can be
#' given random deviations in `CTmax` and `z`, and those deviations can be
#' correlated among groups through a matrix, for example a phylogenetic
#' correlation matrix, with an independent part added on top. The values used
#' to simulate are returned with the data, so estimates can be checked against
#' them.
#'
#' @details
#' Survival falls with exposure duration along a 4PL curve on the
#' \eqn{\log_{10}} duration scale,
#' \deqn{p = low + \frac{up - low}{1 + \exp\{k\,(\log_{10} t - mid)\}},}
#' where \eqn{t} is the duration and the midpoint moves with temperature
#' \eqn{T} as
#' \deqn{mid = \log_{10} t_{ref} + \frac{CTmax - T}{z}.}
#' So `CTmax` is the temperature at which survival is halfway between `up` and
#' `low` after `tref` minutes, and `z` is the number of degrees that lowers this
#' temperature when exposure is ten times longer.
#'
#' With `n_re_groups` or `re_cor`, each group \eqn{g} gets its own
#' \eqn{CTmax_g = CTmax + b_g} and \eqn{z_g = z\,\exp(c_g)}. The deviations
#' \eqn{b_g} (°C) and \eqn{c_g} (log scale) have standard deviations `re_sd`
#' and `re_sd_z` and correlation `re_rho` within a group (with an independent
#' part added, these describe the part correlated by `re_cor`, see below).
#' Among groups they are independent, unless `re_cor` gives their correlation. A phylogenetic
#' correlation matrix makes closely related species alike, and a kinship
#' matrix does the same for relatives. Every group gets the full grid.
#'
#' With `re_cor`, an independent part can be added, for example species
#' effects unrelated to the phylogeny. It has standard deviations `re_sd_ind`
#' and `re_sd_z_ind` and correlation `re_rho_ind`, and groups do not share it.
#' A group's deviation is the sum of the two parts, so the variance of its
#' \eqn{CTmax} deviation is `re_sd^2 * re_cor[g, g] + re_sd_ind^2`. With a
#' correlation matrix, `re_sd^2 / (re_sd^2 + re_sd_ind^2)` is the share of each
#' group's variance that comes from the phylogenetic part (Pagel's lambda, the
#' phylogenetic signal). The model that fits both parts needs a copy of the
#' group column, as in the examples.
#'
#' The response is drawn from the survival probability \eqn{p}. `"binomial"`
#' draws survivors out of `n`. `"beta_binomial"` first draws a probability from
#' a Beta distribution with mean \eqn{p} and precision `phi` (shapes
#' \eqn{p\,phi} and \eqn{(1 - p)\,phi}), then survivors out of `n`, so a smaller
#' `phi` gives more variation among replicates. `"beta"` returns that
#' probability itself as a continuous proportion.
#'
#' @param temps Assay temperatures (°C).
#' @param times Exposure durations in minutes.
#' @param reps Replicates per temperature and duration (and group).
#' @param n Individuals per replicate.
#' @param CTmax Temperature (°C) at the curve midpoint after `tref` minutes.
#' @param z Thermal sensitivity (°C per ten-fold change in duration).
#' @param low,up Lower and upper survival asymptotes, `0 <= low < up <= 1`.
#' @param k Steepness of the curve on the \eqn{\log_{10}} duration scale.
#' @param phi Precision of the Beta distribution. Needed for `"beta_binomial"`
#'   and `"beta"`, ignored for `"binomial"`.
#' @param family `"binomial"` (default), `"beta_binomial"` or `"beta"`.
#' @param tref Reference duration in minutes at which `CTmax` is defined.
#'   Default `60`, the default `t_ref` of [fit_4pl()].
#' @param re_sd Standard deviation among groups in `CTmax` (°C). Default `0`.
#'   With an independent part added, this is the SD of the part correlated by
#'   `re_cor`.
#' @param re_sd_z Standard deviation among groups in `log(z)`. Default `0`.
#'   With an independent part, as for `re_sd`.
#' @param re_rho Correlation between a group's deviation in `CTmax` and its
#'   deviation in `log(z)`. Default `0`. With an independent part, as for
#'   `re_sd`.
#' @param re_cor Correlation matrix among groups, one row and column per
#'   group. Its row names become the group names. This is the matrix to give
#'   to `gr(cov = )` when fitting. A covariance matrix also works, and then the
#'   variance of a group is `re_sd^2` times its diagonal entry, as in `brms`.
#'   `NULL` (default) makes groups independent. Fitting with `gr(cov = )` needs
#'   a positive definite matrix, so no clones or duplicated groups. With brms
#'   older than 2.24.0, a model that also estimates a correlation for this term
#'   (`(1 | p | gr(...))`, as in the last example) is wrong for matrices whose
#'   Cholesky factor has negative entries, as some kinship and genomic matrices
#'   have. Phylogenetic matrices are not affected.
#' @param re_sd_ind,re_sd_z_ind,re_rho_ind Independent part of the group
#'   deviations, added to the part correlated by `re_cor`: standard deviations
#'   in `CTmax` (°C) and in `log(z)`, and their correlation within a group.
#'   Defaults `0`. They need `re_cor`. Without a matrix, groups are independent
#'   anyway, so use `re_sd`, `re_sd_z` and `re_rho`. `re_rho_ind` has no effect
#'   unless `re_sd_ind` and `re_sd_z_ind` are above `0`.
#' @param n_re_groups Number of groups. Taken from `re_cor` when that is given.
#'   `NULL` (default) with no `re_cor` simulates one population and adds no
#'   group column. `re_sd` and `re_sd_z` then have to stay at `0`.
#' @param re_group_name Name of the group column. Default `"group"`.
#' @param seed Optional seed, for a reproducible dataset.
#'
#' @return A data frame with one row per replicate and the columns `temp`,
#'   `duration` (minutes) and `p` (the true survival probability), then `total`
#'   and `survived` for the count families or `prop` for `"beta"`. A grouped
#'   simulation has the group column first. The attribute `"truth"` is a list
#'   of the values used. For a grouped simulation it also holds the deviations
#'   drawn, `b` for `CTmax` and `b_logz` for `log(z)`, with their two parts
#'   (`b_cor` and `b_logz_cor` from `re_sd`, `re_sd_z` and `re_rho`;
#'   `b_ind` and `b_logz_ind` from the independent part, zero unless asked
#'   for), and `re_cor` labelled with the group names (`NULL` when no matrix
#'   was given).
#'
#' @seealso [standardize_data()], [fit_4pl()]
#' @export
#' @examples
#' # One population: 7 temperatures x 5 durations x 3 replicates of 20 animals
#' raw <- simulate_tls(CTmax = 36, z = 4, seed = 1)
#' head(raw)
#' attr(raw, "truth")$CTmax
#'
#' # The data go straight into the usual workflow
#' std <- standardize_data(raw, temp = "temp", duration = "duration",
#'                         n_total = "total", n_surv = "survived",
#'                         duration_unit = "minutes")
#'
#' # Four species whose CTmax is correlated by relatedness: sp1 and sp2 are
#' # close relatives, and so are sp3 and sp4
#' A <- matrix(c(1.0, 0.8, 0.1, 0.1,
#'               0.8, 1.0, 0.1, 0.1,
#'               0.1, 0.1, 1.0, 0.8,
#'               0.1, 0.1, 0.8, 1.0), nrow = 4,
#'             dimnames = list(paste0("sp", 1:4), paste0("sp", 1:4)))
#' phy <- simulate_tls(re_sd = 1.5, re_cor = A, re_group_name = "species",
#'                     seed = 1)
#' attr(phy, "truth")$b   # each species' deviation from CTmax = 36
#' phy_std <- standardize_data(phy, temp = "temp", duration = "duration",
#'                             n_total = "total", n_surv = "survived",
#'                             duration_unit = "minutes",
#'                             random_effects = "species")
#'
#' # A model for these data would be
#' #   fit_4pl(phy_std, ctmax = ~ 1 + (1 | gr(species, cov = A)), z = ~ 1,
#' #           data2 = list(A = A))
#'
#' # The same species with an independent part as well: phylogenetic and
#' # non-phylogenetic deviations in both CTmax and log(z). The phylogenetic
#' # pair is correlated (re_rho = 0.5) and the independent pair is not.
#' both <- simulate_tls(re_cor = A, re_sd = 1.5, re_sd_z = 0.2, re_rho = 0.5,
#'                      re_sd_ind = 0.5, re_sd_z_ind = 0.1, re_rho_ind = 0,
#'                      re_group_name = "species", seed = 1)
#' tr <- attr(both, "truth")
#' all.equal(tr$b, tr$b_cor + tr$b_ind)   # the two parts add up
#' # brms needs the group column twice, once for each part
#' both$phylo <- both$species
#' both_std <- standardize_data(both, temp = "temp", duration = "duration",
#'                              n_total = "total", n_surv = "survived",
#'                              duration_unit = "minutes",
#'                              random_effects = c("species", "phylo"))
#' # A model for both parts, with the correlations estimated (p and q):
#' #   fit_4pl(both_std,
#' #           ctmax = ~ 1 + (1 | p | gr(phylo, cov = A)) + (1 | q | species),
#' #           z     = ~ 1 + (1 | p | gr(phylo, cov = A)) + (1 | q | species),
#' #           data2 = list(A = A))
simulate_tls <- function(temps = seq(30, 42, by = 2),
                         times = c(30, 60, 120, 240, 480),
                         reps = 3,
                         n = 20,
                         CTmax = 36,
                         z = 4,
                         low = 0.02,
                         up = 0.98,
                         k = 5,
                         phi = NULL,
                         family = c("binomial", "beta_binomial", "beta"),
                         tref = 60,
                         re_sd = 0,
                         re_sd_z = 0,
                         re_rho = 0,
                         re_cor = NULL,
                         re_sd_ind = 0,
                         re_sd_z_ind = 0,
                         re_rho_ind = 0,
                         n_re_groups = NULL,
                         re_group_name = "group",
                         seed = NULL) {
  family <- match.arg(family)
  if (!is.null(seed)) set.seed(seed)

  # ---- Checks ----------------------------------------------------------------
  # Each of these must be one finite number. A vector would otherwise be
  # recycled along the rows without a warning.
  for (a in c("CTmax", "z", "low", "up", "k", "tref", "n", "reps", "re_sd",
              "re_sd_z", "re_rho", "re_sd_ind", "re_sd_z_ind", "re_rho_ind")) {
    v <- get(a)
    if (!(is.numeric(v) && length(v) == 1L && is.finite(v))) {
      stop("`", a, "` must be one finite number.", call. = FALSE)
    }
  }
  if (!is.null(phi) && !(is.numeric(phi) && length(phi) == 1L && is.finite(phi))) {
    stop("`phi` must be one finite number.", call. = FALSE)
  }
  if (!(is.numeric(temps) && all(is.finite(temps)) &&
        is.numeric(times) && all(is.finite(times)))) {
    stop("`temps` and `times` must be finite numbers.", call. = FALSE)
  }
  if (reps < 1 || n < 0 || reps != round(reps) || n != round(n)) {
    stop("`reps` must be a whole number of at least 1, and `n` a whole number.",
         call. = FALSE)
  }
  if (!(low >= 0 && low < up && up <= 1)) {
    stop("`low` and `up` must satisfy 0 <= low < up <= 1.", call. = FALSE)
  }
  if (any(c(z, k, tref, times, phi) <= 0)) {
    stop("`z`, `k`, `tref`, `times` and `phi` must be positive.", call. = FALSE)
  }
  if (family != "binomial" && is.null(phi)) {
    stop("`phi` is needed for family \"", family, "\".", call. = FALSE)
  }
  if (re_sd < 0 || re_sd_z < 0 || abs(re_rho) > 1) {
    stop("`re_sd` and `re_sd_z` cannot be negative, and `re_rho` must lie ",
         "between -1 and 1.", call. = FALSE)
  }
  if (re_sd_ind < 0 || re_sd_z_ind < 0 || abs(re_rho_ind) > 1) {
    stop("`re_sd_ind` and `re_sd_z_ind` cannot be negative, and `re_rho_ind` must ",
         "lie between -1 and 1.", call. = FALSE)
  }
  if ((re_sd_ind > 0 || re_sd_z_ind > 0 || re_rho_ind != 0) && is.null(re_cor)) {
    stop("`re_sd_ind`, `re_sd_z_ind` and `re_rho_ind` add an independent part to ",
         "the one correlated by `re_cor`, so they need `re_cor`. Without a matrix, ",
         "groups are independent anyway: use `re_sd`, `re_sd_z` and `re_rho`.",
         call. = FALSE)
  }
  if ((re_sd > 0 || re_sd_z > 0) && is.null(n_re_groups) && is.null(re_cor)) {
    stop("`re_sd` and `re_sd_z` need groups. Give `n_re_groups` or `re_cor`.",
         call. = FALSE)
  }
  if (!is.null(re_cor) && !(is.matrix(re_cor) && isSymmetric(unname(re_cor)))) {
    stop("`re_cor` must be a symmetric matrix with one row per group.",
         call. = FALSE)
  }
  if (!is.null(re_cor) && !is.null(n_re_groups) && n_re_groups != nrow(re_cor)) {
    stop("`n_re_groups` (", n_re_groups, ") does not match the ", nrow(re_cor),
         " rows of `re_cor`.", call. = FALSE)
  }

  # ---- Groups and their deviations -------------------------------------------
  # Grouped if the user gave a number of groups or a matrix among them.
  grouped <- !is.null(n_re_groups) || !is.null(re_cor)
  # Number of groups: the matrix decides, else the number asked for, else one.
  n_groups <- if (!is.null(re_cor)) nrow(re_cor) else if (grouped) n_re_groups else 1
  # Group names: the row names of the matrix, else the group name and a number.
  groups <- if (!is.null(rownames(re_cor))) {
    rownames(re_cor)
  } else {
    paste0(re_group_name, seq_len(n_groups))
  }
  # Label the matrix with the group names, as gr(cov = ) needs when fitting.
  if (!is.null(re_cor)) dimnames(re_cor) <- list(groups, groups)
  # Part correlated among groups by re_cor (for example the phylogeny).
  # Two independent sets of standard normal values, one value per group in
  # each set. With a matrix, the groups within a set are correlated by it.
  e <- if (is.null(re_cor)) {
    matrix(stats::rnorm(2 * n_groups), nrow = 2)
  } else {
    MASS::mvrnorm(2, mu = rep(0, n_groups), Sigma = re_cor)
  }
  # CTmax deviations: the first set, scaled to re_sd.
  b_cor <- re_sd * e[1, ]
  # log(z) deviations: a mix of both sets, so that they correlate with the
  # CTmax deviations by re_rho, scaled to re_sd_z.
  b_logz_cor <- re_sd_z * (re_rho * e[1, ] + sqrt(1 - re_rho^2) * e[2, ])

  # Independent part, which groups do not share (for example species effects
  # unrelated to the phylogeny). Built the same way from two new sets. Drawn
  # only when asked for, so datasets without it are unchanged.
  b_ind <- b_logz_ind <- rep(0, n_groups)
  if (re_sd_ind > 0 || re_sd_z_ind > 0) {
    u <- matrix(stats::rnorm(2 * n_groups), nrow = 2)
    b_ind      <- re_sd_ind * u[1, ]
    b_logz_ind <- re_sd_z_ind * (re_rho_ind * u[1, ] + sqrt(1 - re_rho_ind^2) * u[2, ])
  }

  # A group's deviations: the two parts added. Label everything by group, so a
  # row can look up its own group's values.
  b      <- b_cor + b_ind
  b_logz <- b_logz_cor + b_logz_ind
  names(b) <- names(b_logz) <- names(b_cor) <- names(b_logz_cor) <-
    names(b_ind) <- names(b_logz_ind) <- groups

  # ---- Design ----------------------------------------------------------------
  # Every group gets every temperature x duration, `reps` times.
  d <- expand.grid(rep = seq_len(reps), duration = times, temp = temps,
                   group = groups, stringsAsFactors = FALSE)
  # Group first. The replicate number is not needed again.
  d <- d[, c("group", "temp", "duration")]

  # ---- True survival probability ---------------------------------------------
  # Each row's CTmax and z: the population value plus its group's deviation.
  CTmax_g <- CTmax + unname(b[d$group])
  z_g     <- z * exp(unname(b_logz[d$group]))
  # log10 duration at the curve midpoint. It falls by 1 for every z degrees.
  mid <- log10(tref) + (CTmax_g - d$temp) / z_g
  # 4PL curve: survival drops from `up` to `low` as duration passes the midpoint.
  d$p <- low + (up - low) / (1 + exp(k * (log10(d$duration) - mid)))

  # ---- Response --------------------------------------------------------------
  # Probability each replicate is drawn with. The Beta families let it vary
  # around p (a smaller phi gives more variation). The binomial uses p itself.
  prob <- if (family == "binomial") {
    d$p
  } else {
    stats::rbeta(nrow(d), d$p * phi, (1 - d$p) * phi)
  }
  if (family == "beta") {
    # Continuous proportion, with no counts.
    d$prop <- prob
  } else {
    # Survivors out of n.
    d$total    <- n
    d$survived <- stats::rbinom(nrow(d), size = n, prob = prob)
  }

  # ---- Group column and truth ------------------------------------------------
  # Values used to simulate, returned with the data.
  truth <- list(CTmax = CTmax, z = z, low = low, up = up, k = k, phi = phi,
                family = family, tref = tref)
  if (grouped) {
    # Keep the groups in the order given and use the name asked for.
    d$group <- factor(d$group, levels = groups)
    names(d)[1] <- re_group_name
    # Add what was used for the groups, with the deviations drawn.
    truth <- c(truth, list(re_sd = re_sd, re_sd_z = re_sd_z, re_rho = re_rho,
                           re_cor = re_cor, re_sd_ind = re_sd_ind,
                           re_sd_z_ind = re_sd_z_ind, re_rho_ind = re_rho_ind,
                           b = b, b_logz = b_logz,
                           b_cor = b_cor, b_logz_cor = b_logz_cor,
                           b_ind = b_ind, b_logz_ind = b_logz_ind))
  } else {
    # One population: no group column.
    d$group <- NULL
  }
  rownames(d) <- NULL
  attr(d, "truth") <- truth
  d
}
