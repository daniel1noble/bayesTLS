# Posterior survival predictions on a temperature × duration grid.
# Builds the prediction grid that brms expects, draws population-level
# (random-effects-marginalised) survival probabilities, and summarises them
# with median + 95% credible band per (temp, duration).

#' Build a prediction grid for a fitted TDT workflow
#'
#' Constructs a `newdata` tibble covering all combinations of `temps` and
#' `durations`, adds the derived `logd` and `temp_c` columns the model needs,
#' and fills random-effect grouping columns with their first observed level
#' (these are marginalised out at prediction time via `re_formula = NA`).
#'
#' @param object    A `bayes_tls` object.
#' @param temps     Numeric vector of assay temperatures (°C).
#' @param durations Numeric vector of exposure durations, in the unit of the
#'                  training data, or in minutes when `minutes_per_unit` is
#'                  given.
#' @param n_total   Integer trials count for count families. `NULL` (default)
#'                  uses the median of the training data. Ignored for a
#'                  continuous-proportion (Beta) fit, which has no denominator.
#' @param by        Optional moderator column(s) to cross with the temp x
#'                  duration grid (one block of rows per group, tagged in
#'                  `.grp`). `NULL` (default) builds the ungrouped grid.
#' @param minutes_per_unit Minutes per unit of the training data's durations.
#'                  1 (default) means `durations` are already in the unit of
#'                  the training data. Give 60 for data in hours to pass
#'                  `durations` in minutes. `duration` is returned as given,
#'                  and `logd`, which the model reads, is put on the unit of
#'                  the training data.
#' @return A tibble with one row per `(temp, duration)` pair (per group when
#'         `by` is supplied).
#' @keywords internal
new_tdt_grid <- function(object,
                         temps,
                         durations,
                         n_total = NULL,
                         by      = NULL,
                         minutes_per_unit = 1) {
  data <- object$data
  meta <- object$meta

  # n_total is only meaningful for count families (binomial / beta_binomial). A
  # Beta (continuous-proportion) fit has no denominator, and posterior_linpred()
  # does not need one, so the grid omits it. Detect via metadata, falling back
  # to the presence of an n_total column for hand-built workflows.
  response_type <- meta$response_type %||%
    (if ("n_total" %in% names(data)) "count" else "proportion")
  is_count <- !identical(response_type, "proportion")

  td <- expand.grid(temp     = temps,
                    duration = durations,
                    KEEP.OUT.ATTRS = FALSE,
                    stringsAsFactors = FALSE)
  # Grouped fits: cross the moderator level combinations with temp x duration so
  # posterior_linpred() has the moderator column it needs (the single-condition
  # grid is unchanged when by = NULL).
  if (is.null(by)) {
    nd <- td
  } else {
    lev <- unique(data[, by, drop = FALSE])
    nd  <- do.call(rbind, lapply(seq_len(nrow(lev)), function(i) {
      g <- td
      for (v in by) g[[v]] <- rep(lev[[v]][i], nrow(td))
      g
    }))
    rownames(nd) <- NULL
  }

  if (is_count) {
    if (is.null(n_total) && "n_total" %in% names(data)) {
      n_total <- as.integer(round(stats::median(data$n_total, na.rm = TRUE)))
    }
    if (!is.null(n_total)) nd$n_total <- n_total
  }

  # The model reads log10 of the duration in the unit of its own data.
  nd$logd    <- log10(nd$duration / minutes_per_unit)
  nd$temp_c  <- nd$temp - meta$temp_mean
  # A censored fit's flag only changes how a reading enters the likelihood;
  # prediction rows read the curve, so mark them uncensored.
  if (isTRUE(meta$censored) && "censored" %in% names(data) && !"censored" %in% by)
    nd$censored <- "none"

  for (re_var in tdt_random_effect_variables(meta$random_effects)) {
    if (re_var %in% names(data) && !(re_var %in% names(nd))) {
      if (is.factor(data[[re_var]])) {
        nd[[re_var]] <- factor(levels(data[[re_var]])[1],
                               levels = levels(data[[re_var]]))
      } else {
        nd[[re_var]] <- data[[re_var]][1]
      }
    }
  }
  if (!is.null(by)) nd$.grp <- do.call(paste, c(nd[by], sep = " / "))

  tibble::as_tibble(nd)
}

#' Population-level posterior survival probabilities at a prediction grid
#'
#' Thin wrapper around [brms::posterior_linpred()] with `transform = TRUE` so
#' it returns survival probabilities on the natural scale. Random effects are
#' marginalised out by default (`re_formula = NA`) so the result is a
#' population-level prediction.
#'
#' @param object     A fitted `bayes_tls`.
#' @param newdata    Prediction grid from [new_tdt_grid()].
#' @param ndraws     Integer number of posterior draws to use, or `NULL` for all.
#' @param re_formula Passed to [brms::posterior_linpred()]. `NA` (default)
#'                   marginalises random effects.
#' @return Numeric matrix `[ndraws x nrow(newdata)]` of survival probabilities.
#' @keywords internal
posterior_linpred_tdt <- function(object,
                                  newdata,
                                  ndraws     = NULL,
                                  re_formula = NA) {
  if (!has_fit(object))
    stop("`object` holds no fitted model (object$fit is NULL). Fit the model first.", call. = FALSE)
  tdt_check_ndraws(ndraws)

  args <- list(object = object$fit, newdata = newdata,
               re_formula = re_formula, transform = TRUE)
  if (!is.null(ndraws)) {
    # Clamp to the posterior size: brms::posterior_linpred() errors if ndraws
    # exceeds the number of available draws.
    total <- tryCatch(brms::ndraws(object$fit), error = function(e) NA_integer_)
    args$ndraws <- if (is.finite(total)) min(ndraws, total) else ndraws
  }

  do.call(brms::posterior_linpred, args)
}

#' Summarise observed survival counts to mean ± SE per (temp, duration) cell
#'
#' Useful as an overlay on plotted posterior curves. Returns one row per
#' temperature × duration combination, with the mean observed survival
#' proportion across replicates and a standard error.
#'
#' @param observed A tibble from [standardize_data()].
#' @return A tibble with columns `temp`, `duration`, `survival_mean`,
#'         `survival_se`, `survival_lower`, `survival_upper`, `n_units`,
#'         `n_total_sum`.
#' @examples
#' raw <- data.frame(T = rep(30, 6), hrs = rep(c(1, 5), each = 3),
#'                   n = 30, alive = c(28, 27, 29, 10, 12, 8))
#' d <- standardize_data(raw, "T", "hrs", n_total = "n", n_surv = "alive")
#' summarise_observed_survival(d)
#' @export
summarise_observed_survival <- function(observed) {
  # n_total_sum is only available for count data; a continuous-proportion
  # (Beta) frame has no n_total column, so omit that summary there.
  has_n_total <- "n_total" %in% names(observed)
  # Censored readings carry their detection limit in `survival`; summarise the
  # readings as recorded (standardize_data(detection_limit = )).
  observed <- tdt_observed_as_recorded(observed)
  out <- observed |>
    dplyr::group_by(temp, duration) |>
    dplyr::summarise(
      survival_mean = mean(survival, na.rm = TRUE),
      survival_se   = stats::sd(survival, na.rm = TRUE) / sqrt(dplyr::n()),
      n_units       = dplyr::n(),
      n_total_sum   = if (has_n_total) sum(n_total, na.rm = TRUE)
                      else NA_integer_,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      survival_se    = dplyr::if_else(is.finite(survival_se), survival_se, 0),
      survival_lower = pmax(0, survival_mean - survival_se),
      survival_upper = pmin(1, survival_mean + survival_se)
    )
  if (!has_n_total) out$n_total_sum <- NULL
  out
}

#' Posterior survival curves on a temperature × duration grid
#'
#' Predicts survival probability at every combination of `temps` × `durations`
#' under a fitted 4PL, then returns the posterior median and 95% credible
#' interval at each grid point. Random effects are marginalised out.
#'
#' Use this for *curves* (a handful of temperatures, dense in duration). For a
#' 2-D survival heatmap call [derive_tdt_landscape()] instead.
#'
#' @param object    A fitted `bayes_tls`.
#' @param temps     Numeric vector of temperatures (°C). Default: unique assay
#'                  temperatures in the training data.
#' @param durations Numeric vector of durations, in minutes. This holds
#'                  whatever unit the data were in (up to bayesTLS 1.3.0 the
#'                  unit of the data was used). For data in hours, one hour is
#'                  `durations = 60`. Default: 250 log-spaced values spanning
#'                  0.2× to 5× the observed range.
#' @param ndraws    Posterior draws to use; `NULL` (default) uses the full
#'                  posterior. Pass an integer to subsample for speed.
#' @param probs     Numeric length-3 quantile probabilities (lower, median,
#'                  upper). Default `c(0.025, 0.5, 0.975)`.
#' @param by        Optional moderator column(s) for per-group curves. `NULL`
#'                  (default) uses the fit's moderators; a single-condition fit
#'                  returns the ungrouped curves, a grouped fit one block per
#'                  group with the moderator column(s) prepended to `summary`.
#' @return A list with elements `summary` (tibble of `temp`, `duration`,
#'         `survival_median`, `survival_lower`, `survival_upper`; plus the
#'         moderator column(s) for a grouped fit), `draws_matrix` (the raw
#'         posterior matrix `[ndraws x grid points]` of survival
#'         probabilities), and `grid` (the prediction grid tibble from
#'         [new_tdt_grid()]). Use [get_surv_draws()] for the long-tibble form
#'         of the draws. `duration` is in minutes everywhere. In `grid`, the
#'         column `logd` is what the model reads, and stays on the unit of the
#'         data. `survival_median` is the posterior median.
#' @examples
#' \dontrun{
#' wf <- fit_4pl(d, ...)
#' pred <- predict_survival_curves(wf, temps = c(30, 32, 34))
#' }
#' @export
predict_survival_curves <- function(object,
                                    temps     = NULL,
                                    durations = NULL,
                                    ndraws    = NULL,
                                    probs     = c(0.025, 0.5, 0.975),
                                    by        = NULL) {
  if (!has_fit(object))
    stop("`object` holds no fitted model (object$fit is NULL). Fit the model first.", call. = FALSE)
  # Durations go in and come out in minutes. The model keeps the unit of its
  # data, and `m`, the minutes per unit of the data, converts between the two.
  # For data in minutes m is 1 and nothing is converted.
  m <- tdt_minutes_per_unit(object, "predict_survival_curves")
  if (is.null(durations)) {
    drange <- range(object$data$duration, na.rm = TRUE) * m
    durations <- 10 ^ seq(log10(drange[1] / 5), log10(drange[2] * 5),
                          length.out = 250)
  }
  tdt_survival_grid(object, temps = temps, durations = durations,
                    ndraws = ndraws, probs = probs, by = by, minutes_per_unit = m)
}

# The work of predict_survival_curves() and derive_tdt_landscape(). `durations`
# are in minutes, and `minutes_per_unit` says how many minutes one unit of the
# model's own durations is (see tdt_minutes_per_unit()).
tdt_survival_grid <- function(object, temps, durations, ndraws, probs, by,
                              minutes_per_unit) {
  # Grouped fits predict per group: the moderator column(s) are crossed into the
  # grid so posterior_linpred() validates. `by = NULL` uses the fit's moderators
  # (a single-condition fit has none -> the original ungrouped curves).
  by   <- tdt_resolve_by(object, by)
  data <- object$data
  if (is.null(temps))     temps     <- sort(unique(data$temp))

  nd   <- new_tdt_grid(object, temps = temps, durations = durations, by = by,
                       minutes_per_unit = minutes_per_unit)
  pred <- posterior_linpred_tdt(object, nd, ndraws = ndraws, re_formula = NA)

  summary <- tibble::tibble(
    temp            = nd$temp,
    duration        = nd$duration,
    survival_lower  = apply(pred, 2, stats::quantile, probs = probs[1], na.rm = TRUE),
    survival_median = apply(pred, 2, stats::quantile, probs = probs[2], na.rm = TRUE),
    survival_upper  = apply(pred, 2, stats::quantile, probs = probs[3], na.rm = TRUE)
  )
  if (!is.null(by))   # prepend the moderator column(s) for a grouped fit
    summary <- tibble::as_tibble(cbind(nd[, by, drop = FALSE], summary))

  out <- list(summary = summary, draws_matrix = pred, grid = nd)
  # Remembered so that a plot can put observed data, which keep the unit they
  # were recorded in, on the same minutes as these predictions.
  attr(out, "minutes_per_unit") <- minutes_per_unit
  out
}

#' Per-draw threshold inversion of a posterior-prediction matrix
#'
#' Internal helper. For each row (draw) of `pred_mat`, finds the value of `x`
#' at which the predicted probability crosses `target`, via linear
#' interpolation. Returns one value per draw.
#'
#' `stats::approx()` requires its `x` argument (here, the survival values) to
#' be monotonically increasing. Because the 4PL is monotonically *decreasing*
#' in duration (and in temperature for a fixed duration), we sort by `p`
#' ascending before calling `approx()`.
#'
#' @param pred_mat Numeric matrix `[ndraws × ngrid]` of survival probabilities.
#' @param x        Numeric vector of grid values along which to invert
#'                 (length = `ncol(pred_mat)`).
#' @param target   Numeric scalar: the probability value to invert at.
#' @return Numeric vector of length `nrow(pred_mat)`.
#' @keywords internal
threshold_x_by_draw <- function(pred_mat, x, target) {
  apply(pred_mat, 1, function(p) {
    p <- as.numeric(p)
    if (any(!is.finite(p))) return(NA_real_)
    if (target > max(p) || target < min(p)) return(NA_real_)
    ord <- order(p)
    # Duplicate p values at the 4PL asymptote plateaus are mathematically
    # harmless (y is constant there), but approx() warns on every call.
    suppressWarnings(stats::approx(p[ord], x[ord], xout = target)$y)
  })
}
