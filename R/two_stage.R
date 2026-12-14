# ============================================================================
# Canonical classical two-stage TDT pipeline.
#
# Used by the manuscript tutorial and the case studies. (The bias simulation
# keeps its own copy of the same calculation, fit_two_stage() in
# scripts/simulations/sim_functions.R, and does not call these functions.)
# Stage 1 fits a per-temperature dose-response curve and reads off log10(LT50);
# Stage 2 regresses those on temperature to give z, CTmax, and T_crit.
# Beta-binomial Stage 1 uses glmmTMB (the maintained, standard tool) everywhere.
#
# See notes/package_design/2026-06-11-unify-two-stage.qmd for the consolidation decision.
# ============================================================================

#' Stage 1 of the classical two-stage TDT pipeline
#'
#' Fits a separate logistic dose-response curve at each assay temperature and
#' reads off `log10(LT50)` (the duration at 50% survival). The binomial family
#' uses [stats::glm]; the beta-binomial family uses
#' [glmmTMB::glmmTMB] with a `betabinomial` family (overdispersion at Stage 1).
#'
#' Two validity flags are returned so callers can choose their own success rule:
#' `finite_ok` (finite coefficients, negative non-trivial slope) and `bracket_ok`
#' (the fitted LT50 lies within the observed duration range, padded by 0.5 on the
#' log10 scale). `stage1_ok` is their conjunction.
#'
#' @param data Data frame with one row per (temperature, duration) replicate.
#' @param temp,duration,n_surv,n_total Column names (strings) for assay
#'   temperature (°C), exposure duration, survivors, and trials.
#' @param family `"binomial"` or `"betabinomial"`.
#' @return A tibble with one row per temperature: `temp`, `log10_lt50`,
#'   `se_log10_lt50`, `slope`, `phi` (beta-binomial precision, else `NA`),
#'   `finite_ok`, `bracket_ok`, `stage1_ok`.
#' @examples
#' d <- data.frame(
#'   temp = rep(c(30, 34, 38), each = 12),
#'   dur  = rep(rep(c(1, 5, 15, 45), 3), times = 3),
#'   surv = rbinom(36, 20, 0.5), tot = 20)
#' ts_stage1(d, "temp", "dur", "surv", "tot", family = "binomial")
#' @export
ts_stage1 <- function(data, temp = "temp", duration = "duration",
                      n_surv = "n_surv", n_total = "n_total",
                      family = c("binomial", "betabinomial")) {
  family <- match.arg(family)
  if (family == "betabinomial" && !requireNamespace("glmmTMB", quietly = TRUE))
    stop("ts_stage1(family = 'betabinomial') needs the glmmTMB package.",
         call. = FALSE)

  d <- data.frame(
    .temp  = data[[temp]],
    .logd  = log10(data[[duration]]),
    .surv  = data[[n_surv]],
    .dead  = data[[n_total]] - data[[n_surv]],
    stringsAsFactors = FALSE)

  na_row <- function(t) tibble::tibble(
    temp = t, log10_lt50 = NA_real_, se_log10_lt50 = NA_real_,
    slope = NA_real_, phi = NA_real_,
    finite_ok = FALSE, bracket_ok = FALSE, stage1_ok = FALSE)

  temps <- sort(unique(d$.temp))
  rows <- lapply(temps, function(t) {
    di <- d[d$.temp == t, , drop = FALSE]
    if (length(unique(di$.logd)) < 3) return(na_row(t))

    if (family == "binomial") {
      fit <- tryCatch(suppressWarnings(
        stats::glm(cbind(.surv, .dead) ~ .logd, data = di,
                   family = stats::binomial())), error = function(e) e)
      if (inherits(fit, "error") || any(!is.finite(stats::coef(fit))))
        return(na_row(t))
      co <- stats::coef(fit); V <- stats::vcov(fit); phi <- NA_real_
    } else {
      fit <- tryCatch(suppressWarnings(suppressMessages(
        glmmTMB::glmmTMB(cbind(.surv, .dead) ~ .logd, data = di,
                         family = glmmTMB::betabinomial(link = "logit")))),
        error = function(e) e)
      if (inherits(fit, "error")) return(na_row(t))
      co <- tryCatch(glmmTMB::fixef(fit)$cond, error = function(e) NULL)
      V  <- tryCatch(stats::vcov(fit)$cond,    error = function(e) NULL)
      if (is.null(co) || is.null(V) || any(!is.finite(co))) return(na_row(t))
      # Beta-binomial overdispersion (reported only; not used by Stage 2).
      # glmmTMB exposes it via sigma(); near-binomial data pushes it large.
      phi <- tryCatch(stats::sigma(fit), error = function(e) NA_real_)
    }

    b0 <- co[["(Intercept)"]]; b1 <- co[[".logd"]]
    lt <- -b0 / b1
    g  <- c(-1 / b1, b0 / b1^2)                       # d(log10 LT50)/d(b0, b1)
    se <- sqrt(as.numeric(t(g) %*% V %*% g))
    finite_ok  <- is.finite(b1) && b1 < 0 && abs(b1) > 1e-4 && is.finite(b0)
    bracket_ok <- is.finite(lt) &&
      lt >= min(di$.logd, na.rm = TRUE) - 0.5 &&
      lt <= max(di$.logd, na.rm = TRUE) + 0.5
    tibble::tibble(
      temp = t, log10_lt50 = lt, se_log10_lt50 = se, slope = b1, phi = phi,
      finite_ok = finite_ok, bracket_ok = bracket_ok,
      stage1_ok = finite_ok && bracket_ok)
  })
  dplyr::bind_rows(rows)
}

#' Stage 2 of the classical two-stage TDT pipeline
#'
#' Regresses Stage-1 `log10(LT50)` on assay temperature by ordinary least
#' squares and derives the classical quantities. `z = -1/slope`;
#' `CTmax(t_ref) = (log10(t_ref) - intercept) / slope`; `T_crit` follows the
#' rate-multiplier definition, `CTmax(1h) + z * mean(log10(TC_rate_range/100))`.
#'
#' The Stage-2 regression is **unweighted** ordinary least squares: it ignores
#' the Stage-1 standard errors (`se_log10_lt50`) by design. This is the
#' generated-regressor bias the manuscript demonstrates, so `se_log10_lt50` is
#' exposed for diagnostics only and is not propagated into the Stage-2 quantities.
#'
#' @param stage1 Output of [ts_stage1()].
#' @param t_ref Reference exposure duration for CTmax (minutes). Default 60.
#'   Must be > 0.
#' @param time_multiplier Multiplier from the Stage-1 duration unit to minutes
#'   (e.g. 60 if durations are in hours). Default 1. Must be > 0.
#' @param TC_rate_range Length-2 HI-rate range (% per hour) for T_crit.
#' @param rows Which Stage-1 rows to keep: `"stage1_ok"` (bracketing validation,
#'   the case-study default) or `"finite_ok"` (finite/negative slope only, the
#'   simulation's looser rule).
#' @return `list(fit, summary, settings)`; `fit` is `NULL` if fewer than 3 valid
#'   Stage-1 estimates remain. `summary` has `intercept`, `slope_T`, `z`,
#'   `CTmax`, `t_ref`, `T_crit`, `r_squared`, `n_stage1`, `n_excluded`. `CTmax`
#'   is CTmax at the reference duration `t_ref`, and the column `t_ref` (in
#'   minutes) says which duration that is. The columns are the same at every
#'   `t_ref`, so summaries made at different reference durations can be
#'   stacked. (Up to bayesTLS 1.3.0 the value was called `CTmax_1hr` at every
#'   `t_ref`, also when it was not a one-hour value. That column is gone: read
#'   `CTmax`, and `t_ref` for the duration.) The 1 h anchor used for `T_crit`
#'   is computed separately and does not depend on `t_ref`. `settings` records
#'   the `t_ref`, `time_multiplier` and `TC_rate_range` used here, so that
#'   [ts_ci()] and [ts_curve()] describe the same quantities.
#' @examples
#' d <- data.frame(
#'   temp = rep(c(30, 32, 34, 36, 38), each = 12),
#'   dur  = rep(c(1, 5, 15, 45, 135, 405), times = 10),
#'   surv = rbinom(60, 20, 0.4), tot = 20)
#' s1 <- ts_stage1(d, "temp", "dur", "surv", "tot")
#' ts_stage2(s1)$summary
#' @export
ts_stage2 <- function(stage1, t_ref = 60, time_multiplier = 1,
                      TC_rate_range = c(0.1, 1),
                      rows = c("stage1_ok", "finite_ok")) {
  rows <- match.arg(rows)
  stopifnot(t_ref > 0, time_multiplier > 0)
  keep <- stage1[stage1[[rows]] & is.finite(stage1$log10_lt50), , drop = FALSE]
  n_excluded <- nrow(stage1) - nrow(keep)

  # Recorded so ts_ci() and ts_curve() reuse the same reference duration, time
  # unit and rate range instead of falling back to their own defaults.
  settings <- list(t_ref = t_ref, time_multiplier = time_multiplier,
                   TC_rate_range = TC_rate_range)
  # CTmax has one name at every t_ref, and the column t_ref says which duration
  # it is for. The summary has the same columns whatever t_ref is.
  empty <- tibble::tibble(
    intercept = NA_real_, slope_T = NA_real_, z = NA_real_,
    CTmax = NA_real_, t_ref = t_ref, T_crit = NA_real_, r_squared = NA_real_,
    n_stage1 = nrow(keep), n_excluded = n_excluded)
  if (nrow(keep) < 3)
    return(list(fit = NULL, summary = empty, settings = settings))

  fit <- stats::lm(log10_lt50 ~ temp, data = keep)
  co  <- stats::coef(fit)
  slope <- as.numeric(co[["temp"]])
  # A valid TDT line decreases with temperature (slope < 0). A non-negative or
  # ~zero slope makes z = -1/slope and CTmax nonsensical (negative or +/-Inf), so
  # return the NA summary -- matching the bias simulation's fit_two_stage guard --
  # rather than propagating garbage downstream.
  if (!is.finite(slope) || slope >= -1e-8) {
    empty$slope_T <- slope
    return(list(fit = fit, summary = empty, settings = settings))
  }
  intercept <- as.numeric(co[["(Intercept)"]] + log10(time_multiplier))
  z         <- -1 / slope
  ctmax     <- (log10(t_ref) - intercept) / slope   # CTmax at the chosen t_ref
  # T_crit uses the rate-multiplier definition anchored at the 1 h CTmax, so it
  # is invariant to t_ref (matching tls()); only the reported CTmax
  # tracks t_ref. At the default t_ref = 60 the two anchors coincide.
  ctmax_1hr <- (log10(60) - intercept) / slope
  list(
    fit = fit,
    summary = tibble::tibble(
      intercept = intercept, slope_T = slope, z = z, CTmax = ctmax, t_ref = t_ref,
      T_crit = ctmax_1hr + z * mean(log10(TC_rate_range / 100)),
      r_squared = summary(fit)$r.squared,
      n_stage1 = nrow(keep), n_excluded = n_excluded),
    settings = settings)
}

#' Uncertainty for the classical two-stage TDT quantities
#'
#' Two propagation methods on the Stage-2 fit:
#' \itemize{
#'   \item `"delta"` — delta-method standard errors for `z` and `CTmax`, with
#'     **both Normal and t quantiles** (the t-quantile is the small-sample
#'     correction for the few Stage-2 residual degrees of freedom). This is the
#'     method the bias simulation reports.
#'   \item `"mvn"` — slope-CI inversion for `z` (defined only when the slope CI
#'     is wholly negative) plus MVN simulation of the Stage-2 coefficients for
#'     `CTmax` and `T_crit`, and a `predict.lm` confidence band for the LT-vs-T
#'     line over `temp_grid`. This is the method the case studies report.
#' }
#'
#' @param stage2 Output of [ts_stage2()].
#' @param method `"delta"` or `"mvn"`.
#' @param level Confidence level. Default 0.95.
#' @param t_ref,time_multiplier,TC_rate_range As in [ts_stage2()]. `NULL`
#'   (default) takes the values that [ts_stage2()] used, which it stores in
#'   `stage2$settings`, so the intervals describe the Stage-2 estimates. A
#'   value that differs from the stored one is an error; change it in
#'   [ts_stage2()] instead. A Stage-2 object without stored settings (made by
#'   bayesTLS 1.3.0 or earlier, or built by hand) uses the values given here,
#'   and 60, 1 and `c(0.1, 1)` for those left out, as before.
#' @param temp_grid Temperatures for the line band (`"mvn"` only).
#' @param n_sim MVN draws (`"mvn"` only). Default 1000.
#' @param seed Seed for the MVN simulation (`"mvn"` only). Default 123. The
#'   seed is used inside `ts_ci()` only. It does not change the random numbers
#'   you draw after the call. With `NULL` the function sets no seed of its
#'   own, and the simulation follows your own `set.seed()`.
#' @return For `"delta"`, a list with `z` and `CTmax`, each
#'   `list(point, lower, upper, lower_t, upper_t, se)`, plus `t_ref` (the
#'   reference duration of `CTmax`, in minutes) and `df_resid`. `CTmax` is
#'   CTmax at the `t_ref` of the Stage-2 fit (`stage2$settings$t_ref`). (Up to
#'   bayesTLS 1.3.0 this block was called `CTmax_1hr` at every `t_ref`.)
#'   For `"mvn"`, a list with `summary_ci` (the bounds of z, CTmax and T_crit,
#'   with a `t_ref` column in minutes after the CTmax bounds) and `curve_ci`
#'   (per-`temp_grid` line band). freqTLS returns the same elements and
#'   columns.
#' @examples
#' d <- data.frame(
#'   temp = rep(c(30, 32, 34, 36, 38), each = 12),
#'   dur  = rep(c(1, 5, 15, 45, 135, 405), times = 10),
#'   surv = rbinom(60, 20, 0.4), tot = 20)
#' s2 <- ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot"))
#' ts_ci(s2, method = "delta")$z
#' @export
ts_ci <- function(stage2, method = c("delta", "mvn"), level = 0.95,
                  t_ref = NULL, time_multiplier = NULL, TC_rate_range = NULL,
                  temp_grid = NULL, n_sim = 1000, seed = 123) {
  method <- match.arg(method)
  settings        <- ts_stage2_settings(stage2, t_ref, time_multiplier,
                                        TC_rate_range)
  t_ref           <- settings$t_ref
  time_multiplier <- settings$time_multiplier
  TC_rate_range   <- settings$TC_rate_range
  fit <- stage2$fit
  a   <- (1 - level) / 2

  if (method == "delta") {
    na_blk <- list(point = NA_real_, lower = NA_real_, upper = NA_real_,
                   lower_t = NA_real_, upper_t = NA_real_, se = NA_real_)
    if (is.null(fit)) return(list(z = na_blk, CTmax = na_blk, t_ref = t_ref,
                                  df_resid = NA))
    co <- stats::coef(fit); V <- stats::vcov(fit)
    b0 <- co[["(Intercept)"]]; b1 <- co[["temp"]]
    log10_tr <- log10(t_ref) - log10(time_multiplier)
    z_pt  <- -1 / b1
    z_se  <- abs(1 / b1^2) * sqrt(V["temp", "temp"])
    ct_pt <- (log10_tr - b0) / b1
    gC    <- c(-1 / b1, -(log10_tr - b0) / b1^2)
    ct_se <- sqrt(as.numeric(t(gC) %*% V %*% gC))
    df    <- stats::df.residual(fit)
    qn    <- stats::qnorm(1 - a)
    qt    <- if (is.finite(df) && df > 0) stats::qt(1 - a, df = df) else NA_real_
    blk <- function(pt, se) list(point = pt, lower = pt - qn * se,
      upper = pt + qn * se, lower_t = pt - qt * se, upper_t = pt + qt * se, se = se)
    return(list(z = blk(z_pt, z_se), CTmax = blk(ct_pt, ct_se), t_ref = t_ref,
                df_resid = df))
  }

  # ---- method == "mvn" ----
  if (is.null(fit)) {
    na_summary <- tibble::tibble(
      z_lower = NA_real_, z_upper = NA_real_, CTmax_lower = NA_real_,
      CTmax_upper = NA_real_, t_ref = t_ref, Tcrit_lower = NA_real_,
      Tcrit_upper = NA_real_)
    na_curve <- tibble::tibble(temp = temp_grid %||% numeric(0),
      duration_lower = NA_real_, duration_upper = NA_real_)
    return(list(summary_ci = na_summary, curve_ci = na_curve))
  }
  # The MVN simulation uses its own seed. When ts_ci() exits, R's
  # random-number generator is reset to where it was before the call, so the
  # seed does not carry over into anything random the user runs afterwards.
  # (Before, the seed stayed in force after every call.)
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
    } else {
      on.exit(suppressWarnings(rm(".Random.seed", envir = .GlobalEnv)),
              add = TRUE)
    }
    set.seed(seed)
  }
  log_rate_mid <- mean(log10(TC_rate_range / 100))
  log10_tr     <- log10(t_ref)

  # z via slope-CI inversion (defined only when the slope CI is wholly negative;
  # z = -1/slope is monotone in slope on (-Inf, 0)).
  bci <- stats::confint(fit, "temp", level = level)
  slo <- as.numeric(bci[1, 1]); shi <- as.numeric(bci[1, 2])
  if (is.finite(slo) && is.finite(shi) && shi < 0) {
    z_lower <- -1 / slo; z_upper <- -1 / shi
  } else { z_lower <- NA_real_; z_upper <- NA_real_ }

  draws <- MASS::mvrnorm(n_sim, mu = stats::coef(fit), Sigma = stats::vcov(fit))
  alpha <- draws[, "(Intercept)"]; beta <- draws[, "temp"]
  ctmax_d <- (log10_tr - (alpha + log10(time_multiplier))) / beta
  # T_crit anchored at the 1 h CTmax (invariant to t_ref), matching ts_stage2()
  # and tls(); the reported CTmax bounds still track t_ref.
  ctmax1h_d <- (log10(60) - (alpha + log10(time_multiplier))) / beta
  tcrit_d   <- ctmax1h_d + (-1 / beta) * log_rate_mid
  q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  summary_ci <- tibble::tibble(
    z_lower = z_lower, z_upper = z_upper,
    CTmax_lower = q(ctmax_d, a), CTmax_upper = q(ctmax_d, 1 - a), t_ref = t_ref,
    Tcrit_lower = q(tcrit_d, a), Tcrit_upper = q(tcrit_d, 1 - a))

  curve_ci <- if (is.null(temp_grid)) {
    tibble::tibble(temp = numeric(0), duration_lower = numeric(0),
                   duration_upper = numeric(0))
  } else {
    pr <- stats::predict(fit, newdata = data.frame(temp = temp_grid),
                          interval = "confidence", level = level)
    tibble::tibble(temp = temp_grid,
      duration_lower = 10 ^ as.numeric(pr[, "lwr"]) * time_multiplier,
      duration_upper = 10 ^ as.numeric(pr[, "upr"]) * time_multiplier)
  }
  list(summary_ci = summary_ci, curve_ci = curve_ci)
}

# Note: `%||%` is provided package-internally by R/utils.R.

#' Median LT-vs-temperature line from a two-stage fit
#'
#' @param stage2 Output of [ts_stage2()].
#' @param temp_grid Temperatures (°C) to evaluate.
#' @param time_multiplier Multiplier to minutes. `NULL` (default) takes the
#'   value that [ts_stage2()] used; see [ts_ci()] for a value that differs and
#'   for Stage-2 objects without stored settings.
#' @return A tibble with `temp` and `duration_median` (minutes).
#' @examples
#' d <- data.frame(
#'   temp = rep(c(30, 34, 38), each = 12),
#'   dur  = rep(c(1, 5, 15, 45), times = 9),
#'   surv = rbinom(36, 20, 0.4), tot = 20)
#' ts_curve(ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot")),
#'          temp_grid = seq(30, 38, 1))
#' @export
ts_curve <- function(stage2, temp_grid, time_multiplier = NULL) {
  time_multiplier <- ts_stage2_settings(
    stage2, time_multiplier = time_multiplier)$time_multiplier
  if (is.null(stage2$fit))
    return(tibble::tibble(temp = temp_grid, duration_median = NA_real_))
  co <- stats::coef(stage2$fit)
  tibble::tibble(
    temp = temp_grid,
    duration_median = 10 ^ (as.numeric(co[["(Intercept)"]]) +
                            as.numeric(co[["temp"]]) * temp_grid) * time_multiplier)
}

# The reference duration, time unit and T_crit rate range that ts_ci() and
# ts_curve() work with. They come from the Stage-2 object, which stores what
# ts_stage2() used. An argument that names a different value stops: the interval
# or curve would otherwise describe a quantity other than the Stage-2 estimate
# (before, ts_ci() and ts_curve() silently used 60 minutes and a multiplier of 1
# whatever ts_stage2() had been given). A Stage-2 object without `settings`
# (bayesTLS 1.3.0 or earlier, or hand-built) keeps the earlier behaviour: an
# argument is used as given, and what is left out falls back to 60, 1 and
# c(0.1, 1).
#' @noRd
ts_stage2_settings <- function(stage2, t_ref = NULL, time_multiplier = NULL,
                               TC_rate_range = NULL) {
  if (!is.null(t_ref))           stopifnot(t_ref > 0)
  if (!is.null(time_multiplier)) stopifnot(time_multiplier > 0)
  supplied <- list(t_ref = t_ref, time_multiplier = time_multiplier,
                   TC_rate_range = TC_rate_range)
  recorded <- stage2$settings
  out <- list(t_ref = 60, time_multiplier = 1, TC_rate_range = c(0.1, 1))
  for (nm in names(out)) {
    given  <- supplied[[nm]]
    stored <- recorded[[nm]]
    if (is.null(stored)) {
      if (!is.null(given)) out[[nm]] <- given
      next
    }
    if (!is.null(given) &&
        !isTRUE(all.equal(as.numeric(given), as.numeric(stored))))
      stop(sprintf(paste0(
        "`%s = %s` differs from the value ts_stage2() used (`%s = %s`). ",
        "ts_ci() and ts_curve() take this setting from the Stage-2 fit, so ",
        "that they describe the same quantities. Set it in ts_stage2(), or ",
        "leave it out here."),
        nm, paste(format(given), collapse = ", "),
        nm, paste(format(stored), collapse = ", ")), call. = FALSE)
    out[[nm]] <- stored
  }
  out
}
