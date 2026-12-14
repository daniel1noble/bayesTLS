# Tests for the canonical classical two-stage TDT pipeline (R/two_stage.R).

# A clean synthetic assay where the truth is known: log10(LT50) declines
# linearly with temperature (slope -0.15 -> z = 1/0.15 ~ 6.67), asymptotes near
# 0/1 so the binomial Stage-1 midpoint coincides with log10(LT50).
make_two_stage_data <- function(seed = 99) {
  set.seed(seed)
  temps <- c(30, 32, 34, 36, 38)
  durs  <- c(1, 5, 15, 45, 135, 405)
  grid  <- expand.grid(temp = temps, dur = durs, rep = 1:5)
  mid   <- 1.5 - 0.15 * (grid$temp - 34)             # log10(LT50)(temp)
  p     <- 0.02 + 0.96 / (1 + exp(8 * (log10(grid$dur) - mid)))
  grid$tot  <- 20L
  grid$surv <- rbinom(nrow(grid), grid$tot, p)
  grid[, c("temp", "dur", "surv", "tot")]
}

test_that("ts_stage1 (binomial) recovers per-temperature LT50 and flags validity", {
  d  <- make_two_stage_data()
  s1 <- ts_stage1(d, "temp", "dur", "surv", "tot", family = "binomial")
  expect_setequal(s1$temp, c(30, 32, 34, 36, 38))
  expect_true(all(c("log10_lt50", "se_log10_lt50", "slope",
                    "finite_ok", "bracket_ok", "stage1_ok") %in% names(s1)))
  expect_true(all(s1$stage1_ok))                     # clean data: all valid
  expect_true(all(s1$slope < 0))                     # survival falls with time
  # midpoint at 34 C should sit near the simulated mid = 1.5
  expect_equal(s1$log10_lt50[s1$temp == 34], 1.5, tolerance = 0.15)
})

test_that("ts_stage2 recovers z, CTmax and T_crit", {
  d  <- make_two_stage_data()
  s2 <- ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot"), t_ref = 60)
  expect_equal(s2$summary$z, 1 / 0.15, tolerance = 0.6)        # ~6.67
  expect_true(is.finite(s2$summary$CTmax))
  expect_true(s2$summary$T_crit < s2$summary$CTmax)        # T_crit below CTmax
  expect_equal(s2$summary$n_stage1, 5L)
  expect_equal(s2$summary$n_excluded, 0L)
})

# ---- the name of the CTmax output ------------------------------------------
# Up to bayesTLS 1.3.0 the two-stage helpers called CTmax "CTmax_1hr" at every
# t_ref, also when it was a 4-hour value. Now it is "CTmax" at every t_ref, and
# the summary says which duration it is for in a t_ref column. The columns are
# the same whatever t_ref is, so that summaries can be stacked and subset alike.
test_that("ts_stage2 and ts_ci call the value CTmax, with the same columns at every t_ref", {
  s1   <- ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot")
  s60  <- ts_stage2(s1, t_ref = 60)
  s240 <- ts_stage2(s1, t_ref = 240)
  cols <- c("intercept", "slope_T", "z", "CTmax", "t_ref", "T_crit",
            "r_squared", "n_stage1", "n_excluded")

  # the same columns at 60 minutes, at 240 minutes and at the default
  expect_named(s60$summary, cols)
  expect_named(s240$summary, cols)
  expect_named(ts_stage2(s1)$summary, cols)
  expect_false("CTmax_1hr" %in% names(s60$summary))       # the old name is gone
  # t_ref says which duration CTmax is for
  expect_identical(s60$summary$t_ref, 60)
  expect_identical(s240$summary$t_ref, 240)
  expect_identical(ts_stage2(s1)$summary$t_ref, 60)       # the default
  # the value is CTmax at t_ref: on the Stage-2 line, CTmax(t) = CTmax(60) - z * log10(t / 60)
  expect_equal(s240$summary$CTmax,
               s60$summary$CTmax - s60$summary$z * log10(240 / 60), tolerance = 1e-10)
  # summaries at different reference durations stack into one table
  both <- rbind(s60$summary, s240$summary)
  expect_identical(dim(both), c(2L, length(cols)))
  expect_identical(both$t_ref, c(60, 240))
  expect_lt(both$CTmax[2], both$CTmax[1])                 # a longer exposure, a lower CTmax

  # ts_ci(delta) uses the same name, and returns the same elements at every t_ref,
  # with t_ref saying which duration CTmax is for (as in freqTLS)
  d60 <- ts_ci(s60, method = "delta"); d240 <- ts_ci(s240, method = "delta")
  expect_named(d60,  c("z", "CTmax", "t_ref", "df_resid"))
  expect_named(d240, c("z", "CTmax", "t_ref", "df_resid"))
  expect_identical(d60$t_ref, 60)
  expect_identical(d240$t_ref, 240)
  expect_equal(d60$CTmax$point,  s60$summary$CTmax,  tolerance = 1e-10)
  expect_equal(d240$CTmax$point, s240$summary$CTmax, tolerance = 1e-10)
  # ts_ci(mvn) has the same columns at every t_ref, t_ref after the CTmax bounds
  mvn_cols <- c("z_lower", "z_upper", "CTmax_lower", "CTmax_upper", "t_ref",
                "Tcrit_lower", "Tcrit_upper")
  m60  <- ts_ci(s60,  method = "mvn")$summary_ci
  m240 <- ts_ci(s240, method = "mvn")$summary_ci
  expect_named(m60,  mvn_cols)
  expect_named(m240, mvn_cols)
  expect_identical(m60$t_ref, 60)
  expect_identical(m240$t_ref, 240)
  expect_identical(nrow(rbind(m60, m240)), 2L)       # the two summaries stack

  # the returns without a usable fit have the same columns
  none60  <- ts_stage2(s1[1:2, ], t_ref = 60)        # fewer than 3 temperatures: no fit
  none240 <- ts_stage2(s1[1:2, ], t_ref = 240)
  expect_null(none60$fit)
  expect_named(none60$summary,  cols)
  expect_named(none240$summary, cols)
  expect_identical(none240$summary$t_ref, 240)
  expect_true(is.na(none240$summary$CTmax))
  expect_named(ts_ci(none240, method = "delta"), c("z", "CTmax", "t_ref", "df_resid"))
  expect_identical(ts_ci(none240, method = "delta")$t_ref, 240)
  none_mvn <- ts_ci(none240, method = "mvn")$summary_ci
  expect_named(none_mvn, mvn_cols)
  expect_identical(none_mvn$t_ref, 240)
  expect_true(is.na(none_mvn$CTmax_lower))
  flat <- s1; flat$log10_lt50 <- 1.5                 # a flat line: no valid slope
  expect_named(ts_stage2(flat, t_ref = 240)$summary, cols)
  expect_identical(nrow(rbind(s60$summary, none240$summary, ts_stage2(flat)$summary)), 3L)

  # a Stage-2 object made by bayesTLS 1.3.0 (no settings): ts_ci() still works
  old <- s60["fit"]; old$summary <- s60$summary
  expect_named(ts_ci(old, method = "delta"), c("z", "CTmax", "t_ref", "df_resid"))
  expect_identical(ts_ci(old, method = "delta")$t_ref, 60)            # the fallback
  expect_identical(ts_ci(old, method = "delta", t_ref = 240)$t_ref, 240)
})

test_that("ts_ci delta gives wider t-quantile than Normal intervals", {
  d  <- make_two_stage_data()
  s2 <- ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot"))
  ci <- ts_ci(s2, method = "delta")
  expect_true(ci$z$lower < ci$z$point && ci$z$point < ci$z$upper)
  # t quantiles (few residual df) are wider than Normal
  expect_lt(ci$z$lower_t, ci$z$lower)
  expect_gt(ci$z$upper_t, ci$z$upper)
})

test_that("ts_ci mvn returns summary and curve bands", {
  d  <- make_two_stage_data()
  s2 <- ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot"))
  ci <- ts_ci(s2, method = "mvn", temp_grid = c(30, 34, 38), seed = 1)
  expect_true(all(c("z_lower", "z_upper", "CTmax_lower", "CTmax_upper",
                    "Tcrit_lower", "Tcrit_upper") %in% names(ci$summary_ci)))
  expect_equal(nrow(ci$curve_ci), 3L)
  expect_true(all(ci$curve_ci$duration_lower <= ci$curve_ci$duration_upper))
})

test_that("ts_curve returns a monotone-decreasing LT line", {
  d  <- make_two_stage_data()
  cu <- ts_curve(ts_stage2(ts_stage1(d, "temp", "dur", "surv", "tot")),
                 temp_grid = c(30, 34, 38))
  expect_equal(nrow(cu), 3L)
  expect_true(all(diff(cu$duration_median) < 0))     # shorter LT at hotter T
})

test_that("degenerate data yields no fit and NA summaries, not an error", {
  # Only two distinct durations per temperature -> Stage 1 cannot fit.
  d <- data.frame(temp = rep(c(30, 34, 38), each = 4),
                  dur  = rep(c(1, 400), times = 6),
                  surv = c(20, 0, 20, 1, 19, 0, 20, 0, 18, 2, 20, 1),
                  tot  = 20)
  s1 <- ts_stage1(d, "temp", "dur", "surv", "tot")
  expect_true(all(!s1$stage1_ok))
  s2 <- ts_stage2(s1)
  expect_null(s2$fit)
  expect_true(is.na(s2$summary$z))
  expect_silent(ts_ci(s2, method = "delta"))
  expect_silent(ts_ci(s2, method = "mvn", temp_grid = c(30, 34, 38)))
})

test_that("T_crit is invariant to t_ref (anchored at 1 h); CTmax tracks t_ref", {
  s1   <- ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot")
  s60  <- ts_stage2(s1, t_ref = 60)$summary
  s120 <- ts_stage2(s1, t_ref = 120)$summary
  s240 <- ts_stage2(s1, t_ref = 240)$summary
  # rate-multiplier T_crit is anchored at the 1 h CTmax -> independent of the
  # reporting reference t_ref
  expect_equal(s60$T_crit, s120$T_crit, tolerance = 1e-8)
  expect_equal(s60$T_crit, s240$T_crit, tolerance = 1e-8)
  # the reported CTmax does shift with t_ref (a later reference -> lower temp)
  expect_lt(s120$CTmax, s60$CTmax)
  # ts_ci T_crit bounds are likewise t_ref-invariant
  ci60  <- ts_ci(ts_stage2(s1, t_ref = 60),  method = "mvn", seed = 1)$summary_ci
  ci120 <- ts_ci(ts_stage2(s1, t_ref = 120), method = "mvn", seed = 1)$summary_ci
  expect_equal(ci60$Tcrit_lower, ci120$Tcrit_lower, tolerance = 1e-6)
  expect_equal(ci60$Tcrit_upper, ci120$Tcrit_upper, tolerance = 1e-6)
})

test_that("ts_stage2 and ts_ci reject non-positive t_ref / time_multiplier", {
  s1 <- ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot")
  expect_error(ts_stage2(s1, t_ref = 0))
  expect_error(ts_stage2(s1, t_ref = -1))
  expect_error(ts_stage2(s1, time_multiplier = 0))
  expect_error(ts_stage2(s1, time_multiplier = -5))
  s2 <- ts_stage2(s1)
  expect_error(ts_ci(s2, method = "delta", t_ref = 0))
  expect_error(ts_ci(s2, method = "delta", time_multiplier = 0))
  expect_error(ts_ci(s2, method = "mvn", t_ref = -1, temp_grid = c(30, 34, 38)))
  # The positivity check itself. With stored settings a value that differs would
  # stop anyway, so match the message. Without stored settings (an object from
  # bayesTLS 1.3.0 or earlier) it is the only guard.
  expect_error(ts_ci(s2, method = "delta", t_ref = 0), "t_ref > 0")
  expect_error(ts_curve(s2, 34, time_multiplier = -1), "time_multiplier > 0")
  old <- s2["fit"]; old$summary <- s2$summary
  expect_error(ts_ci(old, method = "delta", t_ref = 0), "t_ref > 0")
  expect_error(ts_ci(old, method = "mvn", time_multiplier = 0), "time_multiplier > 0")
  expect_error(ts_curve(old, 34, time_multiplier = -1), "time_multiplier > 0")
})

test_that("ts_stage1 beta-binomial path works when glmmTMB is available", {
  skip_if_not_installed("glmmTMB")
  d  <- make_two_stage_data()
  s1 <- ts_stage1(d, "temp", "dur", "surv", "tot", family = "betabinomial")
  expect_equal(nrow(s1), 5L)
  expect_true("phi" %in% names(s1))                  # overdispersion reported
  expect_true(all(s1$stage1_ok))
})

# ---- Settings carried from Stage 2 to ts_ci() and ts_curve() ----------------
# Before, ts_ci() and ts_curve() used t_ref = 60 and time_multiplier = 1 whatever
# ts_stage2() had been given, so with durations in hours the "1-hour" interval
# described CTmax at 60 hours.

# The clean assay above, with durations recorded in hours (1 to 405 minutes).
make_two_stage_hours <- function() {
  d <- make_two_stage_data()
  d$dur <- d$dur / 60
  d
}

test_that("ts_stage2 stores its settings on every return path", {
  s1 <- ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot")
  s2 <- ts_stage2(s1, t_ref = 240, time_multiplier = 60, TC_rate_range = c(0.2, 2))
  expect_named(s2, c("fit", "summary", "settings"))
  expect_identical(s2$settings, list(t_ref = 240, time_multiplier = 60,
                                     TC_rate_range = c(0.2, 2)))
  # fewer than three valid Stage-1 rows: no fit, settings still recorded
  s1_bad <- s1; s1_bad$stage1_ok <- FALSE
  nofit <- ts_stage2(s1_bad, t_ref = 120)
  expect_null(nofit$fit)
  expect_identical(nofit$settings$t_ref, 120)
  # a flat (non-negative) Stage-2 slope: NA summary, settings still recorded
  s1_flat <- s1; s1_flat$log10_lt50 <- rev(s1_flat$log10_lt50)
  flat <- ts_stage2(s1_flat, time_multiplier = 60)
  expect_true(is.na(flat$summary$z))
  expect_identical(flat$settings$time_multiplier, 60)
})

test_that("ts_ci and ts_curve take t_ref and time_multiplier from ts_stage2", {
  s1m <- ts_stage1(make_two_stage_data(),  "temp", "dur", "surv", "tot")
  s1h <- ts_stage1(make_two_stage_hours(), "temp", "dur", "surv", "tot")
  s2m <- ts_stage2(s1m, t_ref = 60)                        # minutes
  s2h <- ts_stage2(s1h, t_ref = 60, time_multiplier = 60)  # the same data in hours
  # Stage 2 itself agrees between the two units
  expect_equal(s2h$summary$CTmax, s2m$summary$CTmax, tolerance = 1e-8)

  # delta: the interval is centred on the Stage-2 estimate, in either unit
  cim <- ts_ci(s2m, method = "delta"); cih <- ts_ci(s2h, method = "delta")
  expect_equal(cih$CTmax$point, s2h$summary$CTmax, tolerance = 1e-10)
  expect_equal(cih$CTmax$point, cim$CTmax$point,   tolerance = 1e-8)
  expect_equal(cih$CTmax$se,    cim$CTmax$se,      tolerance = 1e-8)
  expect_equal(cih$z$point, s2h$summary$z, tolerance = 1e-10)

  # mvn: CTmax and T_crit bounds bracket the Stage-2 estimates and agree
  # between units (same seed, same draws up to the constant unit shift)
  mh <- ts_ci(s2h, method = "mvn", temp_grid = c(30, 34, 38), seed = 1)
  mm <- ts_ci(s2m, method = "mvn", temp_grid = c(30, 34, 38), seed = 1)
  expect_gt(s2h$summary$CTmax, mh$summary_ci$CTmax_lower)
  expect_lt(s2h$summary$CTmax, mh$summary_ci$CTmax_upper)
  expect_gt(s2h$summary$T_crit, mh$summary_ci$Tcrit_lower)
  expect_lt(s2h$summary$T_crit, mh$summary_ci$Tcrit_upper)
  expect_equal(mh$summary_ci$CTmax_lower, mm$summary_ci$CTmax_lower, tolerance = 1e-6)
  expect_equal(mh$curve_ci$duration_lower, mm$curve_ci$duration_lower, tolerance = 1e-6)

  # the median line is returned in minutes in either unit
  expect_equal(ts_curve(s2h, c(30, 34, 38))$duration_median,
               ts_curve(s2m, c(30, 34, 38))$duration_median, tolerance = 1e-6)

  # another reference duration is carried over too
  s240 <- ts_stage2(s1h, t_ref = 240, time_multiplier = 60)
  expect_equal(ts_ci(s240, method = "delta")$CTmax$point,
               s240$summary$CTmax, tolerance = 1e-10)
  expect_lt(ts_ci(s240)$CTmax$point, cih$CTmax$point)
})

test_that("ts_ci takes TC_rate_range from ts_stage2", {
  s1 <- ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot")
  wide <- ts_stage2(s1, TC_rate_range = c(0.001, 0.01))    # a much lower T_crit
  base <- ts_stage2(s1)
  expect_lt(wide$summary$T_crit, base$summary$T_crit - 5)
  ci <- ts_ci(wide, method = "mvn", seed = 1)$summary_ci
  expect_gt(wide$summary$T_crit, ci$Tcrit_lower)
  expect_lt(wide$summary$T_crit, ci$Tcrit_upper)
})

test_that("a setting that differs from Stage 2 is an error; the same value is accepted", {
  s1 <- ts_stage1(make_two_stage_hours(), "temp", "dur", "surv", "tot")
  s2 <- ts_stage2(s1, t_ref = 60, time_multiplier = 60)
  expect_error(ts_ci(s2, t_ref = 240),                    "differs from the value ts_stage2\\(\\) used")
  expect_error(ts_ci(s2, time_multiplier = 1),            "time_multiplier = 60")
  expect_error(ts_ci(s2, method = "mvn", TC_rate_range = c(0.2, 2)), "TC_rate_range")
  expect_error(ts_curve(s2, 34, time_multiplier = 1),     "differs from the value ts_stage2\\(\\) used")
  same <- ts_ci(s2, t_ref = 60, time_multiplier = 60, TC_rate_range = c(0.1, 1))
  expect_identical(same, ts_ci(s2))
  expect_identical(ts_curve(s2, 34, time_multiplier = 60), ts_curve(s2, 34))
})

test_that("a Stage-2 object without stored settings behaves as in 1.3.0", {
  s1  <- ts_stage1(make_two_stage_hours(), "temp", "dur", "surv", "tot")
  s2  <- ts_stage2(s1, t_ref = 60, time_multiplier = 60)
  old <- s2["fit"]; old$summary <- s2$summary               # no $settings
  # nothing supplied: the historical defaults (60, 1)
  b0 <- stats::coef(old$fit)[["(Intercept)"]]; b1 <- stats::coef(old$fit)[["temp"]]
  expect_equal(ts_ci(old)$CTmax$point, (log10(60) - b0) / b1, tolerance = 1e-10)
  expect_equal(ts_curve(old, 34)$duration_median, 10 ^ (b0 + b1 * 34), tolerance = 1e-10)
  # supplied values are used as given, as before
  expect_equal(ts_ci(old, time_multiplier = 60)$CTmax$point,
               s2$summary$CTmax, tolerance = 1e-10)
  expect_equal(ts_ci(old, t_ref = 240, time_multiplier = 60)$CTmax$point,
               ts_stage2(s1, t_ref = 240, time_multiplier = 60)$summary$CTmax,
               tolerance = 1e-10)
  expect_equal(ts_curve(old, 34, time_multiplier = 60)$duration_median,
               ts_curve(s2, 34)$duration_median, tolerance = 1e-10)
})

# ---- ts_ci(method = "mvn") and the user's random numbers --------------------
test_that("ts_ci mvn does not change the random numbers drawn after it", {
  s2 <- ts_stage2(ts_stage1(make_two_stage_data(), "temp", "dur", "surv", "tot"))
  # (This test saves R's random-number state and puts it back at the end.)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) keep <- get(".Random.seed", envir = globalenv())

  set.seed(2026)
  before <- get(".Random.seed", envir = globalenv())
  ci1 <- ts_ci(s2, method = "mvn", temp_grid = c(30, 34, 38))
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  # ... so the random numbers drawn next depend on the user's seed, not on ts_ci()
  set.seed(2026); invisible(ts_ci(s2, method = "mvn")); a <- stats::runif(3)
  set.seed(999);  invisible(ts_ci(s2, method = "mvn")); b <- stats::runif(3)
  set.seed(2026); expect_identical(stats::runif(3), a)
  expect_false(identical(a, b))
  # the same `seed` still gives the same intervals, whatever seed the user set
  set.seed(1); ci2 <- ts_ci(s2, method = "mvn", temp_grid = c(30, 34, 38))
  expect_identical(ci1, ci2)
  expect_false(identical(ts_ci(s2, method = "mvn", seed = 7)$summary_ci, ci1$summary_ci))

  # in a fresh R session no seed exists yet: the call must not create one
  rm(".Random.seed", envir = globalenv())
  invisible(ts_ci(s2, method = "mvn"))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))

  # seed = NULL: the simulation follows the user's own seed
  set.seed(5); n1 <- ts_ci(s2, method = "mvn", seed = NULL)$summary_ci
  set.seed(5); n2 <- ts_ci(s2, method = "mvn", seed = NULL)$summary_ci
  expect_identical(n1, n2)
  set.seed(5); invisible(ts_ci(s2, method = "mvn", seed = NULL))
  after <- get(".Random.seed", envir = globalenv())
  set.seed(5)
  expect_false(identical(get(".Random.seed", envir = globalenv()), after))

  # the delta method draws nothing
  set.seed(3); before <- get(".Random.seed", envir = globalenv())
  invisible(ts_ci(s2, method = "delta"))
  expect_identical(get(".Random.seed", envir = globalenv()), before)

  if (had_seed) assign(".Random.seed", keep, envir = globalenv())
})
