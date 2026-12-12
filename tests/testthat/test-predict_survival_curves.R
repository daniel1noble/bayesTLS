test_that("threshold_x_by_draw recovers the exact crossing on monotone toy data", {
  # One draw with a perfect 4PL-shaped row: survival decreasing in duration.
  # The crossing at survival = 0.5 should fall at duration = 2.
  x  <- c(0.5, 1, 2, 4, 8)
  ps <- c(0.99, 0.90, 0.50, 0.10, 0.01)
  pm <- matrix(ps, nrow = 1)
  expect_equal(threshold_x_by_draw(pm, x, target = 0.5), 2)
})

test_that("threshold_x_by_draw returns NA when target outside the range", {
  x  <- c(0.5, 1, 2, 4, 8)
  ps <- c(0.99, 0.90, 0.50, 0.10, 0.01)
  pm <- matrix(ps, nrow = 1)
  expect_true(is.na(threshold_x_by_draw(pm, x, target = 1.05)))
  expect_true(is.na(threshold_x_by_draw(pm, x, target = -0.01)))
})

test_that("threshold_x_by_draw handles a vector of draws", {
  # Two draws, both monotone decreasing but with different crossings.
  x   <- c(0.5, 1, 2, 4, 8)
  pm  <- rbind(
    c(0.99, 0.90, 0.50, 0.10, 0.01),  # crosses 0.5 at x = 2
    c(0.99, 0.95, 0.75, 0.50, 0.10)   # crosses 0.5 at x = 4
  )
  res <- threshold_x_by_draw(pm, x, target = 0.5)
  expect_length(res, 2)
  expect_equal(res, c(2, 4))
})

test_that("threshold_x_by_draw returns NA for a draw with non-finite predictions", {
  x  <- c(0.5, 1, 2, 4, 8)
  pm <- rbind(c(0.99, NA, 0.50, 0.10, 0.01),
              c(0.99, 0.90, 0.50, 0.10, 0.01))
  res <- threshold_x_by_draw(pm, x, target = 0.5)
  expect_true(is.na(res[1]))
  expect_equal(res[2], 2)
})

# --- summarise_observed_survival: pure data summary, no fit needed ----------

test_that("summarise_observed_survival computes per-cell mean, SE and clamped bounds", {
  # Two cells with known survival values; verify against hand computation.
  obs <- tibble::tibble(
    temp     = c(30, 30, 30, 34, 34, 34),
    duration = c(1, 1, 1, 2, 2, 2),
    survival = c(0.9, 0.8, 1.0, 0.2, 0.1, 0.0),
    n_total  = c(20, 20, 20, 20, 20, 20))
  out <- summarise_observed_survival(obs)

  expect_equal(nrow(out), 2L)
  expect_true(all(c("survival_mean", "survival_se", "survival_lower",
                    "survival_upper", "n_units", "n_total_sum") %in% names(out)))

  cell30 <- out[out$temp == 30, ]
  v30 <- c(0.9, 0.8, 1.0)
  expect_equal(cell30$survival_mean, mean(v30))
  expect_equal(cell30$survival_se,   stats::sd(v30) / sqrt(3))
  expect_equal(cell30$n_units, 3L)
  expect_equal(cell30$n_total_sum, 60)

  # Upper bound for the 30 C cell would exceed 1 (mean 0.9 + SE) and is clamped.
  expect_lte(cell30$survival_upper, 1)
  expect_equal(cell30$survival_upper, min(1, cell30$survival_mean + cell30$survival_se))
  # Lower bound for the 34 C cell would dip below 0 and is clamped at 0.
  cell34 <- out[out$temp == 34, ]
  expect_gte(cell34$survival_lower, 0)
})

test_that("summarise_observed_survival drops n_total_sum for continuous-proportion data", {
  obs <- tibble::tibble(temp = c(30, 30), duration = c(1, 1),
                        survival = c(0.7, 0.5))     # no n_total column (Beta)
  out <- summarise_observed_survival(obs)
  expect_false("n_total_sum" %in% names(out))
  expect_equal(out$survival_mean, 0.6)
})

# --- predict_survival_curves: gated, against the fixture's known truth ------

test_that("predict_survival_curves returns a valid, monotone surface with asymptotes near truth", {
  skip_unless_brms()
  wf <- load_fixture_workflow()

  # Default temps are the unique assay temperatures.
  pred <- predict_survival_curves(wf, durations = hours(c(1, 5, 50)), ndraws = 300)
  expect_setequal(unique(pred$summary$temp), sort(unique(wf$data$temp)))
  expect_equal(nrow(pred$summary), length(unique(wf$data$temp)) * 3L)
  expect_equal(dim(pred$draws_matrix), c(300L, nrow(pred$summary)))

  s <- pred$summary
  expect_true(all(s$survival_median >= 0 & s$survival_median <= 1))
  expect_true(all(s$survival_lower <= s$survival_median + 1e-9 &
                  s$survival_median <= s$survival_upper + 1e-9))

  # At a fixed temperature survival falls with duration.
  t1 <- s[s$temp == sort(unique(s$temp))[1], ]
  t1 <- t1[order(t1$duration), ]
  expect_true(all(diff(t1$survival_median) <= 1e-8))

  # Asymptote behaviour: very short exposure -> near the upper asymptote
  # (truth u = 0.95), very long exposure -> near the lower asymptote
  # (truth ell = 0.05). Evaluate at the coolest assay temperature.
  t_cool <- sort(unique(wf$data$temp))[1]
  ends   <- predict_survival_curves(wf, temps = t_cool,
                                    durations = hours(c(1e-3, 1e4)), ndraws = 300)$summary
  expect_gt(ends$survival_median[ends$duration == min(ends$duration)], 0.8)
  expect_lt(ends$survival_median[ends$duration == max(ends$duration)], 0.2)
})

# ---- minutes after fitting ---------------------------------------------------
# From bayesTLS 1.4.0 every duration that goes into or comes out of a function
# after fitting is in minutes, as t_ref always was. The model keeps the unit of
# its data. Up to 1.3.0 these functions read durations in the unit of the data.
std_in <- function(unit) {
  standardize_data(simulate_tdt(seed = 1), temp = "T", duration = "t_hours",
                   n_total = "n_trials", n_surv = "y_alive", duration_unit = unit)
}

test_that("tdt_minutes_per_unit gives the minutes in one unit of the data, and says so once", {
  tdt_say_again()
  in_min <- list(meta = list(duration_unit = "minutes"))
  in_hr  <- list(meta = list(duration_unit = "hours"))
  expect_no_message(expect_identical(tdt_minutes_per_unit(in_min, "f"), 1))
  expect_message(m <- tdt_minutes_per_unit(in_hr, "f"), "are in minutes")
  expect_identical(m, 60)
  expect_no_message(expect_identical(tdt_minutes_per_unit(in_hr, "f"), 60))   # once only
  expect_message(tdt_minutes_per_unit(in_hr, "g"), "g\\(\\)")                 # per function
  # no unit recorded (a hand-built object): nothing is converted, and nothing is said
  expect_no_message(expect_identical(tdt_minutes_per_unit(list(meta = list()), "f"), 1))
  expect_no_message(expect_identical(
    tdt_minutes_per_unit(list(meta = list(duration_unit = "model_units")), "f"), 1))
  tdt_say_again()
})

test_that("the prediction grid reports minutes and gives the model its own unit", {
  wf_h <- fit_4pl(std_in("hours"), fit = FALSE)
  # as before: durations in the unit of the data
  g0 <- new_tdt_grid(wf_h, temps = c(30, 33), durations = c(0.5, 2))
  expect_equal(g0$logd, log10(g0$duration))
  # durations given in minutes for data in hours: `duration` is returned as
  # given, and `logd`, which the model reads, is on the hours scale
  g <- new_tdt_grid(wf_h, temps = c(30, 33), durations = c(30, 120), minutes_per_unit = 60)
  expect_identical(g$duration, rep(c(30, 120), each = 2))
  expect_equal(g$logd, g0$logd, tolerance = 1e-14)
  expect_identical(g$temp, g0$temp)
  # for data in minutes nothing is converted at all
  wf_m <- fit_4pl(std_in("minutes"), fit = FALSE)
  expect_identical(new_tdt_grid(wf_m, temps = 30, durations = c(30, 120), minutes_per_unit = 1),
                   new_tdt_grid(wf_m, temps = 30, durations = c(30, 120)))
})

test_that("observed data are put into minutes before they are laid over predictions", {
  d_h <- std_in("hours"); d_m <- std_in("minutes")
  # the unit recorded with the data decides
  expect_equal(tdt_observed_in_minutes(d_h)$duration, d_h$duration * 60)
  expect_identical(tdt_observed_in_minutes(d_m), d_m)            # minutes: untouched
  # data that carry no unit take it from the predictions
  bare <- as.data.frame(d_h); attr(bare, "tdt_meta") <- NULL
  pred <- structure(list(summary = NULL), minutes_per_unit = 60)
  expect_equal(tdt_observed_in_minutes(bare, pred)$duration, bare$duration * 60)
  expect_identical(tdt_observed_in_minutes(bare), bare)          # nothing known: untouched
  expect_null(tdt_observed_in_minutes(NULL))

  # in the plot: points for data in hours sit at their minutes
  pred <- list(summary = data.frame(temp = 30, duration = c(30, 480),
                                    survival_lower = 0.1, survival_median = 0.5,
                                    survival_upper = 0.9))
  p   <- plot_survival_curves(pred, observed = d_h, clip_to_observed = FALSE)
  pts <- ggplot2::layer_data(p, 3)
  # Every point sits at one of the data's durations in minutes. Points are
  # jittered sideways a little, so "at" means within 5% of that duration.
  want <- sort(unique(d_h$duration)) * 60
  off  <- vapply(pts$x, function(x) min(abs(x - want) / want), numeric(1))
  expect_lt(max(off), 0.05)
  expect_gt(max(pts$x), max(d_h$duration) * 30)                  # on the minutes scale
})

test_that("predict_survival_curves() reads and returns minutes for data in hours (gated)", {
  skip_unless_brms()
  wf  <- load_fixture_workflow()                       # fitted to durations in hours
  fit <- get_brmsfit(wf)
  expect_identical(wf$meta$duration_unit, "hours")
  temps <- c(30, 33)

  tdt_say_again()
  expect_message(pred <- predict_survival_curves(wf, temps = temps,
                                                 durations = hours(c(0.5, 1, 4))),
                 "are in minutes")
  expect_no_message(predict_survival_curves(wf, temps = temps, durations = 60, ndraws = 10))
  # durations come back exactly as given, in minutes
  expect_identical(sort(unique(pred$summary$duration)), c(30, 60, 240))
  expect_identical(attr(pred, "minutes_per_unit"), 60)
  # the survival is the model's own prediction at 0.5, 1 and 4 hours
  nd  <- new_tdt_grid(wf, temps = temps, durations = c(0.5, 1, 4))      # hours, as the model has them
  own <- brms::posterior_linpred(fit, newdata = nd, re_formula = NA, transform = TRUE)
  expect_equal(unname(pred$draws_matrix), unname(own), tolerance = 1e-12)
  expect_equal(pred$summary$survival_median,
               unname(apply(own, 2, stats::quantile, probs = 0.5)), tolerance = 1e-12)
  # the long form of the draws is in minutes too
  expect_identical(sort(unique(get_surv_draws(pred)$duration)), c(30, 60, 240))
  # the default grid spans a fifth to five times the data range, in minutes
  dflt <- predict_survival_curves(wf, temps = 33, ndraws = 10)$summary$duration
  expect_equal(range(dflt), hours(range(wf$data$duration)) * c(1 / 5, 5), tolerance = 1e-8)

  # a fit whose data ARE in minutes is read exactly as before: no conversion, no note
  wf_min <- wf; wf_min$meta$duration_unit <- "minutes"
  expect_no_message(as_min <- predict_survival_curves(wf_min, temps = temps,
                                                      durations = c(0.5, 1, 4)))
  expect_identical(as_min$draws_matrix, unname(own) + 0 * as_min$draws_matrix)
  expect_identical(as_min$summary$duration, nd$duration)
  expect_identical(attr(as_min, "minutes_per_unit"), 1)

  # the temperature for a 60-minute exposure is CTmax at t_ref = 60 minutes
  a <- derive_temperature_for_duration(wf, exposure_duration = 60)$draws$temp
  b <- tls(wf, params = "ctmax", t_ref = 60)$draws$value
  expect_equal(a, b, tolerance = 1e-9)
  tdt_say_again()
})

test_that("the fitted model goes first, by position or by name, and the old forms stop (gated)", {
  skip_unless_brms()
  wf <- load_fixture_workflow()
  tr <- data.frame(time = 0:6, temp = seq(30, 36, length.out = 7))
  new <- predict_heat_injury(wf, tr, ndraws = 50, seed = 1)
  expect_identical(predict_heat_injury(object = wf, trace = tr, ndraws = 50, seed = 1), new)
  expect_identical(predict_heat_injury(trace = tr, object = wf, ndraws = 50, seed = 1), new)
  # the old order and the old name stop, each with a message that says what is wrong
  expect_error(predict_heat_injury(tr, wf, ndraws = 50, seed = 1), "fitted model first")
  expect_error(predict_heat_injury(trace = tr, workflow = wf), "unused argument")
  expect_error(predict_survival_curves(workflow = wf, temps = 33, durations = 60),
               "unused argument")
  by_pos  <- suppressMessages(predict_survival_curves(wf, temps = 33, durations = 60))
  by_name <- suppressMessages(predict_survival_curves(object = wf, temps = 33, durations = 60))
  expect_identical(by_name, by_pos)
  expect_identical(tdt_parameter_table(object = wf), tdt_parameter_table(wf))
})
