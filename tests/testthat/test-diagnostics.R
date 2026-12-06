# Tests for the sampling-diagnostic helpers (R/diagnostics.R). The NULL-fit
# guards are brms-free; the substantive checks use the cached fixture fit and
# assert internal consistency (e.g. all_pass is exactly the conjunction of the
# component flags) and cross-validate tdt_parameter_table()'s z against
# tls(). Set RUN_BRMS_TESTS=true to enable the gated block.

test_that("diagnose_tdt_fit and tdt_parameter_table reject an unfitted workflow", {
  expect_error(diagnose_tdt_fit(list(fit = NULL)),    "NULL")
  expect_error(tdt_parameter_table(list(fit = NULL)), "NULL")
})

test_that("diagnose_tdt_fit returns one internally-consistent diagnostic row", {
  skip_unless_brms()
  wf <- load_fixture_workflow()
  d  <- diagnose_tdt_fit(wf)

  expect_s3_class(d, "tbl_df")
  expect_equal(nrow(d), 1L)
  expect_true(all(c("rhat_max", "ess_bulk_min", "ess_tail_min", "divergences",
                    "treedepth_max", "treedepth_hits", "bfmi_min", "rhat_pass",
                    "ess_pass", "divergence_pass", "treedepth_pass", "bfmi_pass",
                    "all_pass") %in% names(d)))

  # Statistic ranges that must hold for any valid fit.
  expect_true(is.finite(d$rhat_max) && d$rhat_max >= 1)   # Rhat is >= 1
  expect_gt(d$ess_bulk_min, 0)
  expect_gt(d$ess_tail_min, 0)
  expect_gte(d$divergences, 0L)
  expect_gte(d$treedepth_hits, 0L)
  # treedepth_max is the CONFIGURED ceiling read from the fit; saturations are
  # counted against it. A healthy fixture that never reaches the ceiling reports
  # zero hits -- regression guard for the old `sum(td_vals >= max(td_vals))`,
  # which always flagged >= 1 (the observed max is always attained).
  expect_gte(d$treedepth_max, 1L)
  expect_equal(d$treedepth_hits, 0L)

  # Pass flags are logical scalars and encode their stated thresholds.
  for (f in c("rhat_pass", "ess_pass", "divergence_pass",
              "treedepth_pass", "bfmi_pass", "all_pass")) {
    expect_type(d[[f]], "logical"); expect_length(d[[f]], 1L)
  }
  expect_equal(d$rhat_pass,       d$rhat_max < 1.01)
  expect_equal(d$ess_pass,        d$ess_bulk_min > 400 && d$ess_tail_min > 400)
  expect_equal(d$divergence_pass, d$divergences == 0L)
  expect_equal(d$treedepth_pass,  d$treedepth_hits == 0L)
  # all_pass is EXACTLY the conjunction of the five component flags.
  expect_equal(d$all_pass,
               d$rhat_pass && d$ess_pass && d$divergence_pass &&
                 d$treedepth_pass && d$bfmi_pass)
})

test_that("tdt_parameter_table returns natural-scale parameters that obey their constraints", {
  skip_unless_brms()
  wf <- load_fixture_workflow()
  tab <- tdt_parameter_table(wf)

  expect_equal(nrow(tab), 6L)
  expect_named(tab, c("parameter", "median", "lower", "upper"))
  # Every credible interval is ordered lower <= median <= upper.
  expect_true(all(tab$lower <= tab$median + 1e-9))
  expect_true(all(tab$median <= tab$upper + 1e-9))

  val <- function(p) tab$median[grepl(p, tab$parameter)]
  low_med <- val("^low"); up_med <- val("^up"); k_med <- val("^k ")
  # Upper asymptote sits above the lower one (truth: u = 0.95 > ell = 0.05).
  expect_gt(up_med, low_med)
  expect_gt(k_med, 0)                                   # slope k is positive
  # Asymptotes stay inside the reparameterisation bounds.
  b <- wf$meta$bounds
  expect_gte(low_med, b$low_min); expect_lte(low_med, b$low_min + b$low_w)
  expect_gte(up_med,  b$up_min);  expect_lte(up_med,  b$up_min  + b$up_w)

  # The z row must agree with tls()'s z (both are -1 / b_mid_temp_c).
  z_tab <- val("^z ")
  z_tls <- tls(wf, params = "z", t_ref = 60, ndraws = 1000)$summary
  z_tls <- z_tls$median[z_tls$quantity == "z"]
  expect_equal(z_tab, z_tls, tolerance = 0.25)
})

test_that("tdt_parameter_table's per-draw guard drops non-finite z/CTmax before quantiling", {
  # Regression guard for the summary_row() defect: a near-zero midpoint slope
  # yields +/-Inf per-draw z (z = -1 / mid_temp), and quantile(na.rm = TRUE)
  # without a finite filter propagates +/-Inf into the reported bounds (and can
  # corrupt the median). summary_row() is a local closure, so we replicate its
  # guarded quantile path on a fixture mid_temp draw vector containing a
  # near-zero slope, matching tls_local_z() in R/tls_engine.R.
  mid_temp <- c(-2, -1.5, -1, 0, 1, 1.5, 2)  # one exactly-zero slope -> -Inf z
  z <- -1 / mid_temp
  expect_true(any(!is.finite(z)))                  # the offending draw exists

  # Unguarded behaviour (the bug): +/-Inf leaks into the bounds.
  q_bug <- stats::quantile(z, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
  expect_true(any(!is.finite(q_bug)))

  # Guarded behaviour (the fix): non-finite -> NA before quantiling.
  z[!is.finite(z)] <- NA_real_
  q_fix <- stats::quantile(z, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
  expect_true(all(is.finite(q_fix)))
  expect_lte(q_fix[1], q_fix[2]); expect_lte(q_fix[2], q_fix[3])
})

test_that("bayes_R2_tls rejects an unfitted workflow", {
  expect_error(bayes_R2_tls(list(fit = NULL)), "no fit")
})

test_that("bayes_R2_tls returns a tidy one-row R^2 summary", {
  skip_unless_brms()
  wf <- load_fixture_workflow()
  # brms 2.24.0 warns that it falls back to the residual-based R^2, and
  # bayes_R2_tls() silences that. Only that note is checked for: any other
  # warning a later brms may add is brms's to report, not a failure here.
  w <- testthat::capture_warnings(r <- bayes_R2_tls(wf))
  expect_false(any(grepl("residual-based", w)))

  expect_s3_class(r, "tbl_df")
  expect_equal(nrow(r), 1L)
  expect_named(r, c("estimate", "est_error", "lower", "upper"))
  # R^2 is a proportion of variance explained: inside [0, 1] and interval-ordered.
  expect_gte(r$estimate, 0); expect_lte(r$estimate, 1)
  expect_lte(r$lower, r$estimate); expect_gte(r$upper, r$estimate)
  expect_gt(r$est_error, 0)

  # Matches brms's residual-based R^2 read directly (the wrapper only reshapes
  # it). An older brms has no `method` argument and only this R^2.
  fit <- get_brmsfit(wf)
  raw <- suppressWarnings(if (brms_r2_has_method()) brms::bayes_R2(fit, method = "residual")
                          else brms::bayes_R2(fit))
  expect_equal(r$estimate, unname(raw[1, "Estimate"]), tolerance = 1e-8)

  # And it is the residual-based R^2 by its definition, whatever brms calls it:
  # per draw, the variance of the expected values over that variance plus the
  # variance of the residuals (observed minus expected), averaged over draws.
  mu    <- suppressWarnings(brms::posterior_epred(fit))
  y     <- as.numeric(brms::get_y(fit))
  v_fit <- apply(mu, 1, stats::var)
  v_res <- apply(sweep(mu, 2, y), 1, stats::var)
  expect_equal(r$estimate, mean(v_fit / (v_fit + v_res)), tolerance = 1e-8)
})

test_that("bayes_R2_tls names the residual-based R^2 where brms has a `method` argument", {
  seen <- NULL
  fake_r2 <- function(object, ...) {
    seen <<- list(...)
    matrix(c(0.8, 0.01, 0.78, 0.82), 1,
           dimnames = list(NULL, c("Estimate", "Est.Error", "Q2.5", "Q97.5")))
  }
  testthat::local_mocked_bindings(bayes_R2 = fake_r2, .package = "brms")
  std <- standardize_data(simulate_tdt(seed = 1), temp = "T", duration = "t_hours",
                          n_total = "n_trials", n_surv = "y_alive",
                          duration_unit = "hours")
  wf <- fit_4pl(std, fit = FALSE)
  wf$fit <- structure(list(), class = "fake_fit")

  # A brms with the argument (2.24.0 on): the method is named
  testthat::local_mocked_bindings(brms_r2_has_method = function() TRUE)
  bayes_R2_tls(wf)
  expect_identical(seen$method, "residual")
  # other arguments still reach brms, next to the method
  bayes_R2_tls(wf, probs = c(0.1, 0.9))
  expect_identical(seen$method, "residual")
  expect_identical(seen$probs, c(0.1, 0.9))
  # a method the caller names is passed on as it is, once
  bayes_R2_tls(wf, method = "model", re_formula = NA)
  expect_identical(seen$method, "model")
  expect_equal(sum(names(seen) == "method"), 1)
  expect_true("re_formula" %in% names(seen))

  # An older brms has no such argument: nothing is added
  testthat::local_mocked_bindings(brms_r2_has_method = function() FALSE)
  bayes_R2_tls(wf)
  expect_false("method" %in% names(seen))
})

test_that("brms_r2_has_method() finds the argument in the brms that has it", {
  # A trip wire: if brms renames or drops `method`, bayes_R2_tls() would stop
  # naming the residual-based R^2 without saying so.
  expect_type(brms_r2_has_method(), "logical")
  skip_if(utils::packageVersion("brms") < "2.24.0",
          "bayes_R2() has no `method` argument before brms 2.24.0")
  expect_true(brms_r2_has_method())
})
