# Tests for derive_tdt_landscape() (R/tdt_landscape.R). The function builds a
# dense default temperature x duration grid and hands it to the same worker as
# predict_survival_curves() (tdt_survival_grid()). We check the default grid
# construction, the physical constraints on the returned surface, and that the
# grid is not altered (identical output to a direct predict_survival_curves()
# call on the same grid). Gated behind RUN_BRMS_TESTS.

test_that("derive_tdt_landscape rejects an unfitted workflow", {
  expect_error(derive_tdt_landscape(list(fit = NULL)), "NULL")
})

test_that("default duration grid is linearly spaced (regular for geom_raster)", {
  # Fast-tier regression for the uneven-raster bug: the default duration grid
  # must be evenly spaced on the LINEAR axis, not log-spaced. Stub out the fit
  # check and the worker so no brms model is needed; just capture the grid
  # derive_tdt_landscape() constructs.
  wf <- list(fit = TRUE, data = data.frame(temp = c(30, 40),
                                            duration = c(1, 60)))
  grid_of <- function(wf) {
    captured <- NULL
    testthat::with_mocked_bindings(
      has_fit = function(...) TRUE,
      tdt_survival_grid = function(object, temps, durations, ...) {
        captured <<- list(durations = durations, more = list(...))
        list(summary = NULL)
      },
      derive_tdt_landscape(wf)
    )
    captured
  }
  captured <- grid_of(wf)$durations
  expect_length(captured, 120L)
  expect_equal(range(captured), c(1, 60), tolerance = 1e-8)
  expect_equal(stats::sd(diff(captured)), 0, tolerance = 1e-8)   # even (linear)

  # The grid is in minutes. For data recorded in hours the same data range, 1 to
  # 60 hours, is 60 to 3600 minutes, and the worker is told that one unit of the
  # data is 60 minutes. (A message says so the first time; it is not the point here.)
  tdt_say_again()
  wf_h <- wf; wf_h$meta <- list(duration_unit = "hours")
  got <- suppressMessages(grid_of(wf_h))
  expect_equal(range(got$durations), c(60, 3600), tolerance = 1e-8)
  expect_equal(stats::sd(diff(got$durations)), 0, tolerance = 1e-8)
  expect_identical(got$more$minutes_per_unit, 60)
  # data in minutes, or with no unit recorded, are left as they are
  wf_m <- wf; wf_m$meta <- list(duration_unit = "minutes")
  expect_equal(range(grid_of(wf_m)$durations), c(1, 60), tolerance = 1e-8)
  expect_identical(grid_of(wf_m)$more$minutes_per_unit, 1)
  expect_identical(grid_of(wf)$more$minutes_per_unit, 1)
  tdt_say_again()
})

test_that("derive_tdt_landscape passes explicit grouping to the survival predictor", {
  wf <- list(fit = TRUE, data = data.frame(temp = c(30, 40),
                                           duration = c(1, 60),
                                           grp = c("A", "B")))
  captured_by <- NULL
  testthat::with_mocked_bindings(
    has_fit = function(...) TRUE,
    tdt_survival_grid = function(object, temps, durations, by, ...) {
      captured_by <<- by
      list(summary = NULL)
    },
    {
      derive_tdt_landscape(wf, by = "grp")
    }
  )
  expect_identical(captured_by, "grp")
})

test_that("derive_tdt_landscape builds a 120x120 grid spanning the data range", {
  skip_unless_brms()
  wf  <- load_fixture_workflow()
  lsp <- derive_tdt_landscape(wf, ndraws = 200)

  expect_true(all(c("temp", "duration", "survival_median",
                    "survival_lower", "survival_upper") %in% names(lsp$summary)))
  expect_equal(nrow(lsp$summary), 120L * 120L)         # default 120 x 120

  # Default temperature grid spans the observed temperature range exactly.
  trange <- range(wf$data$temp)
  expect_equal(range(lsp$summary$temp), trange, tolerance = 1e-8)
  # Default duration grid spans the observed duration range and is evenly
  # spaced on the LINEAR axis (regular grid for geom_raster in
  # plot_tdt_landscape, which uses a linear duration axis by default).
  # The landscape is in minutes. The data are in hours.
  drange <- hours(range(wf$data$duration))
  expect_equal(range(lsp$summary$duration), drange, tolerance = 1e-6)
  ud <- sort(unique(lsp$summary$duration))
  expect_equal(stats::sd(diff(ud)), 0, tolerance = 1e-6)  # even (linear)
})

test_that("derive_tdt_landscape returns valid, monotone survival probabilities", {
  skip_unless_brms()
  wf  <- load_fixture_workflow()
  lsp <- derive_tdt_landscape(wf, ndraws = 200)

  s <- lsp$summary
  expect_true(all(s$survival_median >= 0 & s$survival_median <= 1))
  expect_true(all(s$survival_lower <= s$survival_median + 1e-9))
  expect_true(all(s$survival_median <= s$survival_upper + 1e-9))

  # Survival falls with exposure duration at a fixed temperature.
  one_temp <- s[s$temp == sort(unique(s$temp))[6], ]
  one_temp <- one_temp[order(one_temp$duration), ]
  expect_true(all(diff(one_temp$survival_median) <= 1e-8))
})

test_that("derive_tdt_landscape delegates to predict_survival_curves unchanged", {
  skip_unless_brms()
  wf <- load_fixture_workflow()
  tg <- c(31, 34, 37)
  dg <- hours(c(0.5, 5, 50))
  # Using ALL posterior draws makes both calls deterministic, so the surfaces
  # must match exactly (the landscape is predict_survival_curves on this grid).
  nd  <- posterior::ndraws(posterior::as_draws(wf$fit))
  lsp <- derive_tdt_landscape(wf, temp_grid = tg, duration_grid = dg, ndraws = nd)
  psc <- predict_survival_curves(wf, temps = tg, durations = dg, ndraws = nd)
  expect_equal(lsp$summary, psc$summary)
})
