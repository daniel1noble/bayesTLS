# simulate_tls(): the simulator users call. None of these tests fits a model.
# Expected values are written from the model's definitions (or from the older
# test simulator), never by calling the function's own formula.

# One draw of the group deviations in CTmax, on the smallest possible design.
draw_b <- function(seed, ...) {
  attr(simulate_tls(temps = 36, times = 60, reps = 1, seed = seed, ...), "truth")$b
}

test_that("simulate_tls() returns the full grid with the truth attached", {
  d <- simulate_tls(temps = c(30, 34, 38), times = c(30, 120), reps = 4, n = 15,
                    seed = 1)
  expect_s3_class(d, "data.frame")
  expect_named(d, c("temp", "duration", "p", "total", "survived"))
  expect_equal(nrow(d), 3 * 2 * 4)
  expect_true(all(table(d$temp, d$duration) == 4))
  expect_true(all(d$total == 15))
  expect_true(all(d$survived >= 0 & d$survived <= 15))
  tr <- attr(d, "truth")
  expect_identical(tr[c("CTmax", "z", "low", "up", "k", "family", "tref")],
                   list(CTmax = 36, z = 4, low = 0.02, up = 0.98, k = 5,
                        family = "binomial", tref = 60))
  expect_null(tr$b)
})

test_that("the survival probability follows the definitions of CTmax and z", {
  d <- simulate_tls(temps = c(32, 36, 40), times = c(6, 60, 600), reps = 1,
                    CTmax = 36, z = 4, low = 0.1, up = 0.9, k = 5)
  p_at <- function(temp, time) d$p[d$temp == temp & d$duration == time]
  # At CTmax after tref minutes survival is halfway between low and up.
  expect_equal(p_at(36, 60), 0.5)
  # Ten times longer exposure lowers that temperature by z, ten times shorter
  # raises it by z.
  expect_equal(p_at(32, 600), 0.5)
  expect_equal(p_at(40, 6), 0.5)
  # One decade of duration past (or before) the midpoint, at fixed temperature.
  expect_equal(p_at(36, 600), 0.1 + 0.8 / (1 + exp(5)))
  expect_equal(p_at(36, 6), 0.1 + 0.8 / (1 + exp(-5)))
  # z degrees cooler is the same as one decade shorter.
  expect_equal(p_at(32, 60), p_at(36, 6))
})

test_that("simulate_tls() draws from the same curve as the test simulator", {
  old <- simulate_tdt(seed = 1)
  ts  <- truth_summary(attr(old, "truth"))
  new <- simulate_tls(temps = c(30, 33, 36), times = 60 * c(0.05, 0.5, 5, 50),
                      reps = 1, CTmax = ts$CTmax_rel_1hr, z = ts$z,
                      low = 0.05, up = 0.95, k = 6)
  key <- function(temp, minutes) paste(temp, round(minutes, 6))
  rows <- match(key(new$temp, new$duration), key(old$T, old$t_hours * 60))
  expect_false(anyNA(rows))
  expect_equal(new$p, old$p_true[rows])
})

test_that("each family draws the response it should", {
  # Every replicate at p = 0.5, so the variances have simple textbook values.
  at_half <- function(...) {
    simulate_tls(temps = 36, times = 60, reps = 4000, n = 20, seed = 1, ...)
  }
  bin <- at_half()
  expect_type(bin$survived, "integer")
  expect_equal(mean(bin$survived), 10, tolerance = 0.02)
  expect_equal(var(bin$survived), 20 * 0.25, tolerance = 0.15)

  # Beta-binomial: n p (1 - p) (1 + (n - 1) / (phi + 1)).
  bb <- at_half(family = "beta_binomial", phi = 5)
  expect_equal(mean(bb$survived), 10, tolerance = 0.02)
  expect_equal(var(bb$survived), 20 * 0.25 * (1 + 19 / 6), tolerance = 0.15)

  # Beta: p (1 - p) / (phi + 1), and no counts.
  be <- at_half(family = "beta", phi = 5)
  expect_named(be, c("temp", "duration", "p", "prop"))
  expect_true(all(be$prop >= 0 & be$prop <= 1))
  expect_equal(mean(be$prop), 0.5, tolerance = 0.02)
  expect_equal(var(be$prop), 0.25 / 6, tolerance = 0.15)
})

test_that("group deviations have the spread and correlation asked for", {
  # 4,000 independent groups: the standard error is about 1% for a standard
  # deviation and 0.01 for this correlation.
  d <- simulate_tls(temps = 36, times = 60, reps = 1, n_re_groups = 4000,
                    re_sd = 1.5, re_sd_z = 0.3, re_rho = -0.6, seed = 1)
  tr <- attr(d, "truth")
  expect_equal(sd(tr$b), 1.5, tolerance = 0.05)
  expect_equal(sd(tr$b_logz), 0.3, tolerance = 0.05)
  expect_lt(abs(cor(tr$b, tr$b_logz) - -0.6), 0.05)
  # Each row carries its own group's CTmax and z. At 36 degrees and 60 minutes
  # the curve sits b / z_g decades from the group's midpoint.
  z_g <- 4 * exp(tr$b_logz)
  expect_equal(d$p, unname(0.02 + 0.96 / (1 + exp(-5 * tr$b / z_g))))
})

test_that("re_cor correlates the deviations among groups", {
  # Fully correlated groups share one deviation (to the rounding error of the
  # matrix square root, about 1e-8).
  b <- draw_b(1, re_sd = 2, re_cor = matrix(1, 3, 3))
  expect_equal(unname(b), rep(b[[1]], 3), tolerance = 1e-6)
  expect_gt(abs(b[[1]]), 0)

  # Across many datasets the correlation among groups is the matrix given.
  A <- matrix(c(1.0, 0.8, 0.1,
                0.8, 1.0, 0.1,
                0.1, 0.1, 1.0), nrow = 3,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  B <- t(vapply(1:3000, draw_b, numeric(3), re_sd = 2, re_cor = A))
  expect_lt(max(abs(cor(B) - A)), 0.06)
  expect_equal(unname(apply(B, 2, sd)), c(2, 2, 2), tolerance = 0.05)

  # An identity matrix gives what no matrix gives: independent groups with the
  # spread and the correlation between CTmax and log(z) asked for.
  tr <- attr(simulate_tls(temps = 36, times = 60, reps = 1, re_sd = 1.5,
                          re_sd_z = 0.3, re_rho = -0.6, re_cor = diag(500),
                          seed = 1), "truth")
  expect_equal(sd(tr$b), 1.5, tolerance = 0.15)
  expect_equal(sd(tr$b_logz), 0.3, tolerance = 0.15)
  expect_lt(abs(cor(tr$b, tr$b_logz) - -0.6), 0.12)

  # A covariance matrix scales each group's variance by its diagonal entry.
  V <- t(vapply(1:3000, draw_b, numeric(2), re_sd = 1, re_cor = diag(c(1, 4))))
  expect_equal(unname(apply(V, 2, sd)), c(1, 2), tolerance = 0.05)
})

test_that("an independent part adds to the part correlated by re_cor", {
  A <- matrix(c(1.0, 0.8, 0.1,
                0.8, 1.0, 0.1,
                0.1, 0.1, 1.0), nrow = 3,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  # Every deviation of one dataset, on the smallest design: CTmax then log(z).
  draw <- function(seed) {
    tr <- attr(simulate_tls(temps = 36, times = 60, reps = 1, seed = seed, re_cor = A,
                            re_sd = 1.5, re_sd_z = 0.3, re_rho = 0.6,
                            re_sd_ind = 1, re_sd_z_ind = 0.2, re_rho_ind = -0.5),
               "truth")
    c(tr$b, tr$b_logz)
  }
  D <- t(vapply(1:4000, draw, numeric(6)))
  B <- D[, 1:3]
  C <- D[, 4:6]
  # Expected, from the definitions: the matrix part has covariance re_sd^2 * A,
  # the independent part adds re_sd_ind^2 to each group's variance only.
  S_b <- 1.5^2 * A + 1^2 * diag(3)
  S_c <- 0.3^2 * A + 0.2^2 * diag(3)
  # Within a group, CTmax and log(z) covary through both parts; between groups,
  # only through the matrix part.
  within  <- 0.6 * 1.5 * 0.3 + (-0.5) * 1 * 0.2
  between <- 0.6 * 1.5 * 0.3 * A[1, 2]
  # With 4,000 datasets the standard error of a correlation is about 0.015.
  expect_lt(max(abs(cor(B) - cov2cor(S_b))), 0.05)
  expect_lt(max(abs(cor(C) - cov2cor(S_c))), 0.05)
  expect_equal(unname(apply(B, 2, sd)), unname(sqrt(diag(S_b))), tolerance = 0.05)
  expect_equal(unname(apply(C, 2, sd)), unname(sqrt(diag(S_c))), tolerance = 0.05)
  expect_lt(abs(cor(B[, 1], C[, 1]) - within / sqrt(S_b[1, 1] * S_c[1, 1])), 0.05)
  expect_lt(abs(cor(B[, 1], C[, 2]) - between / sqrt(S_b[1, 1] * S_c[2, 2])), 0.05)
})

test_that("the independent part alone has the spread and correlation asked for", {
  # With the matrix part switched off, the deviations are the independent part:
  # no correlation among groups, and re_rho_ind (not re_rho) within a group.
  A <- matrix(c(1.0, 0.8, 0.1,
                0.8, 1.0, 0.1,
                0.1, 0.1, 1.0), nrow = 3,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  draw <- function(seed) {
    tr <- attr(simulate_tls(temps = 36, times = 60, reps = 1, seed = seed, re_cor = A,
                            re_sd = 0, re_sd_z = 0, re_rho = 0.9,
                            re_sd_ind = 1, re_sd_z_ind = 0.2, re_rho_ind = -0.5),
               "truth")
    c(tr$b, tr$b_logz)
  }
  D <- t(vapply(1:4000, draw, numeric(6)))
  B <- D[, 1:3]
  C <- D[, 4:6]
  expect_equal(unname(apply(B, 2, sd)), rep(1, 3), tolerance = 0.05)
  expect_equal(unname(apply(C, 2, sd)), rep(0.2, 3), tolerance = 0.05)
  expect_lt(abs(cor(B[, 1], C[, 1]) - -0.5), 0.05)
  expect_lt(abs(cor(B[, 1], B[, 2])), 0.05)
  expect_lt(abs(cor(B[, 1], C[, 2])), 0.05)
})

test_that("with a covariance matrix, each group's variance is re_sd^2 * diagonal + re_sd_ind^2", {
  V <- diag(c(1, 4))
  draw <- function(seed) {
    attr(simulate_tls(temps = 36, times = 60, reps = 1, seed = seed, re_cor = V,
                      re_sd = 1, re_sd_ind = 0.5), "truth")$b
  }
  B <- t(vapply(1:4000, draw, numeric(2)))
  expect_equal(unname(apply(B, 2, var)), c(1 + 0.25, 4 + 0.25), tolerance = 0.06)
})

test_that("the truth reports both parts, and the data use their sum", {
  A <- matrix(c(1, 0.5, 0.5, 1), 2, dimnames = list(c("x", "y"), c("x", "y")))
  d <- simulate_tls(temps = 36, times = 60, reps = 1, re_cor = A,
                    re_sd = 1, re_sd_z = 0.2, re_rho = 0.3,
                    re_sd_ind = 0.5, re_sd_z_ind = 0.1, re_rho_ind = -0.6,
                    seed = 1)
  tr <- attr(d, "truth")
  expect_equal(tr$b, tr$b_cor + tr$b_ind)
  expect_equal(tr$b_logz, tr$b_logz_cor + tr$b_logz_ind)
  expect_named(tr$b_ind, c("x", "y"))
  expect_true(all(tr$b_ind != 0) && all(tr$b_logz_ind != 0))
  expect_identical(tr[c("re_rho", "re_sd_ind", "re_sd_z_ind", "re_rho_ind")],
                   list(re_rho = 0.3, re_sd_ind = 0.5, re_sd_z_ind = 0.1, re_rho_ind = -0.6))
  # At 36 degrees and 60 minutes each group sits b / z_g decades from its midpoint.
  z_g <- 4 * exp(tr$b_logz)
  expect_equal(d$p, unname(0.02 + 0.96 / (1 + exp(-5 * tr$b / z_g))))

  # Without the independent part it is zero, and the deviations are the matrix part.
  tr0 <- attr(simulate_tls(re_cor = A, re_sd = 1, seed = 1), "truth")
  expect_true(all(tr0$b_ind == 0) && all(tr0$b_logz_ind == 0))
  expect_identical(tr0$b, tr0$b_cor)
})

test_that("the independent part draws random numbers only when it is used", {
  # With n = 0 and the binomial family no response is drawn, so the random
  # numbers used are the group deviations only: two per group for the matrix
  # part, and two more per group for an independent part. Datasets made
  # without the independent part are therefore the same as before it existed.
  A <- diag(3)
  state_after <- function(...) {
    simulate_tls(temps = 36, times = 60, reps = 1, n = 0, re_cor = A, seed = 7, ...)
    .Random.seed
  }
  set.seed(7); invisible(stats::rnorm(2 * 3)); two_sets  <- .Random.seed
  set.seed(7); invisible(stats::rnorm(4 * 3)); four_sets <- .Random.seed
  expect_identical(state_after(re_sd = 1), two_sets)
  expect_identical(state_after(re_sd = 1, re_sd_ind = 0, re_rho_ind = 0.3), two_sets)
  expect_identical(state_after(re_sd = 1, re_sd_ind = 0.5), four_sets)
  expect_identical(state_after(re_sd = 1, re_sd_z_ind = 0.1), four_sets)
})

test_that("group names come from re_cor and match the data", {
  A <- matrix(c(1, 0.5, 0.5, 1), 2, dimnames = list(c("wolf", "fox"), NULL))
  d <- simulate_tls(re_sd = 1, re_cor = A, re_group_name = "species", seed = 1)
  tr <- attr(d, "truth")
  expect_named(d, c("species", "temp", "duration", "p", "total", "survived"))
  expect_identical(levels(d$species), c("wolf", "fox"))
  expect_identical(dimnames(tr$re_cor), list(c("wolf", "fox"), c("wolf", "fox")))
  expect_named(tr$b, c("wolf", "fox"))
  expect_true(all(table(d$species) == 7 * 5 * 3))

  # No names on the matrix, or no matrix: groups are numbered.
  d2 <- simulate_tls(re_sd = 1, re_cor = diag(2), seed = 1)
  expect_identical(levels(d2$group), c("group1", "group2"))
  expect_identical(rownames(attr(d2, "truth")$re_cor), c("group1", "group2"))
  d3 <- simulate_tls(re_sd = 1, n_re_groups = 3, seed = 1)
  expect_identical(levels(d3$group), paste0("group", 1:3))
  expect_named(attr(d3, "truth")$b, paste0("group", 1:3))
  expect_null(attr(d3, "truth")$re_cor)
})

test_that("a seed makes the dataset reproducible", {
  expect_identical(simulate_tls(seed = 5), simulate_tls(seed = 5))
  expect_false(identical(simulate_tls(seed = 5)$survived,
                         simulate_tls(seed = 6)$survived))
})

test_that("the output goes straight into standardize_data()", {
  raw <- simulate_tls(n_re_groups = 5, re_sd = 1, re_group_name = "species",
                      seed = 1)
  expect_no_warning(
    std <- standardize_data(raw, temp = "temp", duration = "duration",
                            n_total = "total", n_surv = "survived",
                            duration_unit = "minutes",
                            random_effects = "species")
  )
  expect_equal(nrow(std), nrow(raw))
  expect_identical(levels(std$species), levels(raw$species))
  expect_identical(attr(std, "tdt_meta")$response_type, "count")
})

test_that("bad inputs are refused with a clear message", {
  expect_error(simulate_tls(low = 0.9, up = 0.5), "low < up")
  expect_error(simulate_tls(z = 0), "must be positive")
  expect_error(simulate_tls(family = "beta", phi = 0), "must be positive")
  # A spread among groups with no groups would shift the one population by a
  # deviation that the truth does not report.
  expect_error(simulate_tls(re_sd = 1), "need groups")
  expect_error(simulate_tls(re_sd_z = 0.2), "need groups")
  expect_error(simulate_tls(family = "beta_binomial"), "`phi` is needed")
  expect_error(simulate_tls(re_rho = 1.5), "between -1 and 1")
  expect_error(simulate_tls(re_sd = -1), "cannot be negative")
  expect_error(simulate_tls(re_cor = matrix(1:6, 2)), "symmetric matrix")
  expect_error(simulate_tls(re_cor = diag(3), n_re_groups = 4),
               "does not match")
  # The independent part needs a matrix, and its values are checked too.
  expect_error(simulate_tls(n_re_groups = 3, re_sd = 1, re_sd_ind = 0.5), "need `re_cor`")
  expect_error(simulate_tls(n_re_groups = 3, re_sd_z_ind = 0.1), "need `re_cor`")
  expect_error(simulate_tls(re_cor = diag(3), re_sd_ind = -1), "cannot be negative")
  expect_error(simulate_tls(re_cor = diag(3), re_rho_ind = 2), "between -1 and 1")
  expect_error(simulate_tls(re_cor = diag(3), re_rho_ind = -2), "between -1 and 1")
  expect_error(simulate_tls(n_re_groups = 3, re_rho_ind = 0.3), "need `re_cor`")
  # The edges of the allowed range are allowed.
  expect_no_error(simulate_tls(re_cor = diag(3), re_sd_ind = 1, re_sd_z_ind = 0.1,
                               re_rho_ind = 1, seed = 1))
  expect_no_error(simulate_tls(re_cor = diag(3), re_sd = 1, re_sd_z = 0.1,
                               re_rho = -1, seed = 1))
  # One number each: a vector, NA or text is refused, not recycled along the rows.
  expect_error(simulate_tls(CTmax = c(34, 38)), "`CTmax` must be one finite number")
  expect_error(simulate_tls(z = NA), "`z` must be one finite number")
  expect_error(simulate_tls(n_re_groups = 2, re_sd = "1"), "`re_sd` must be one finite number")
  expect_error(simulate_tls(family = "beta", phi = c(5, 10)), "`phi` must be one finite number")
  expect_error(simulate_tls(temps = c(30, NA)), "finite numbers")
  expect_error(simulate_tls(reps = 1.5), "whole number")
})
