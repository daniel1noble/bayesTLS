#!/usr/bin/env Rscript
# Compare freqTLS and bayesTLS on one simulated dataset.
#
#   Rscript scripts/package/compare_freqtls_bayestls.R
#
# One dataset with a known truth. The same model in both packages: CTmax and z
# estimated directly, constant low, up and k, beta-binomial counts (the default
# family of both). The estimates are then put side by side with the truth.
#
# Needs the latest freqTLS release (1.3.0 on 10 Dec 2026), installed below.
# The two packages export the same function names, so every call is prefixed.
# Run from the repository, top to bottom. It takes under a minute. The table is
# saved as output/package_checks/freqtls_bayestls_comparison.csv.

# Always test against the latest freqTLS release. GitHub main can carry an older
# version number than the latest release, so install the release, not main.
remotes::install_github("itchyshin/freqTLS@*release", upgrade = "never")
stopifnot(packageVersion("freqTLS") >= "1.3.0")

out_dir <- here::here("output", "package_checks")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Simulate ------------------------------------------------------------------
# 7 temperatures x 5 durations x 3 replicates of 20 animals. Durations are in
# minutes and CTmax is defined at 60 minutes.
raw <- freqTLS::simulate_tls(
  temps = seq(30, 42, by = 2), times = c(30, 60, 120, 240, 480), reps = 3, n = 20,
  low = 0.02, up = 0.98, k = 5, CTmax = 36, z = 4, phi = 20,
  family = "beta_binomial", tref = 60, seed = 1
)
truth <- attr(raw, "truth")

# 2. Standardise (the same call in both packages) --------------------------------
std_f <- freqTLS::standardize_data(
  raw, temp = "temp", duration = "duration",
  n_total = "total", n_surv = "survived", duration_unit = "minutes"
)
std_b <- bayesTLS::standardize_data(
  raw, temp = "temp", duration = "duration",
  n_total = "total", n_surv = "survived", duration_unit = "minutes"
)

# 3. Fit the same model ----------------------------------------------------------
# low, up and k are written out because the defaults differ. With only ctmax and
# z given, freqTLS keeps them constant and bayesTLS lets them change with
# temperature.
time_f <- system.time(
  fit_f <- freqTLS::fit_4pl(
    std_f, ctmax = ~ 1, z = ~ 1, low = ~ 1, up = ~ 1, k = ~ 1, t_ref = 60
  )
)
time_b <- system.time(
  fit_b <- bayesTLS::fit_4pl(
    std_b, ctmax = ~ 1, z = ~ 1, low = ~ 1, up = ~ 1, k = ~ 1, t_ref = 60,
    chains = 4, iter = 4000, seed = 1, refresh = 0
  )
)

# 4. CTmax and z -------------------------------------------------------------------
# freqTLS gives the maximum-likelihood estimate with a 95% profile-likelihood
# interval. bayesTLS gives the posterior median with a 95% credible interval.
# Both tables call the estimate "median".
print(freqTLS::tls(fit_f))
print(bayesTLS::tls(fit_b, t_ref = 60))

# 5. Every parameter, side by side with the truth -----------------------------------
par_f <- freqTLS::tdt_parameter_table(fit_f)
par_b <- bayesTLS::tdt_parameter_table(fit_b)
par_b$parameter <- sub(" .*", "", par_b$parameter) # "z (°C)" becomes "z"

# bayesTLS leaves phi out of its table, so it is read from the brms fit.
phi_b <- brms::posterior_summary(
  bayesTLS::get_brmsfit(fit_b), variable = "phi", probs = c(0.025, 0.5, 0.975)
)

pars <- c("CTmax", "z", "low", "up", "k", "phi")
f <- par_f[match(pars, par_f$parameter), ]
b <- par_b[match(pars, par_b$parameter), ]
comparison <- data.frame(
  parameter   = pars,
  truth       = unlist(truth[pars]),
  freq        = f$median,
  freq_lower  = f$lower,
  freq_upper  = f$upper,
  bayes       = c(b$median[1:5], phi_b[, "Q50"]),
  bayes_lower = c(b$lower[1:5], phi_b[, "Q2.5"]),
  bayes_upper = c(b$upper[1:5], phi_b[, "Q97.5"]),
  row.names   = NULL
)
comparison$freq_minus_bayes <- comparison$freq - comparison$bayes

print(comparison, digits = 3)
cat(sprintf(
  "freqTLS %s fitted in %.2f s. bayesTLS %s fitted in %.1f s.\n",
  packageVersion("freqTLS"), time_f[["elapsed"]],
  packageVersion("bayesTLS"), time_b[["elapsed"]]
))
write.csv(
  comparison, file.path(out_dir, "freqtls_bayestls_comparison.csv"),
  row.names = FALSE
)
