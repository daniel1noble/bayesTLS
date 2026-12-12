# Shared definitions for the golden builder fixtures (test-golden-stancode.R).
# Kept in a helper so a baseline can be regenerated from another checkout of the
# package (load that package, source this file and helper-simulate.R, call
# golden_snapshot() on each config) without running the test itself.

golden_dir <- function() testthat::test_path("golden")

g_std <- function() {
  standardize_data(simulate_tdt(seed = 1), temp = "T", duration = "t_hours",
                   n_total = "n_trials", n_surv = "y_alive",
                   duration_unit = "hours")
}
g_std2 <- function() {
  standardize_data(simulate_tdt_2group(seed = 2), temp = "T",
                   duration = "t_hours", n_total = "n_trials",
                   n_surv = "y_alive", duration_unit = "hours")
}
g_beta <- function() {
  standardize_data(simulate_tdt_beta(seed = 3), temp = "T",
                   duration = "t_hours", proportion = "y_prop",
                   duration_unit = "hours")
}
g_std_batch <- function() {                # midpoint random intercept
  d <- simulate_tdt(seed = 1)
  d$batch <- factor(rep(1:5, length.out = nrow(d)))
  standardize_data(d, temp = "T", duration = "t_hours", n_total = "n_trials",
                   n_surv = "y_alive", duration_unit = "hours")
}
g_std_min <- function() {                  # minutes, as in every case study
  d <- simulate_tdt(seed = 1)
  d$t_min <- d$t_hours * 60
  standardize_data(d, temp = "T", duration = "t_min", n_total = "n_trials",
                   n_surv = "y_alive", duration_unit = "minutes")
}
g_beta_plant <- function() {               # snow-gum-like: Beta + direct + RE
  d <- simulate_tdt_beta_2group(seed = 4)
  d$plant <- factor(rep(1:6, length.out = nrow(d)))
  standardize_data(d, temp = "T", duration = "t_hours", proportion = "y_prop",
                   duration_unit = "hours")
}

# One entry per frozen configuration: the model it uses and how to build it.
# Log-logistic entries were generated from the package BEFORE the
# alternative-models work (commit 5a671dc), so they pin that behaviour; the
# other models' entries pin the first version that supported them.
golden_configs <- function() {
  ll <- function(f) list(model = "log-logistic", build = f)
  list(
    mid_bb_default = ll(function() fit_4pl(g_std(), fit = FALSE)),
    mid_bb_by      = ll(function() fit_4pl(g_std2(), by = "grp", fit = FALSE)),
    mid_bb_shape   = ll(function() fit_4pl(g_std(), low = ~ 1, up = ~ temp_c,
                                           k = ~ temp_c, mid = ~ temp_c,
                                           fit = FALSE)),
    mid_binomial   = ll(function() {
      fit_4pl(g_std(), family = stats::binomial(link = "identity"), fit = FALSE)
    }),
    mid_beta       = ll(function() fit_4pl(g_beta(), fit = FALSE)),
    direct_rel_1   = ll(function() fit_4pl(g_std(), ctmax = ~ 1, z = ~ 1,
                                           fit = FALSE)),
    direct_rel_grp = ll(function() fit_4pl(g_std2(), ctmax = ~ 0 + grp,
                                           z = ~ 0 + grp, fit = FALSE)),
    direct_abs_1   = ll(function() fit_4pl(g_std(), ctmax = ~ 1, z = ~ 1,
                                           threshold = "absolute", fit = FALSE)),
    mid_fixed_asy  = ll(function() fit_4pl(g_std(), fix_asymptotes = TRUE,
                                           fit = FALSE)),
    mid_re         = ll(function() fit_4pl(g_std_batch(),
                                           random_effects = "batch",
                                           fit = FALSE)),
    direct_re_beta = ll(function() fit_4pl(g_beta_plant(),
                                           ctmax = ~ 0 + grp + (1 | plant),
                                           z = ~ 0 + grp, fit = FALSE)),
    direct_min_tref240 = ll(function() fit_4pl(g_std_min(), ctmax = ~ 1,
                                               z = ~ 1, t_ref = 240,
                                               fit = FALSE)),
    mid_bounds_sub = ll(function() fit_4pl(g_std(), bounds = c(0, 0.9),
                                           fit = FALSE)),
    direct_abs_p045 = ll(function() fit_4pl(g_std(), ctmax = ~ 1, z = ~ 1,
                                            bounds = c(0, 0.9),
                                            threshold = "absolute", p = 0.45,
                                            fit = FALSE)),
    ln_direct_abs  = list(model = "log-normal", build = function() {
      fit_lognormal(g_std(), ctmax = ~ 1, z = ~ 1, threshold = "absolute",
                    fit = FALSE)
    }),
    w1_mid_default = list(model = "weibull1", build = function() {
      fit_weibull(g_std(), fit = FALSE)
    }),
    w2_direct_grp  = list(model = "weibull2", build = function() {
      fit_weibull(g_std2(), type = 2, ctmax = ~ 0 + grp, z = ~ 0 + grp,
                  fit = FALSE)
    })
  )
}

# brms-independent views: the formulas as base R deparses them (they come from
# our own strings via stats::as.formula()) and the prior table's defining
# columns, sorted. These are compared on any brms version.
golden_formula_parts <- function(bf) {
  dep <- function(f) paste(deparse(f, width.cutoff = 500L), collapse = " ")
  pf  <- bf$pforms[order(names(bf$pforms))]
  c(main = dep(bf$formula), vapply(pf, dep, character(1)),
    family = paste(bf$family$family, bf$family$link))
}
golden_prior_core <- function(pr) {
  d <- as.data.frame(pr)[, c("prior", "class", "coef", "group", "nlpar")]
  d <- d[do.call(order, unname(as.list(d))), , drop = FALSE]
  rownames(d) <- NULL
  d
}

golden_snapshot <- function(wf) {
  list(formula_parts = golden_formula_parts(wf$formula),
       prior_core    = golden_prior_core(wf$prior),
       # brms-rendered views, compared through golden_rendered().
       # suppressWarnings: brms reports unused global `b` priors for
       # intercept-only direct configs (pre-existing, harmless).
       formula       = utils::capture.output(print(wf$formula)),
       prior         = as.data.frame(wf$prior),
       stancode      = suppressWarnings(
         brms::make_stancode(wf$formula, data = wf$data, prior = wf$prior,
                             data2 = wf$data2)),
       # the brms that rendered the three views above
       brms          = as.character(utils::packageVersion("brms")))
}

# The brms versions the fixtures are held to: versions known to render every
# configuration exactly as the fixtures hold it. Under one of them any
# difference in a brms-rendered view fails the test: the same brms rendered it
# differently before, so the package changed (or the session sets a brms option
# that alters the generated code, such as brms.threads or brms.normalize).
# Under any other brms version a difference may be brms's doing, and the test
# reports a skip instead.
#
# Keeping this list is the one manual step.
#   * A new brms release. Run devtools::test(filter = "golden") under it.
#       - The test says the release renders everything as the fixtures hold
#         it: add its version here. Until then a change in the package is only
#         a skip under that release, not a failure.
#       - The test says some configurations differ: run it under a listed
#         version. If it fails there too, the package changed. If it passes
#         there, the release renders differently. A fixture holds one
#         rendering, so to hold the fixtures to the release, regenerate under
#         it and make it the only version listed here. Older brms versions
#         then report a skip.
#   * A deliberate change to a model. Regenerate under a listed version (see
#     test-golden-stancode.R). Every listed version stays strict. If another
#     listed version then fails although nothing else changed, the two render
#     the new model differently: keep the one the GitHub workflows install,
#     regenerate under it, and take the other out of this list.
#   * The fixtures must come from a listed version. A test checks this, so
#     regenerating under an unlisted brms fails until this list is edited.
# 2.24.1 added on 13 Dec 2026. The GitHub workflows installed it, and the test there
# reported that it renders all 17 configurations exactly as the fixtures hold them.
golden_brms_same <- function() c("2.23.0", "2.24.0", "2.24.1")

# brms writes its own version into the first line of the Stan code it generates
# ("// generated with brms 2.24.0"). That line says nothing about the model, and
# it changes with every brms release, so the comparison leaves it out. Only that
# one line goes: every other line, comments included, is still compared.
golden_code_body <- function(code) {
  sub("^// generated with brms [^\n]*\n", "", code)
}

# The brms-rendered views of a snapshot, in the form they are compared in.
golden_rendered <- function(snap) {
  list(formula  = snap$formula,
       prior    = snap$prior,
       stancode = golden_code_body(snap$stancode))
}

# What the brms-rendered views of a new snapshot say against its fixture:
#   "same"     nothing differs;
#   "changed"  they differ under a brms version the fixtures are held to (see
#              golden_brms_same() for what that means). The test fails;
#   "unknown"  they differ under any other brms version, which may be brms's
#              doing. The test reports a skip.
golden_verdict <- function(now, gold, same = golden_brms_same()) {
  if (identical(golden_rendered(now), golden_rendered(gold))) return("same")
  if (now$brms %in% same) "changed" else "unknown"
}
