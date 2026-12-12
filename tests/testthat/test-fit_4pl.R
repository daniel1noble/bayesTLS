test_that("make_4pl_formula returns a brmsformula with the expected structure", {
  f <- make_4pl_formula()
  expect_s3_class(f, "brmsformula")

  # Convert all sub-formulas to strings so we can grep them.
  parts <- vapply(f$pforms, function(x) paste(deparse(x), collapse = " "),
                  character(1))
  expect_true(any(grepl("lowraw ~ temp_c", parts)))
  expect_true(any(grepl("upraw\\s*~ temp_c", parts)))
  expect_true(any(grepl("logk\\s*~ temp_c", parts)))
  expect_true(any(grepl("mid\\s*~ temp_c", parts)))
})

test_that("make_4pl_formula temp_effects controls which sub-params carry temp_c", {
  # Default: all four carry temp_c (regression guard).
  pf <- make_4pl_formula()$pforms
  expect_match(paste(deparse(pf$lowraw), collapse = " "), "temp_c")
  expect_match(paste(deparse(pf$upraw),  collapse = " "), "temp_c")
  expect_match(paste(deparse(pf$logk),   collapse = " "), "temp_c")
  expect_match(paste(deparse(pf$mid),    collapse = " "), "temp_c")

  # Constant-shape: temp_c only on mid; low/up/k are intercept-only.
  pf2 <- make_4pl_formula(temp_effects = "mid")$pforms
  expect_equal(paste(deparse(pf2$lowraw), collapse = " "), "lowraw ~ 1")
  expect_equal(paste(deparse(pf2$upraw),  collapse = " "), "upraw ~ 1")
  expect_equal(paste(deparse(pf2$logk),   collapse = " "), "logk ~ 1")
  expect_match(paste(deparse(pf2$mid),    collapse = " "), "mid ~ temp_c")

  # Constant-shape keeps random intercepts on mid.
  pf3 <- make_4pl_formula(temp_effects = "mid",
                          random_effects = "Date")$pforms
  expect_match(paste(deparse(pf3$mid), collapse = " "), "\\(1 \\| Date\\)")

  # mid is mandatory.
  expect_error(make_4pl_formula(temp_effects = c("low", "up")),
               "mid.*must always carry")
})

test_that("make_4pl_formula with random_effects expands mid sub-model", {
  f <- make_4pl_formula(random_effects = c("Date", "Tank"))
  mid_form <- f$pforms$mid
  expect_true(grepl("\\(1 \\| Date\\)", paste(deparse(mid_form), collapse = " ")))
  expect_true(grepl("\\(1 \\| Tank\\)", paste(deparse(mid_form), collapse = " ")))
})

test_that("make_4pl_formula with PSII bounds bakes lower/upper into rhs", {
  f <- make_4pl_formula(lower = 0.85, upper = 1)
  main <- paste(deparse(f$formula), collapse = " ")
  # The constants in the rhs reflect the disjoint asymptote intervals.
  expect_true(grepl("0\\.851", main))
  expect_true(grepl("0\\.926", main))
})

test_that("fit_4pl(fit = FALSE) returns a bayes_tls without fitting", {
  raw <- data.frame(
    temperature_C = rep(c(30, 32, 34), each = 3),
    exposure_h    = rep(c(1, 2, 4), times = 3),
    n             = 30L,
    alive         = c(29, 25, 5, 30, 18, 2, 28, 10, 1)
  )
  std <- standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                          n_total = "n", n_surv = "alive")

  wf <- fit_4pl(std, fit = FALSE)
  expect_s3_class(wf, "bayes_tls")
  expect_null(wf$fit)
  expect_false(has_fit(wf))
  expect_s3_class(wf$formula, "brmsformula")
  expect_s3_class(wf$prior,   "brmsprior")
  expect_equal(wf$meta$lower, 0)
  expect_equal(wf$meta$upper, 1)
})

test_that("fit_4pl errors are clean when called on bad input", {
  # No random_effects → mid sub-model should still be 'mid ~ temp_c'
  f <- make_4pl_formula(random_effects = NULL)
  expect_equal(paste(deparse(f$pforms$mid), collapse = " "),
               "mid ~ temp_c")
})

test_that("make_4pl_formula default count response is unchanged", {
  f    <- make_4pl_formula()
  main <- paste(deparse(f$formula), collapse = " ")
  expect_true(grepl("n_surv \\| trials\\(n_total\\)", main))
})

test_that("make_4pl_formula Beta(identity) has no trials and no logit wrapper", {
  f    <- make_4pl_formula(family = brms::Beta(link = "identity"),
                           response_var = "survival")
  main <- paste(deparse(f$formula), collapse = " ")
  expect_true(grepl("^survival ~", main))
  expect_false(grepl("trials", main))
  expect_false(grepl("n_surv", main))
  # identity: the 4PL is the mean, so no `~ logit(` wrapper. (The reparam still
  # contains `inv_logit(` on the asymptotes, so match the wrapper specifically.)
  expect_false(grepl("~ logit\\(", main))
  expect_true(grepl("1 \\+ exp\\(exp\\(logk", main))   # 4PL structure present
})

test_that("make_4pl_formula Beta(logit) wraps the 4PL in logit()", {
  f    <- make_4pl_formula(family = brms::Beta(link = "logit"),
                           response_var = "survival")
  main <- paste(deparse(f$formula), collapse = " ")
  expect_true(grepl("survival ~ logit\\(", main))
})

test_that("fit_4pl(fit = FALSE) on proportion data builds a Beta workflow", {
  raw <- data.frame(
    temperature_C = rep(c(30, 32, 34), each = 3),
    exposure_h    = rep(c(1, 2, 4), times = 3),
    fvfm          = c(0.95, 0.6, 0.1, 0.9, 0.4, 0.05, 0.8, 0.3, 0.02)
  )
  std <- standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                          proportion = "fvfm")

  wf <- fit_4pl(std, fit = FALSE)
  expect_s3_class(wf, "bayes_tls")
  expect_equal(wf$meta$response_type, "proportion")
  expect_equal(wf$meta$family, "beta")
  expect_equal(wf$meta$link,   "identity")
  expect_true(any(wf$prior$class == "phi"))     # Beta carries a precision prior
  main <- paste(deparse(wf$formula$formula), collapse = " ")
  expect_true(grepl("^survival ~", main))
})

test_that("direct ctmax/z with intercept + multiple random effects builds (no dangling +)", {
  # Regression: rhs_fixed_vars() used to leave a dangling "1 +" when an intercept
  # was followed by >1 random-effect term, so `~ 1 + (1|a) + (1|b)` crashed
  # group_vars extraction with "unexpected end of input".
  set.seed(1)
  raw <- expand.grid(temperature_C = c(34, 38, 42), exposure_h = c(1, 2, 4),
                     a = c("a1", "a2"), b = c("b1", "b2"))
  raw$n     <- 20L
  raw$alive <- rbinom(nrow(raw), 20, 0.5)
  std <- standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                          n_total = "n", n_surv = "alive")

  expect_no_error(
    wf <- fit_4pl(std, ctmax = ~ 1 + (1 | a) + (1 | b),
                  z = ~ 1 + (1 | a) + (1 | b), fit = FALSE))
  expect_equal(wf$meta$parameterization, "direct")
  expect_equal(wf$meta$group_vars, character(0))   # intercept + REs only -> no moderator
  expect_false(wf$meta$grouped)
  # random-effect SD priors land on CTmaxdev/logz for BOTH grouping factors
  sd_rows <- as.data.frame(wf$prior)[as.data.frame(wf$prior)$class == "sd", ]
  expect_setequal(unique(sd_rows$group), c("a", "b"))
  expect_setequal(unique(sd_rows$nlpar), c("CTmaxdev", "logz"))
})

test_that("rhs_fixed_vars strips intercept + multiple random-effect terms cleanly", {
  expect_equal(rhs_fixed_vars("1 + (1 | Day) + (1 | G_Room)"), character(0))
  expect_equal(rhs_fixed_vars("(1 | Day) + (1 | G_Room)"),     character(0))
  expect_equal(rhs_fixed_vars("0 + species + (1 | batch)"),    "species")
  expect_equal(rhs_fixed_vars("temp_c * species + (1 | Day)"), "species")
})

test_that("count families require an identity link (no silent double transform)", {
  # code-fit-003: binomial/beta_binomial with a non-identity link would make brms
  # inv_logit() an already-probability mean. Guard rejects it with a clear message.
  expect_error(make_4pl_formula(family = binomial(link = "logit")),
               "requires link = \"identity\"")
  expect_error(make_4pl_formula(family = brms::beta_binomial(link = "logit")),
               "requires link = \"identity\"")
  # identity link still builds.
  expect_s3_class(make_4pl_formula(family = binomial(link = "identity")),
                  "brmsformula")
})

test_that("string family names are coerced (identity) or rejected clearly", {
  # A bare string is a plausible mistake (ts_stage1()/brms::brm() accept them);
  # coerce known names to identity link rather than throwing a cryptic `$` error.
  f <- make_4pl_formula(family = "binomial")
  expect_s3_class(f, "brmsformula")
  expect_equal(f$family$family, "binomial")
  expect_equal(f$family$link,   "identity")

  # Unknown string -> actionable message; non-family object -> clear message.
  expect_error(make_4pl_formula(family = "poisson"),
               "not a supported string family")
  expect_error(make_4pl_formula(family = 42),
               "must be a brms family object")
})

test_that("by + explicit mid override warns with a non-circular remedy", {
  # `by=` puts the moderator on low/up/k, but an explicit `mid=` that drops it
  # pools z. The remedy must NOT just re-suggest the `by=` the user passed.
  w <- tryCatch(
    make_4pl_formula(by = "species", mid = ~ temp_c),
    warning = function(w) conditionMessage(w))
  expect_match(w, "POOLED across species")
  expect_match(w, "explicit `mid` override dropped the `by` moderator")
  expect_match(w, "mid = ~ temp_c \\* species")
  # It must not re-suggest the by= the user already supplied as the fix.
  expect_false(grepl("by = \"species\"", w))
})

test_that("direct-mode meta omits the (ignored) temp_effects, midpoint records it", {
  raw <- data.frame(
    temperature_C = rep(c(34, 38, 42), each = 3),
    exposure_h    = rep(c(1, 2, 4), times = 3),
    n             = 20L,
    alive         = c(19, 14, 3, 20, 10, 1, 18, 6, 0)
  )
  std <- standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                          n_total = "n", n_surv = "alive")

  wf_direct <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE)
  expect_null(wf_direct$meta$temp_effects)

  wf_mid <- fit_4pl(std, fit = FALSE)
  expect_setequal(wf_mid$meta$temp_effects, c("low", "up", "k", "mid"))
})

test_that("fit_4pl rejects a count family with a non-identity link override", {
  raw <- data.frame(
    temperature_C = rep(c(34, 38, 42), each = 3),
    exposure_h    = rep(c(1, 2, 4), times = 3),
    n             = 20L,
    alive         = c(19, 14, 3, 20, 10, 1, 18, 6, 0)
  )
  std <- standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                          n_total = "n", n_surv = "alive")
  expect_error(fit_4pl(std, family = binomial(link = "logit"), fit = FALSE),
               "requires link = \"identity\"")
})

# ---- Arguments that reach `...` ---------------------------------------------
# `...` goes to brms::brm(). Before, a misspelled argument (`tref`) or a
# freqTLS-only one (`fixed_low`) landed there too, and with fit = FALSE it was
# dropped without a message, so the model was built as if it had not been given.
dots_test_data <- function() {
  raw <- data.frame(
    temperature_C = rep(c(34, 38, 42), each = 3),
    exposure_h    = rep(c(1, 2, 4), times = 3),
    n             = 20L,
    alive         = c(19, 14, 3, 20, 10, 1, 18, 6, 0)
  )
  standardize_data(raw, temp = "temperature_C", duration = "exposure_h",
                   n_total = "n", n_surv = "alive")
}
# The model a brms formula describes, as text: the main formula and every
# sub-formula. (Two formula objects are never identical() as objects, because
# each keeps the environment of the call that built it.)
formula_text <- function(f) {
  txt <- function(x) paste(deparse(x), collapse = " ")
  c(main = txt(f$formula), vapply(f$pforms, txt, character(1)),
    family = paste(f$family$family, f$family$link))
}

test_that("a misspelled fitter argument is refused, with the right name suggested", {
  std <- dots_test_data()
  expect_error(fit_4pl(std, ctmax = ~ 1, z = ~ 1, tref = 240, fit = FALSE),
               "Unknown argument: `tref`. Did you mean `t_ref`", fixed = TRUE)
  expect_error(fit_4pl(std, ctmax = ~ 1, z = ~ 1, T_ref = 240, fit = FALSE), "`t_ref`")
  expect_error(fit_4pl(std, CTmax = ~ 1, fit = FALSE), "Did you mean `ctmax`")
  expect_error(fit_4pl(std, ctmax = ~ 1, Z = ~ 1, fit = FALSE), "Did you mean `z`")
  expect_error(fit_4pl(std, fix.asymptotes = TRUE, fit = FALSE), "`fix_asymptotes`")
  expect_error(fit_4pl(std, tref = 240, Lower = 0.1, fit = FALSE),
               "Unknown arguments: `tref`, `Lower`. Did you mean `t_ref`, `lower`", fixed = TRUE)
  # every fitter shares the check
  expect_error(fit_lognormal(std, ctmax = ~ 1, z = ~ 1, tref = 240, fit = FALSE), "`t_ref`")
  expect_error(fit_weibull(std, type = 2, ctmax = ~ 1, z = ~ 1, tref = 240, fit = FALSE), "`t_ref`")
  # the correctly spelled argument does what the misspelled one was meant to
  expect_equal(fit_4pl(std, ctmax = ~ 1, z = ~ 1, t_ref = 240, fit = FALSE)$meta$t_ref, 240)
})

test_that("freqTLS-only arguments are refused with what to use instead", {
  std <- dots_test_data()
  f <- function(...) fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE, ...)
  expect_error(f(fixed_low = 0.02), "fix_asymptotes = c(low = <value>)", fixed = TRUE)
  expect_error(f(fixed_up = 0.98),  "fix_asymptotes = c(up = <value>)",  fixed = TRUE)
  expect_error(f(compat = "bayesTLS_1.3.0"), "`compat` is not an argument")
  expect_error(f(method = "wald", start = list(CTmax = 36)),
               "`method`, `start` are not arguments")
  for (nm in c("trace", "quiet", "curve", "group", "left_censored", "censor_limit", "formula"))
    expect_error(do.call(f, stats::setNames(list(1), nm)), paste0("`", nm, "`"), info = nm)
  # the bayesTLS equivalent of fixed_low still works
  expect_equal(unname(f(fix_asymptotes = c(low = 0.02))$meta$fix_asymptotes[["low"]]), 0.02)
})

test_that("arguments for brms and Stan still pass through `...` untouched", {
  std   <- dots_test_data()
  plain <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE)
  extra <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE, refresh = 0, silent = 2,
                   adapt_delta = 0.99, save_pars = brms::save_pars(all = TRUE),
                   file_compress = TRUE, an_argument_nobody_has = 1)
  expect_identical(formula_text(extra$formula), formula_text(plain$formula))
  expect_identical(extra$prior,   plain$prior)
  expect_identical(extra$meta,    plain$meta)
  expect_silent(fit_lognormal(std, ctmax = ~ 1, z = ~ 1, fit = FALSE, refresh = 0))
  expect_silent(fit_weibull(std, type = 1, ctmax = ~ 1, z = ~ 1, fit = FALSE, silent = 2))

  # No argument of brms::brm(), of rstan's sampler or of cmdstanr's methods is
  # refused. This guards the two rules in tdt_check_dots() against a name that a
  # later brms or cmdstanr might add (their arguments are read from the
  # installed versions; rstan is not a declared dependency of this package, so
  # its sampler arguments are listed by hand).
  own   <- setdiff(names(formals(tdt_fit)), c("model", "..."))
  legit <- c(names(formals(brms::brm)),
             "pars", "include", "thin", "algorithm", "verbose", "show_messages",
             "sample_file", "diagnostic_file", "check_data", "open_progress",
             "refresh", "save_warmup", "chain_id", "init_r", "test_grad",
             "append_samples", "enable_random_init", "tol_rel_obj", "eval_elbo",
             "output_samples", "importance_resampling", "keep_every", "draws")
  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    m <- tryCatch(get("CmdStanModel", envir = asNamespace("cmdstanr"))$public_methods,
                  error = function(e) NULL)
    for (meth in c("sample", "variational", "pathfinder", "laplace", "optimize"))
      if (is.function(m[[meth]])) legit <- c(legit, names(formals(m[[meth]])))
  }
  legit <- setdiff(unique(legit), c(own, "...", "formula", "object"))
  expect_gt(length(legit), 20)
  for (nm in legit) expect_silent(tdt_check_dots(nm, own))
  expect_silent(tdt_check_dots(character(0), own))
  expect_silent(tdt_check_dots(NULL, own))
  expect_silent(tdt_check_dots(c("", NA), own))
})

# ---- temp_effects in the direct parameterisation ---------------------------
# It is a midpoint-parameterisation argument. With ctmax or z it was ignored
# without a message: temp_effects = "mid" (constant shapes) still gave low, up
# and k a temperature slope.
test_that("temp_effects that cannot be honoured in the direct form gives a warning", {
  std   <- dots_test_data()
  plain <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE)
  expect_warning(w <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, temp_effects = "mid", fit = FALSE),
                 "`temp_effects` is not used when `ctmax` or `z` is given", fixed = TRUE)
  expect_identical(formula_text(w$formula), formula_text(plain$formula))  # same model
  expect_identical(w$prior, plain$prior)
  expect_warning(fit_4pl(std, ctmax = ~ 1, z = ~ 1, temp_effects = c("k", "mid"), fit = FALSE),
                 "low, up still get a temperature slope", fixed = TRUE)
  expect_warning(fit_4pl(std, z = ~ 1, temp_effects = c("low", "up", "mid"), fit = FALSE),
                 "k still gets a temperature slope", fixed = TRUE)
  expect_warning(fit_lognormal(std, ctmax = ~ 1, z = ~ 1, temp_effects = "mid", fit = FALSE),
                 "temp_effects")
  expect_warning(fit_weibull(std, type = 2, ctmax = ~ 1, z = ~ 1, temp_effects = "mid", fit = FALSE),
                 "temp_effects")
  expect_warning(make_4pl_formula(ctmax = ~ 1, z = ~ 1, temp_effects = "mid"), "temp_effects")
  expect_warning(make_tdt_formula(model = "weibull1", ctmax = ~ 1, temp_effects = "mid"),
                 "temp_effects")
})

test_that("temp_effects gives no warning when nothing is being ignored", {
  std <- dots_test_data()
  # the default, and the full set written out
  expect_silent(fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE))
  expect_silent(fit_4pl(std, ctmax = ~ 1, z = ~ 1, fit = FALSE,
                        temp_effects = c("low", "up", "k", "mid")))
  # every shape left out of temp_effects has its own formula
  expect_silent(wf <- fit_4pl(std, ctmax = ~ 1, z = ~ 1, temp_effects = "mid",
                              low = ~ 1, up = ~ 1, k = ~ 1, fit = FALSE))
  expect_identical(formula_text(wf$formula),
                   formula_text(fit_4pl(std, ctmax = ~ 1, z = ~ 1, low = ~ 1, up = ~ 1,
                                        k = ~ 1, fit = FALSE)$formula))
  # fixed asymptotes are dropped from temp_effects inside the fitter; that is
  # not a request the user made, so it must not warn
  expect_silent(fit_4pl(std, ctmax = ~ 1, z = ~ 1, fix_asymptotes = TRUE, fit = FALSE))
  expect_silent(fit_4pl(std, ctmax = ~ 1, z = ~ 1, fix_asymptotes = "up", fit = FALSE))
  expect_silent(fit_4pl(std, ctmax = ~ 1, z = ~ 1, fix_asymptotes = c(low = 0.02), fit = FALSE))
  expect_silent(fit_weibull(std, type = 1, ctmax = ~ 1, z = ~ 1, fix_asymptotes = TRUE, fit = FALSE))
  # the midpoint form uses temp_effects, as before
  expect_silent(mid <- fit_4pl(std, temp_effects = "mid", fit = FALSE))
  expect_setequal(mid$meta$temp_effects, "mid")
  expect_silent(make_4pl_formula(temp_effects = "mid"))
  expect_silent(make_4pl_formula(ctmax = ~ 1, z = ~ 1))
})
