# Golden fixtures for the model builders: for each configuration in
# helper-golden.R the formulas, the prior table and the brms-generated Stan code
# are frozen under tests/testthat/golden/ (not fixtures/, which .Rbuildignore
# drops from the tarball). Any change to what fit_4pl(fit = FALSE) and its
# siblings produce fails here. This is the "nothing changed" gate for the
# alternative-models work: brms's file_refit = "on_change" compares Stan code,
# so a drifted string would silently refit every cached case-study model
# (scripts/package/check_cached_fits_stancode.R checks those fits directly).
#
# Two layers:
#   * the formulas as base R deparses them and the prior table's defining
#     columns. These do not depend on brms and are always compared.
#   * brms's own rendering: its printed formula, the full prior table and the
#     Stan code without the first line, in which brms writes its version. Under
#     a brms version listed in golden_brms_same() (helper-golden.R) a difference
#     fails. Under any other brms version a difference may be brms's doing, so
#     the test does not fail: it is skipped with a message that names the
#     configurations. Where such a version renders the same thing, everything
#     is compared, and the test then says that the version can be listed.
# Skipped on CRAN. It runs under devtools::test() and in both GitHub workflows
# (R-CMD-check and test-coverage), where setup-r sets NOT_CRAN=true.
#
# Regenerate deliberately with
#   REGENERATE_GOLDEN=true devtools::test(filter = "golden")
# First run the test without that variable under a brms version listed in
# golden_brms_same(): its failures name the configurations that changed and
# show the difference. Then regenerate under that brms. Every fixture is
# rewritten, so `git status` lists all of them unless brms and R are the
# versions that wrote them. Regenerating under an unlisted brms moves the
# fixtures to that brms's rendering and needs an edit of the list
# (helper-golden.R says when to do that).

test_that("builder outputs match the golden fixtures", {
  skip_on_cran()
  skip_if_not_installed("brms")
  regen <- identical(Sys.getenv("REGENERATE_GOLDEN"), "true")
  cfgs  <- golden_configs()
  installed <- as.character(utils::packageVersion("brms"))
  differs   <- character()
  for (nm in names(cfgs)) {
    path <- file.path(golden_dir(), paste0(nm, ".rds"))
    now  <- golden_snapshot(cfgs[[nm]]$build())
    if (regen) {
      dir.create(golden_dir(), showWarnings = FALSE, recursive = TRUE)
      saveRDS(now, path)
      succeed()
      next
    }
    expect_true(file.exists(path), info = paste("missing golden fixture", nm))
    if (!file.exists(path)) next
    gold <- readRDS(path)
    expect_identical(now$formula_parts, gold$formula_parts,
                     info = paste(nm, "formulas"))
    expect_identical(now$prior_core, gold$prior_core,
                     info = paste(nm, "prior table"))
    if (golden_verdict(now, gold) == "unknown") {
      differs <- c(differs, nm)
      next
    }
    r_now  <- golden_rendered(now)
    r_gold <- golden_rendered(gold)
    expect_identical(r_now$formula, r_gold$formula,
                     info = paste(nm, "printed formula"))
    expect_identical(r_now$prior, r_gold$prior, info = paste(nm, "full prior"))
    expect_identical(r_now$stancode, r_gold$stancode,
                     info = paste(nm, "Stan code"))
  }
  # What could not be judged is always said. golden_verdict() leaves a
  # difference undecided only under a brms version the fixtures are not held to.
  where <- "golden_brms_same() in helper-golden.R"
  if (length(differs)) {
    skip(paste0(
      "Under brms ", installed, ", ", length(differs), " of ", length(cfgs),
      " golden configurations differ from the fixtures in a brms-rendered ",
      "view (", paste(differs, collapse = ", "), "). brms ", installed,
      " is not a version the fixtures are held to (",
      paste(golden_brms_same(), collapse = ", "), "), so the cause may be ",
      "brms or the package, and the test cannot tell which. Run it under ",
      "one of those versions: a failure there means the package changed, a ",
      "pass means brms ", installed, " renders differently (", where,
      " says what to do then)."))
  }
  if (!regen && !installed %in% golden_brms_same()) {
    skip(paste0(
      "brms ", installed, " renders all ", length(cfgs), " golden ",
      "configurations as the fixtures hold them, but it is not listed in ",
      where, ". Add it there. Until then a change in the package is reported ",
      "under brms ", installed, " as a skip, not as a failure."))
  }
})

test_that("the golden configurations cover every model", {
  models <- vapply(golden_configs(), `[[`, "", "model")
  expect_setequal(unique(models), names(tdt_models()))
})

test_that("the fixtures come from a brms version listed in golden_brms_same()", {
  files <- list.files(golden_dir(), pattern = "[.]rds$", full.names = TRUE)
  expect_length(files, length(golden_configs()))
  from     <- vapply(files, function(f) readRDS(f)$brms, character(1))
  unlisted <- sort(unique(unname(from[!from %in% golden_brms_same()])))
  expect_identical(
    unlisted, character(),
    info = paste("Fixtures were generated under a brms version that",
                 "golden_brms_same() (helper-golden.R) does not list. Add it",
                 "there, and take out any version that renders differently."))
})

test_that("golden_verdict() fails a difference only under a listed brms version", {
  snap <- function(brms, code = "model {\n}\n") {
    list(formula  = "y ~ x",
         prior    = data.frame(prior = "normal(0, 1)", class = "b"),
         stancode = paste0("// generated with brms ", brms, "\n", code),
         brms     = brms)
  }
  listed <- c("2.23.0", "2.24.0")
  gold   <- snap("2.23.0")
  other  <- function(brms) snap(brms, code = "model {\n  target += 0;\n}\n")
  # the same model: brms's version line is all that differs, under any version
  expect_identical(golden_verdict(snap("2.23.0"), gold, listed), "same")
  expect_identical(golden_verdict(snap("2.24.0"), gold, listed), "same")
  expect_identical(golden_verdict(snap("9.9.9"), gold, listed), "same")
  # another model: a failure under a listed version, undecided under any other
  expect_identical(golden_verdict(other("2.23.0"), gold, listed), "changed")
  expect_identical(golden_verdict(other("2.24.0"), gold, listed), "changed")
  expect_identical(golden_verdict(other("9.9.9"), gold, listed), "unknown")
  # each of the three brms-rendered views counts
  f <- snap("2.24.0")
  f$formula <- "y ~ z"
  expect_identical(golden_verdict(f, gold, listed), "changed")
  p <- snap("2.24.0")
  p$prior$prior <- "normal(0, 2)"
  expect_identical(golden_verdict(p, gold, listed), "changed")
})

test_that("golden_code_body() drops brms's version line and nothing else", {
  body <- "functions {\n}\n// generated with brms 2.24.0\ndata {\n  int N;  // rows\n}\n"
  expect_identical(golden_code_body(paste0("// generated with brms 2.24.0\n", body)),
                   body)
  expect_identical(golden_code_body(paste0("// generated with brms 2.23.0\n", body)),
                   body)
  # no version line, or a first line that is something else: nothing is dropped
  expect_identical(golden_code_body(body), body)
  other <- paste0("// some other comment\n", body)
  expect_identical(golden_code_body(other), other)
})
