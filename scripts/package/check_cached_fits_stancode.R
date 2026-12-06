#!/usr/bin/env Rscript
# Two read-only gates for the cached brms fits in output/models/.
#
# Pass 1 -- brms stability. Regenerate each cached fit's Stan code from its own
#   STORED formula, priors and data with the installed brms and compare it with
#   the code the fit was compiled from. A difference means a brms update alone
#   would make file_refit = "on_change" refit that model.
#
# Both passes decide "would refit" with brms's own rule, the one brm() applies
# for file_refit = "on_change": the Stan code with comments and spacing taken
# out, and the Stan data. The raw code cannot be compared across brms versions,
# because its first line reads "// generated with brms <version>", so after any
# brms update every fit would look different although none would be refitted.
#
# Pass 2 -- builder regression. Rebuild every fit the supplement creates with
#   fit_4pl(..., file = file.path(models_dir, "<name>")) from the supplement's
#   OWN call (parsed from ms/supplement.qmd, so this list cannot drift from the
#   document), using the WORKING-TREE package, and compare the Stan code brms
#   would generate with the cached fit's. A difference means the package now
#   builds a different model for that call, and the next supplement render
#   would refit it. Data come from the cached fit (fit$data); the duration unit
#   and response type come from the supplement's standardize_data() call for
#   the data object; symbols such as `prior = priors_sex` are resolved from the
#   supplement's own assignment, with its data argument replaced.
#
#   Rscript scripts/package/check_cached_fits_stancode.R
suppressPackageStartupMessages(library(brms))
root       <- here::here()
models_dir <- file.path(root, "output", "models")
# Lines of Stan code without comments or blank lines
code_lines <- function(x) {
  x <- gsub("(?s)/\\*.*?\\*/", "", x, perl = TRUE)             # block comments
  l <- trimws(sub("//.*$", "", strsplit(x, "\n")[[1]]))            # line comments
  l[nzchar(l)]
}
first_diff <- function(a, b) {
  a <- code_lines(a); b <- code_lines(b)
  i <- which(a[seq_len(min(length(a), length(b)))] != b[seq_len(min(length(a), length(b)))])[1]
  if (is.na(i)) sprintf("code lines %d vs %d", length(a), length(b))
  else sprintf("code line %d: cached `%s` | now `%s`", i, a[i], b[i])
}
# Would brm(file_refit = "on_change") refit `fit`, given the Stan code and Stan
# data the model would be built from now? brms keeps the rule in an internal
# function. If a later brms drops it, fall back to comparing the code without
# comments and spacing, which is the part of the rule that matters here.
would_refit <- function(fit, scode, sdata = NULL) {
  rule <- get0("brmsfit_needs_refit", envir = asNamespace("brms"), inherits = FALSE)
  if (is.function(rule)) {
    return(isTRUE(suppressMessages(rule(fit, scode = scode, sdata = sdata, silent = TRUE))))
  }
  squash <- function(x) gsub("\\s+", "", paste(code_lines(x), collapse = ""))
  !identical(squash(brms::stancode(fit)), squash(scode))
}
# One status per fit: "identical" (same text), "same model" (only comments or
# spacing differ, no refit), "WOULD REFIT" with the first differing line of
# code, or the error message.
code_status <- function(fit, now, sdata = NULL) {
  if (startsWith(now, "ERROR")) return(now)
  old <- brms::stancode(fit)
  if (identical(old, now)) return("identical")
  refit <- tryCatch(would_refit(fit, now, sdata), error = function(e) e)
  if (inherits(refit, "error")) return(paste("ERROR:", conditionMessage(refit)))
  if (refit) paste("WOULD REFIT,", first_diff(old, now)) else "same model (comments only)"
}
tally <- function(status) {
  sprintf("%d identical, %d same model (comments only), %d would refit, %d errors or other",
          sum(status == "identical"), sum(status == "same model (comments only)"),
          sum(startsWith(status, "WOULD REFIT")),
          sum(!status %in% c("identical", "same model (comments only)") &
                !startsWith(status, "WOULD REFIT")))
}

## ---- Pass 1: brms stability -------------------------------------------------
files <- list.files(models_dir, pattern = "\\.rds$", full.names = TRUE)
pass1 <- do.call(rbind, lapply(files, function(f) {
  x <- tryCatch(readRDS(f), error = function(e) NULL)
  # fit_4pl(file = ) hands `file` to brms::brm(), so the cache holds the
  # brmsfit itself; a bayes_tls workflow wraps one in $fit.
  fit <- if (inherits(x, "brmsfit")) x else if (inherits(x, "bayes_tls")) x$fit else NULL
  if (is.null(fit)) return(data.frame(file = basename(f), status = "not a brms fit"))
  now   <- tryCatch(suppressWarnings(
                      brms::make_stancode(fit$formula, data = fit$data,
                                          prior = fit$prior, data2 = fit$data2)),
                    error = function(e) paste("ERROR:", conditionMessage(e)))
  sdata <- tryCatch(suppressWarnings(
                      brms::make_standata(fit$formula, data = fit$data,
                                          prior = fit$prior, data2 = fit$data2)),
                    error = function(e) NULL)
  data.frame(file = basename(f), fitted_with = as.character(fit$version$brms),
             status = code_status(fit, now, sdata))
}))
cat("== Pass 1: stored formula/priors/data -> Stan code with brms",
    as.character(utils::packageVersion("brms")), "\n")
print(pass1, row.names = FALSE, right = FALSE)
fitted1 <- pass1$status[pass1$status != "not a brms fit"]
cat(sprintf("\nPass 1: %d fitted workflows: %s\n\n", length(fitted1), tally(fitted1)))

## ---- Pass 2: builder regression (working-tree package) ----------------------
suppressPackageStartupMessages(devtools::load_all(root, helpers = FALSE, quiet = TRUE))
source(file.path(root, "scripts", "package", "supplement_fits.R"))
pass2 <- lapply(supplement_cached_fits(root, models_dir), function(e) {
  if (!identical(e$status, "ok"))
    return(data.frame(fit = e$name, line = e$line, status = e$status))
  wf  <- supplement_workflow(e)
  now <- tryCatch(suppressWarnings(do.call(brms::make_stancode,
           c(list(wf$formula, data = e$fit$data, prior = wf$prior,
                  data2 = e$fit$data2), e$stan_args))),
           error = function(err) paste("ERROR:", conditionMessage(err)))
  sdata <- tryCatch(suppressWarnings(do.call(brms::make_standata,
             c(list(wf$formula, data = e$fit$data, prior = wf$prior,
                    data2 = e$fit$data2), e$stan_args))),
             error = function(err) NULL)
  data.frame(fit = e$name, line = e$line, status = code_status(e$fit, now, sdata))
})
pass2 <- do.call(rbind, pass2)
cat("== Pass 2: supplement fit_4pl() calls rebuilt with the working-tree package\n")
print(pass2, row.names = FALSE, right = FALSE)
cat(sprintf("\nPass 2: %d supplement fits: %s\n", nrow(pass2), tally(pass2$status)))
