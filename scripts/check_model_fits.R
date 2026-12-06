#!/usr/bin/env Rscript
# Which model fits do the documents read? Run before publishing to OSF (scripts/osf_publish.R).
#
#   Rscript scripts/check_model_fits.R
#
# Parses the R code of ms/ms.qmd and ms/supplement.qmd (knitr::purl), finds every
# file.path(models_dir, ...) and here::here("output", "models", ...) call, and evaluates its file
# argument when it is built from literals (c, paste, paste0, rep, sprintf). The manuscript reads one
# set of fits in a loop over a vector of names, so that vector is added by hand below. It then
# compares the fits the documents read with scripts/model_fits.R (the fits on OSF), the fits git
# tracks, and the files in output/models. Files in output/models that no document reads can be moved
# to output/models_archive.

source(here::here("scripts", "model_fits.R"))   # MODEL_FITS

code_of <- function(f) {
  tmp <- tempfile(fileext = ".R")
  suppressMessages(knitr::purl(here::here(f), output = tmp, documentation = 0, quiet = TRUE))
  readLines(tmp)
}
lit_env <- list2env(list(c = c, paste0 = paste0, paste = paste, rep = rep, sprintf = sprintf),
                    parent = emptyenv())
found <- character(0); unresolved <- character(0)
walk <- function(e) {
  if (!is.call(e)) return(invisible())
  fn   <- paste(deparse(e[[1]]), collapse = "")
  args <- as.list(e)[-1]
  hit  <- NULL
  if (fn == "file.path" && length(args) >= 2 && identical(args[[1]], as.name("models_dir"))) hit <- args[-1]
  if (fn %in% c("here::here", "here") && length(args) >= 3 &&
      identical(args[[1]], "output") && identical(args[[2]], "models")) hit <- args[-(1:2)]
  if (!is.null(hit)) {
    v <- tryCatch(as.character(eval(as.call(c(as.name("paste0"), hit)), lit_env)), error = function(err) NULL)
    if (is.null(v)) unresolved <<- c(unresolved, paste(deparse(e), collapse = " ")) else found <<- c(found, v)
  }
  for (a in args) if (!missing(a)) walk(a)
}
for (f in c("ms/ms.qmd", "ms/supplement.qmd")) for (e in parse(text = code_of(f), keep.source = FALSE)) walk(e)

# The manuscript's brms and Stan version line reads these fits in a loop (ms/ms.qmd, fit_vers)
ms_loop <- c("aphid_species", "zf_oxygen_tank", "fit_leaf_recovery_4pl_cens_run_array",
             "fit_dsuzukii_mortality_4pl_F", "fit_dsuzukii_mortality_4pl_M",
             "fit_dsuzukii_mortality_sex_direct", "fit_dsuzukii_coma_4pl_temp",
             "fit_dsuzukii_fertility_4pl_tempsex")
read_by_docs <- sort(unique(c(sub("[.]rds$", "", found), ms_loop)))
tracked  <- sub("[.]rds$", "", sub("^output/models/", "", system("git ls-files output/models", intern = TRUE)))
on_disk  <- sub("[.]rds$", "", list.files(here::here("output", "models"), pattern = "[.]rds$"))
show <- function(title, x) cat(sprintf("\n%s (%d)\n", title, length(x)), if (length(x)) paste(" ", x, collapse = "\n"), "\n")

cat("Fits the documents read:", length(read_by_docs), "\n")
show("Calls whose file name could not be worked out (check by hand)", unique(unresolved))
show("Read by the documents but missing from output/models", setdiff(read_by_docs, on_disk))
show("Read by the documents but neither in model_fits.R nor tracked by git (add to model_fits.R)",
     setdiff(read_by_docs, c(MODEL_FITS, tracked)))
show("In model_fits.R but not read by the documents (remove from model_fits.R)", setdiff(MODEL_FITS, read_by_docs))
show("In output/models but not read by the documents (archive unless tracked by git)",
     setdiff(on_disk, read_by_docs))
