# Fit the snow gum models of ms/supplement.qmd (Section 8 and the Section 11.2
# curve comparison) outside a render, so that `make supp` finds them cached
# (file_refit = "on_change") instead of spending about a day refitting.
# The code is read from the supplement's own chunks, not copied, so the fits are
# exactly the ones the supplement asks for.
#
# Usage (repository root, with a bayesTLS whose snowgum_psii has 408 rows):
#   Rscript scripts/fit_snowgum_models.R <fit> [<fit> ...]
# where each <fit> names the object the supplement assigns. Two workers in
# parallel (four chains each, leaving cores free) take about a day:
#   Rscript scripts/fit_snowgum_models.R wf_leaf wf_leaf_shape_rec wf_leaf_shape_one wf_leaf_plant
#   Rscript scripts/fit_snowgum_models.R wf_leaf_ln wf_leaf_w1 wf_leaf_w2
# The snow gum 2PL of the Section 11 asymptote comparison (added 16 Dec 2026):
#   Rscript scripts/fit_snowgum_models.R wf_leaf_2pl
# Fits are written to output/models/ under the supplement's file names. Statements
# in these chunks that need a fit this run does not make are skipped, with a note.

suppressPackageStartupMessages({ library(bayesTLS); library(brms) })
stopifnot("bayesTLS's snowgum_psii must have 408 rows (install the current package)" =
            nrow(bayesTLS::snowgum_psii) == 408)

fits_all <- c("wf_leaf", "wf_leaf_plant", "wf_leaf_shape_rec", "wf_leaf_shape_one",
              "wf_leaf_w1", "wf_leaf_w2", "wf_leaf_ln", "wf_leaf_2pl")
wanted <- commandArgs(trailingOnly = TRUE)
if (!length(wanted) || !all(wanted %in% fits_all)) {
  stop("Name one or more of: ", paste(fits_all, collapse = ", "), call. = FALSE)
}
chunks <- c("leaf-load", "leaf-fit", "leaf-fit-plant-only", "leaf-sensitivity-fits",
            "leaf-curve-fits", "asym-fits")
models_dir <- here::here("output", "models")

# The code of a chunk, found by its label in the chunk header or a `#| label:` line
lines  <- readLines(here::here("ms", "supplement.qmd"), warn = FALSE)
starts <- grep("^```\\{r", lines)
ends   <- grep("^```\\s*$", lines)
chunk_code <- function(label) {
  for (s in starts) {
    e    <- ends[ends > s][1]
    body <- lines[(s + 1):(e - 1)]
    if (grepl(paste0("^```\\{r[ ,]+", label, "[ ,}]"), lines[s]) ||
        any(grepl(paste0("^#\\| label: ", label, "\\s*$"), body))) {
      return(body)
    }
  }
  stop("No chunk labelled ", label, " in ms/supplement.qmd", call. = FALSE)
}

for (ch in chunks) {
  for (ex in parse(text = chunk_code(ch))) {
    is_fit <- is.call(ex) && identical(ex[[1]], as.name("<-")) && is.name(ex[[2]]) &&
      as.character(ex[[2]]) %in% fits_all
    # asym-fits also holds the other case studies' 2PL fits: never run those here
    is_other_fit <- is.call(ex) && identical(ex[[1]], as.name("<-")) && is.name(ex[[2]]) &&
      grepl("^wf_", as.character(ex[[2]])) && !as.character(ex[[2]]) %in% fits_all
    if (is_other_fit) next
    if (is_fit) {
      nm <- as.character(ex[[2]])
      if (!nm %in% wanted) next
      t0 <- Sys.time()
      eval(ex, globalenv())
      message(nm, " done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
              " min (", ch, ")")
      print(diagnose_tdt_fit(get(nm, globalenv())))
      next
    }
    tryCatch(eval(ex, globalenv()),
             error = function(e) message("skipped (", ch, "): ", deparse(ex)[1]))
  }
}
