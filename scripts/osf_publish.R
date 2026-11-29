#!/usr/bin/env Rscript
# Publish cached artifacts to the project's OSF deposit (node c6dxy) so OSF
# mirrors the latest local results / models / simulation outputs.
#
#   OSF_PAT=<token> Rscript scripts/osf_publish.R                # changed tiers
#   OSF_PAT=<token> Rscript scripts/osf_publish.R results models # named tiers
#   OSF_PAT=<token> Rscript scripts/osf_publish.R --force        # all, ignore cache
#   OSF_PAT=<token> Rscript scripts/osf_publish.R --replace models # drop old versions
#   Rscript scripts/osf_publish.R --status                       # dry run, no token
#
# Uploading over an existing zip adds a new version on OSF, and every earlier
# version stays downloadable. OSF cannot delete single versions, so --replace
# deletes the whole file (all its versions) and uploads the new zip as a fresh
# file. Use it when an old version holds material that should no longer be
# public (e.g. models.zip before 2026-11-29 held unpublished data fits).
# --replace implies --force for the named tiers.
#
# Idempotent: a tier is re-zipped + uploaded only when its SOURCE files changed
# since the last publish. "Changed" is a cheap signature over the sorted set of
# (relative path, size, mtime) for the tier's globs -- so re-running after a
# render that touched nothing uploads nothing. The signature, the uploaded zip's
# md5, and the publish time are recorded per tier in data-raw/osf_manifest.json
# (committed; the fetch script reads the same file for integrity checks).
#
# The token must be an OSF personal access token (scope osf.full_write) in the
# OSF_PAT environment variable (e.g. a line `OSF_PAT=...` in ~/.Renviron). It is
# NEVER printed, logged, or written to disk. OSF tokens are account-wide -- treat
# OSF_PAT like a password and keep it out of the repo and any CI log.

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(tools)
})

source(here::here("scripts", "model_fits.R"))   # MODEL_FITS

NODE     <- "c6dxy"
OUT      <- here::here("output")
STAGE    <- file.path(tempdir(), "osf_stage")
MANIFEST <- here::here("data-raw", "osf_manifest.json")
dir.create(STAGE, showWarnings = FALSE, recursive = TRUE)

# Tier -> zip name + the source globs it bundles (relative to output/). All zips
# are built from inside output/, so their internal paths are output-relative
# (sim_twostage/..., data/..., models/...) and the fetch script unzips into
# output/. Keep these globs in sync with the fetch manifest and the design note
# (notes/package_design/2026-06-23-osf-artifact-fetch.qmd).
TIERS <- list(
  results = list(zip = "results.zip", globs = c(
    "sim_twostage/per_sim_*.rds", "sim_twostage/summary_*.rds",
    "sim_twostage/diffs_*.rds",   "sim_twostage/diag_*.rds", "data/*.rds",
    "sim_batch/results.rds")),
  # Only the fits the documents read (scripts/model_fits.R), not every file in output/models
  models  = list(zip = "models.zip", globs = file.path("models", paste0(MODEL_FITS, ".rds"))),
  # Per-dataset raw files of every simulation: scenarios 1-9 (sim_twostage) and the
  # batch scenario 10 (sim_batch, scripts/simulations/sim_batch.R)
  full    = list(zip = "sim_full.zip", globs = c(
    "sim_twostage/raw", "sim_twostage/draws_*.rds", "sim_twostage/meta_*.rds",
    "sim_batch/raw"))
)

# ---- args ------------------------------------------------------------------
argv    <- commandArgs(trailingOnly = TRUE)
replace <- "--replace" %in% argv
force   <- "--force"  %in% argv || replace
status  <- "--status" %in% argv
tiers   <- setdiff(argv, c("--force", "--status", "--replace"))
if (!length(tiers)) tiers <- names(TIERS)
bad <- setdiff(tiers, names(TIERS))
if (length(bad)) stop("unknown tier(s): ", paste(bad, collapse = ", "),
                      " (have: ", paste(names(TIERS), collapse = ", "), ")",
                      call. = FALSE)

# ---- helpers ---------------------------------------------------------------
# Expand a tier's globs to actual files (recursing into any directory, e.g. raw/).
tier_files <- function(globs) {
  hits <- unlist(lapply(globs, function(g) Sys.glob(file.path(OUT, g))))
  files <- unlist(lapply(hits, function(p)
    if (dir.exists(p)) list.files(p, recursive = TRUE, full.names = TRUE) else p))
  sort(unique(files))
}

# Cheap content signature: hash of sorted (output-relative path, size, mtime).
# Avoids reading 1.4 GB of raw/ just to decide whether anything changed.
tier_signature <- function(files) {
  if (!length(files)) return(NA_character_)
  info <- file.info(files)
  rel  <- sub(paste0("^", OUT, "/"), "", files)
  digest_str <- paste(rel, info$size, as.numeric(info$mtime), collapse = "\n")
  unname(md5sum(textConnection_to_tmp(digest_str)))
}
# md5sum() needs a file path; hash the signature string via a temp file.
textConnection_to_tmp <- function(s) {
  tf <- tempfile(); writeLines(s, tf); tf
}

read_manifest <- function() if (file.exists(MANIFEST))
  fromJSON(MANIFEST, simplifyVector = FALSE) else list(node = NODE, tiers = list())
write_manifest <- function(m) writeLines(toJSON(m, auto_unbox = TRUE,
                                                pretty = TRUE), MANIFEST)

# OSF API: find a file in the node's osfstorage root by name (public read needs
# no token; pass one when available for private nodes / rate limits).
osf_find_file <- function(name, token = NULL) {
  h <- if (!is.null(token)) add_headers(Authorization = paste("Bearer", token))
       else add_headers()
  r <- GET(sprintf("https://api.osf.io/v2/nodes/%s/files/osfstorage/", NODE), h)
  stop_for_status(r)
  d <- fromJSON(content(r, as = "text", encoding = "UTF-8"),
                simplifyVector = FALSE)$data
  for (f in d) if (f$attributes$name == name) return(f)
  NULL
}

# Create (new file) or update (new version of existing file) on osfstorage. With
# replace = TRUE an existing file is first deleted with all its versions, so the
# upload creates a fresh file with a single version.
osf_upload <- function(path, token, replace = FALSE) {
  name <- basename(path)
  existing <- osf_find_file(name, token)
  deleted  <- FALSE
  if (!is.null(existing) && replace) {
    r <- DELETE(existing$links$delete, add_headers(Authorization = paste("Bearer", token)))
    stop_for_status(r)
    message(sprintf("  deleted %s on OSF (all versions)", name))
    existing <- NULL
    deleted  <- TRUE
  }
  url <- if (is.null(existing))
    sprintf("https://files.osf.io/v1/resources/%s/providers/osfstorage/?kind=file&name=%s",
            NODE, utils::URLencode(name, reserved = TRUE))
  else existing$links$upload                       # PUT here -> new version
  r <- PUT(url, add_headers(Authorization = paste("Bearer", token)),
           body = upload_file(path), timeout(60 * 60))
  stop_for_status(r)
  body <- fromJSON(content(r, as = "text", encoding = "UTF-8"),
                   simplifyVector = FALSE)
  list(action = if (deleted) "replaced" else if (is.null(existing)) "created" else "updated",
       md5 = body$data$attributes$extra$hashes$md5)
}

# ---- main ------------------------------------------------------------------
man   <- read_manifest()
token <- Sys.getenv("OSF_PAT", "")
if (!status && !nzchar(token))
  stop("OSF_PAT is not set. Create an osf.full_write token at ",
       "osf.io/settings/tokens and put `OSF_PAT=...` in ~/.Renviron.",
       call. = FALSE)

for (t in tiers) {
  spec  <- TIERS[[t]]
  files <- tier_files(spec$globs)
  if (t == "models") {                         # every listed fit must exist before zipping
    miss <- MODEL_FITS[!file.exists(file.path(OUT, "models", paste0(MODEL_FITS, ".rds")))]
    if (length(miss)) stop("model fits missing from output/models: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  if (!length(files)) { message(sprintf("[%s] no source files found - skip", t)); next }
  sig   <- tier_signature(files)
  prev  <- man$tiers[[t]]
  total <- sum(file.info(files)$size)
  unchanged <- !is.null(prev) && identical(prev$signature, sig)

  if (status) {
    message(sprintf("[%s] %d files, %.1f MB, %s", t, length(files),
                    total / 1e6, if (unchanged) "up to date" else "CHANGED"))
    next
  }
  if (unchanged && !force) {
    message(sprintf("[%s] up to date (%d files) - skip", t, length(files)))
    next
  }

  zip_path <- file.path(STAGE, spec$zip)
  if (file.exists(zip_path)) unlink(zip_path)
  message(sprintf("[%s] zipping %d files (%.1f MB)...", t, length(files), total / 1e6))
  rel <- sub(paste0("^", OUT, "/"), "", files)
  # zip reads the file list from stdin (-@): the full tier has ~36,000 files, too
  # many to pass as command-line arguments (macOS ARG_MAX is 1 MB). -X: no extra attrs.
  list_file <- tempfile(fileext = ".txt")
  writeLines(rel, list_file)
  old_wd <- setwd(OUT); on.exit(setwd(old_wd), add = TRUE)         # internal paths
  zip_status <- system2("zip", c("-qX", shQuote(zip_path), "-@"), stdin = list_file)
  setwd(old_wd); on.exit()
  if (!identical(as.integer(zip_status), 0L) || !file.exists(zip_path))
    stop(sprintf("[%s] zip failed (exit status %s)", t, zip_status), call. = FALSE)
  n_zipped <- nrow(utils::unzip(zip_path, list = TRUE))
  if (n_zipped != length(files))
    stop(sprintf("[%s] zip holds %d files, expected %d", t, n_zipped, length(files)), call. = FALSE)

  message(sprintf("[%s] uploading %s (%.1f MB) to OSF %s...", t, spec$zip,
                  file.size(zip_path) / 1e6, NODE))
  res <- osf_upload(zip_path, token, replace = replace)
  local_md5 <- unname(md5sum(zip_path))
  if (!identical(res$md5, local_md5))
    stop(sprintf("[%s] OSF md5 %s differs from the local zip's %s", t, res$md5, local_md5), call. = FALSE)
  message(sprintf("[%s] %s (osf md5 %s, matches the local zip)", t, res$action, res$md5))

  man$node <- NODE
  man$tiers[[t]] <- list(zip = spec$zip, globs = as.list(spec$globs),
                         signature = sig, zip_md5 = res$md5,
                         n_files = length(files),
                         size_bytes = total)
  write_manifest(man)
}
message("done.")
