#!/usr/bin/env Rscript
# Fetch cached artifacts from the project's OSF deposit (node c6dxy) and unpack
# them under output/, so a fresh clone can render the paper / reproduce results
# without re-fitting models or re-running the simulation.
#
#   Rscript scripts/fetch_artifacts.R           # default tiers: results + models (~230 MB)
#   Rscript scripts/fetch_artifacts.R full      # only the 2.7 GB raw/draws re-derivation tier
#                                               # (make data-full fetches all three tiers)
#   Rscript scripts/fetch_artifacts.R results   # one named tier
#   Rscript scripts/fetch_artifacts.R --force   # re-download even if already present
#
# Check-then-download: a tier whose files are already present locally is skipped
# (override with --force), without going online and without loading the download
# packages. No token needed -- c6dxy is public. Each download is verified against
# an md5 checksum: the one OSF reports for the archive, and also the one recorded
# in data-raw/osf_manifest.json when that file is present (it is written by
# `make osf-push` and is not committed, so a fresh clone relies on OSF's).
# The zips store output-relative paths (sim_twostage/..., data/..., models/...),
# so they unpack straight into output/.
#
# Packages: here always; curl, httr and jsonlite only when something is downloaded.

NODE     <- "c6dxy"
OUT      <- here::here("output")
MANIFEST <- here::here("data-raw", "osf_manifest.json")

# Tier -> zip name + marker globs (output-relative). A tier counts as already
# present only if EVERY marker matches a local file. The models markers are the
# fits the documents read that only models.zip provides (scripts/model_fits.R;
# git tracks a few small .rds files in output/models/, so a "models/*.rds"
# marker would match on a fresh clone and the fits would never be downloaded).
# Keep tiers in sync with osf_publish.R.
source(here::here("scripts", "model_fits.R"))   # MODEL_FITS
TIERS <- list(
  results = list(zip = "results.zip",  marker = c("sim_twostage/per_sim_*.rds", "sim_batch/results.rds")),
  models  = list(zip = "models.zip",
                 marker = file.path("models", paste0(MODEL_FITS, ".rds"))),
  full    = list(zip = "sim_full.zip", marker = c("sim_twostage/draws_*.rds", "sim_batch/raw/*/sim_*.rds"))
)
DEFAULT <- c("results", "models")

# ---- args ------------------------------------------------------------------
argv  <- commandArgs(trailingOnly = TRUE)
force <- "--force" %in% argv
tiers <- setdiff(argv, "--force")
if (!length(tiers)) tiers <- DEFAULT
bad <- setdiff(tiers, names(TIERS))
if (length(bad)) stop("unknown tier(s): ", paste(bad, collapse = ", "),
                      " (have: ", paste(names(TIERS), collapse = ", "), ")",
                      call. = FALSE)

# ---- helpers ---------------------------------------------------------------
have_it <- function(marker)
  all(vapply(marker, function(m) length(Sys.glob(file.path(OUT, m))) > 0, logical(1)))

read_manifest <- function() if (file.exists(MANIFEST))
  jsonlite::fromJSON(MANIFEST, simplifyVector = FALSE) else list(tiers = list())

# The download packages are needed only from here on, so say clearly if one is missing.
need_download_packages <- function() {
  miss <- Filter(function(p) !requireNamespace(p, quietly = TRUE), c("curl", "httr", "jsonlite"))
  if (length(miss)) stop("Downloading from OSF needs the package(s) ", paste(miss, collapse = ", "),
                         '. Install with install.packages(c("curl", "httr", "jsonlite")).',
                         call. = FALSE)
}

osf_find_file <- function(name) {
  r <- httr::GET(sprintf("https://api.osf.io/v2/nodes/%s/files/osfstorage/", NODE))
  httr::stop_for_status(r)
  d <- jsonlite::fromJSON(httr::content(r, as = "text", encoding = "UTF-8"),
                          simplifyVector = FALSE)$data
  for (f in d) if (f$attributes$name == name) return(f)
  NULL
}

# Stop unless the downloaded file has the expected md5 (`from` names who expects it).
check_md5 <- function(tier, file, expected, from) {
  got <- unname(tools::md5sum(file))
  if (!identical(got, expected))
    stop(sprintf("[%s] md5 mismatch: got %s, %s expects %s. Aborting.",
                 tier, got, from, expected), call. = FALSE)
  message(sprintf("[%s] md5 verified against %s", tier, from))
}

# ---- main ------------------------------------------------------------------
for (t in tiers) {
  spec <- TIERS[[t]]
  if (!force && have_it(spec$marker)) {
    message(sprintf("[%s] already present - skip (use --force to re-download)", t))
    next
  }
  need_download_packages()
  f <- osf_find_file(spec$zip)
  if (is.null(f)) {
    message(sprintf("[%s] %s is not on OSF yet - skip", t, spec$zip))
    next
  }
  osf_md5 <- f$attributes$extra$hashes$md5             # what OSF holds
  man_md5 <- read_manifest()$tiers[[t]]$zip_md5        # what the maintainer pushed (if known here)
  tmp <- tempfile(fileext = ".zip")
  message(sprintf("[%s] downloading %s (%.1f MB)...", t, spec$zip,
                  f$attributes$size / 1e6))
  curl::curl_download(f$links$download, tmp)           # public: no auth header
  if (!is.null(osf_md5)) check_md5(t, tmp, osf_md5, "OSF")
  if (!is.null(man_md5)) check_md5(t, tmp, man_md5, "the manifest")
  if (is.null(osf_md5) && is.null(man_md5))
    message(sprintf("[%s] no md5 available - skipping integrity check", t))
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
  utils::unzip(tmp, exdir = OUT, overwrite = force)   # never replace local files unless --force
  unlink(tmp)
  message(sprintf("[%s] unpacked into %s", t, OUT))
}
message("done.")
