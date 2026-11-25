# Download the raw data listed in metadata/sources.tsv and check it against
# metadata/checksums.sha256. Files that are already present and correct are
# skipped. Raw files are made read-only.
#
# Usage (from the project folder):
#   pixi run Rscript scripts/download_data.R                # download and check
#   pixi run Rscript scripts/download_data.R --verify-only  # check only

library(digest)

verify_only <- "--verify-only" %in% commandArgs(trailingOnly = TRUE)

sources   <- read.delim("metadata/sources.tsv", colClasses = "character")
checksums <- read.table("metadata/checksums.sha256", colClasses = "character",
                        col.names = c("sha256", "path"))
stopifnot(all(sources$dest %in% checksums$path))

is_ok <- function(path) {
  file.exists(path) &&
    digest(path, algo = "sha256", file = TRUE) == checksums$sha256[checksums$path == path]
}

download_one <- function(src) {
  dir.create(dirname(src$dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(src$dest), fileext = ".part")
  on.exit(unlink(tmp))
  options(timeout = 3600)   # large file: allow up to an hour per attempt

  for (attempt in 1:3) {
    message("Downloading ", src$name, " (attempt ", attempt, " of 3)")
    ok <- tryCatch(download.file(src$url, tmp, mode = "wb") == 0,
                   error = function(e) { message(conditionMessage(e)); FALSE })
    if (ok) break
    if (attempt == 3) stop("Download failed: ", src$url)
  }

  if (src$md5 != "none" && unname(tools::md5sum(tmp)) != src$md5)
    stop("md5 does not match the provider's value for ", src$name)
  if (src$unpack != "none")
    stop("Unpacking '", src$unpack, "' is not supported")

  file.copy(tmp, src$dest)
}

for (i in seq_len(nrow(sources))) {
  src <- sources[i, ]
  if (is_ok(src$dest)) {
    message("Already present and correct: ", src$dest)
    next
  }
  if (verify_only) stop("Missing or changed: ", src$dest)
  unlink(src$dest)   # remove a wrong or partial copy
  download_one(src)
}

# Check every file in checksums.sha256 and make it read-only
bad <- checksums$path[!vapply(checksums$path, is_ok, logical(1))]
if (length(bad)) stop("SHA-256 check failed: ", paste(bad, collapse = ", "))
Sys.chmod(checksums$path, mode = "0444")
message("OK: all ", nrow(checksums), " raw files present, sha256 verified, read-only")