#!/usr/bin/env Rscript

# Prepare a shared, versioned Zenodo payload without uploading or changing registries.
# Usage: prepare-shared-release.R DB_FILES NATIVE_FILES SPAMTPDATA_ROOT OUTPUT COLLECTION_VERSION
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep(
    "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)[1L]
script_path <- if (!is.na(script_arg) && nzchar(script_arg)) {
    sub("^--file=", "", script_arg)
} else {
    file.path("inst", "scripts", "prepare-shared-release.R")
}
script_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
if (!file.exists(file.path(root, "DESCRIPTION")) ||
    !file.exists(file.path(root, "inst", "manifest", "shared_record.json")) ||
    !file.exists(file.path(script_dir, "shared-release-utils.R"))) {
    stop(
        "Run maintainer scripts from a SpaMTPdb source checkout.",
        call. = FALSE
    )
}
if (length(args) != 5L) stop(paste("Usage: prepare-shared-release.R",
    "DB_FILES NATIVE_FILES SPAMTPDATA_ROOT OUTPUT COLLECTION_VERSION"), call. = FALSE)
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite.")
source(file.path(script_dir, "shared-release-utils.R"))
config <- jsonlite::read_json(file.path(root, "inst", "manifest", "shared_record.json"))
config$collection_version <- args[[5L]]
releaseRequire(grepl("^[0-9][A-Za-z0-9._-]*$", config$collection_version),
    "Use a filesystem-safe collection version, e.g. 2026.09.")
database <- releaseReadCsv(file.path(root, "inst", "manifest", "resource_manifest.csv"))
database <- database[database$version == config$base_version, , drop = FALSE]
native <- releaseReadCsv(file.path(args[[2L]], "native_resource_manifest.csv"))
registry <- releaseReadCsv(file.path(args[[3L]], "inst", "manifest", "resource_manifest.csv"))
sources <- jsonlite::read_json(file.path(args[[3L]], "inst", "manifest", "native_source_records.json"))
result <- prepareSharedRelease(database, args[[1L]], native, args[[2L]], registry,
    sources, config, args[[4L]])
message("Prepared ", nrow(result$manifest), " resources and ",
    nrow(result$plan) - nrow(result$manifest), " supplements in ", normalizePath(args[[4L]]),
    ". Nothing uploaded; published registries unchanged.")
