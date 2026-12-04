#!/usr/bin/env Rscript

# Compatibility entry point for the shared, draft-only publication workflow.
# Usage: zenodo_upload.R STAGING [--create-version | --draft-id ID] [--upload]
# Previous positional arguments and --publish are intentionally not supported.
argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
script_path <- if (!is.na(argument) && nzchar(argument)) {
    sub("^--file=", "", argument)
} else {
    file.path("inst", "scripts", "zenodo_upload.R")
}
script_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
recipe <- file.path(script_dir, "upload-shared-release.R")
if (!file.exists(file.path(root, "DESCRIPTION")) ||
    !dir.exists(file.path(root, "inst", "manifest")) ||
    !file.exists(recipe)) {
    stop(
        "Run maintainer scripts from a SpaMTPdb source checkout.",
        call. = FALSE
    )
}
status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(shQuote(recipe), shQuote(commandArgs(trailingOnly = TRUE)))
)
quit(save = "no", status = status)
