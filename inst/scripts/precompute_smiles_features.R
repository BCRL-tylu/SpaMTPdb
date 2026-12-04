#!/usr/bin/env Rscript

## Precompute SMILES functional-group and ionisation features for a new
## SpaMTPdb resource version.
##
## Requires a SpaMTPdb source checkout and a SpaMTP source checkout with SMILES
## engine >= 2.2.0 (charged-anion neutralisation, quaternary N+ zwitterion
## preservation, inorganic and organic salt counter-ion stripping, and duplicate
## salt component de-duplication) before generating a new smiles_features
## version for Zenodo upload.
##
## Usage:
##   Rscript inst/scripts/precompute_smiles_features.R <spamtp_root> [resource_root] [version] [workers] [chunk_size]

script_arg <- grep(
    "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)[1L]
script_path <- if (!is.na(script_arg) && nzchar(script_arg)) {
    sub("^--file=", "", script_arg)
} else {
    file.path("inst", "scripts", "precompute_smiles_features.R")
}
script_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
package_root <- normalizePath(
    file.path(script_dir, "..", ".."), mustWork = FALSE
)
if (!file.exists(file.path(package_root, "DESCRIPTION")) ||
    !dir.exists(file.path(package_root, "inst", "manifest"))) {
    stop(
        "Run maintainer scripts from a SpaMTPdb source checkout.",
        call. = FALSE
    )
}

args <- commandArgs(trailingOnly = TRUE)
spamtp_root <- if (length(args) >= 1L) {
    args[[1L]]
} else {
    Sys.getenv("SPAMTP_SOURCE_ROOT", "../SpaMTP")
}
resource_root <- if (length(args) >= 2L) args[[2L]] else "../SpaMTPdb-resources"
version <- if (length(args) >= 3L) args[[3L]] else "3.0.7"
workers <- if (length(args) >= 4L) as.integer(args[[4L]]) else 8L
chunk_size <- if (length(args) >= 5L) as.integer(args[[5L]]) else 10000L

min_engine_version <- "2.2.0"

if (is.na(workers) || workers < 1L) stop("workers must be positive", call. = FALSE)
if (is.na(chunk_size) || chunk_size < 1L) {
    stop("chunk_size must be positive", call. = FALSE)
}

if (!dir.exists(spamtp_root)) {
    stop(
        "SpaMTP source checkout not found at '", spamtp_root,
        "'. Pass the SpaMTP source checkout path as the first argument or set ",
        "SPAMTP_SOURCE_ROOT.",
        call. = FALSE
    )
}
spamtp_root <- normalizePath(spamtp_root, mustWork = TRUE)
version_dir <- file.path(normalizePath(resource_root, mustWork = TRUE), version)
chem_file <- file.path(version_dir, "chem_props.rds")
target_file <- file.path(version_dir, "smiles_features.rds")
checkpoint_file <- file.path(version_dir, "smiles_features.partial.rds")
if (!file.exists(chem_file)) {
    stop("Missing staged chem_props: ", chem_file, call. = FALSE)
}
if (file.exists(target_file)) {
    stop(
        "The target already exists: ", target_file,
        ". Use a new staging directory/resource version; published snapshots ",
        "are immutable.",
        call. = FALSE
    )
}
engine <- new.env(parent = globalenv())
engine_file <- file.path(spamtp_root, "R", "SMILESStructure.R")
if (!file.exists(file.path(spamtp_root, "DESCRIPTION")) ||
    !file.exists(engine_file)) {
    stop("Missing SpaMTP SMILES engine file: ", engine_file, call. = FALSE)
}
engine_md5 <- unname(tools::md5sum(engine_file))
source(engine_file, local = engine)
if (!is.function(engine$deconvolveSMILES)) {
    stop(
        "Use a SpaMTP Bioconductor checkout with deconvolveSMILES().",
        call. = FALSE
    )
}

run_deconvolve <- function(smiles_vec, n_workers = 1L) {
    fmls <- names(formals(engine$deconvolveSMILES))
    if ("BPPARAM" %in% fmls) {
        bpparam <- if (n_workers > 1L) {
            BiocParallel::MulticoreParam(workers = n_workers)
        } else {
            BiocParallel::SerialParam()
        }
        engine$deconvolveSMILES(
            smiles_vec, backend = "native", strict = FALSE, BPPARAM = bpparam
        )
    } else if ("workers" %in% fmls) {
        engine$deconvolveSMILES(
            smiles_vec, backend = "native", strict = FALSE, workers = n_workers
        )
    } else {
        engine$deconvolveSMILES(smiles_vec, backend = "native", strict = FALSE)
    }
}

## Verify SpaMTP SMILES engine >= 2.2.0 (charged-anion neutralisation,
## quaternary N+ zwitterion preservation, inorganic and organic counter-ion
## stripping, and duplicate salt component de-duplication) before precomputing.
extract_output_version <- function(x) {
    ver <- attr(x, "spamtp_smiles_engine_version", exact = TRUE)
    if (is.character(ver) && length(ver) == 1L &&
        !is.na(ver) && nzchar(trimws(ver))) {
        return(trimws(ver))
    }
    NULL
}

probe_smiles <- c(
    "COP(=O)([O-])[O-]",
    "CS(=O)(=O)[O-]",
    "C[N+](C)(C)CCOP(=O)([O-])OC",
    "[Na+].CC(=O)[O-]",
    "[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O",
    "[Ca+2].CC(O)C(=O)[O-].CC(O)C(=O)[O-]"
)
probe <- run_deconvolve(probe_smiles, n_workers = 1L)
detected_version <- extract_output_version(probe)
if (is.null(detected_version)) {
    stop(
        "SpaMTP deconvolveSMILES() output is missing ",
        "attr(features, 'spamtp_smiles_engine_version'). ",
        "Upgrade SpaMTP to >= ", min_engine_version,
        " before generating smiles_features.",
        call. = FALSE
    )
}
parsed_ver <- tryCatch(
    package_version(detected_version),
    error = function(e) NULL
)
if (is.null(parsed_ver) || parsed_ver < package_version(min_engine_version)) {
    stop(
        "SpaMTP SMILES engine version ", detected_version, " is below ",
        min_engine_version, ". Upgrade SpaMTP to >= ", min_engine_version,
        " before generating smiles_features.",
        call. = FALSE
    )
}
probe_ok <- isTRUE(probe$phosphate_acid_sites[[1L]] >= 1L) &&
    isTRUE(probe$negative_mode_score[[1L]] >= 0.7) &&
    isTRUE(probe$sulfonic_acid_sites[[2L]] >= 1L) &&
    isTRUE(probe$negative_mode_score[[2L]] >= 0.7) &&
    isTRUE(probe$phosphate_acid_sites[[3L]] == 0L) &&
    isTRUE(probe$positive_mode_score[[3L]] >= 0.7) &&
    isTRUE(probe$carboxyl_sites[[4L]] >= 1L) &&
    isTRUE(probe$negative_mode_score[[4L]] >= 0.7) &&
    isTRUE(probe$carboxyl_sites[[5L]] == 0L) &&
    isTRUE(probe$positive_mode_score[[5L]] >= 0.88) &&
    isTRUE(probe$carboxyl_sites[[6L]] == 1L) &&
    isTRUE(probe$negative_mode_score[[6L]] >= 0.7)
if (!probe_ok) {
    stop(
        "SpaMTP SMILES engine failed the >= ", min_engine_version,
        " charged-anion / zwitterion / organic-salt / duplicate-component ",
        "self-check. Use a SpaMTP checkout with SMILES engine >= ",
        min_engine_version,
        " before generating a new smiles_features version for Zenodo upload.",
        call. = FALSE
    )
}
smiles_engine_version <- detected_version

chem_props <- readRDS(chem_file)
if (!"iso_smiles" %in% names(chem_props)) {
    stop("chem_props does not contain iso_smiles", call. = FALSE)
}
smiles <- unique(as.character(chem_props$iso_smiles))
smiles <- smiles[!is.na(smiles) & nzchar(smiles)]

parts <- list()
processed <- 0L
if (file.exists(checkpoint_file)) {
    checkpoint <- readRDS(checkpoint_file)
    if (!identical(checkpoint$engine_md5, engine_md5) ||
        !identical(checkpoint$smiles_engine_version, smiles_engine_version)) {
        stop(
            "The checkpoint was produced by a different or unrecorded SMILES ",
            "engine version. Use a fresh staging directory to avoid mixing ",
            "parser versions.",
            call. = FALSE
        )
    }
    if (identical(checkpoint$smiles, smiles) && is.list(checkpoint$parts)) {
        parts <- checkpoint$parts
        processed <- as.integer(checkpoint$processed)
        message(
            "Resuming after ", processed, " of ", length(smiles), " structures"
        )
    }
}

starts <- if (processed < length(smiles)) {
    seq.int(processed + 1L, length(smiles), by = chunk_size)
} else {
    integer()
}
for (start in starts) {
    end <- min(length(smiles), start + chunk_size - 1L)
    part <- run_deconvolve(smiles[start:end], n_workers = workers)
    part_ver <- extract_output_version(part)
    if (is.null(part_ver) || !identical(part_ver, smiles_engine_version)) {
        stop(
            "deconvolveSMILES() chunk returned missing or mismatched ",
            "spamtp_smiles_engine_version attribute.",
            call. = FALSE
        )
    }
    parts[[length(parts) + 1L]] <- part
    processed <- end
    saveRDS(
        list(
            smiles = smiles,
            processed = processed,
            parts = parts,
            engine_md5 = engine_md5,
            smiles_engine_version = smiles_engine_version
        ),
        checkpoint_file,
        compress = "gzip",
        version = 3L
    )
    message("Parsed ", processed, " / ", length(smiles), " unique SMILES")
}

part_versions <- vapply(parts, function(p) {
    ver <- extract_output_version(p)
    if (is.null(ver)) NA_character_ else ver
}, character(1))
if (length(part_versions) > 0L &&
    (anyNA(part_versions) || length(unique(part_versions)) != 1L)) {
    stop(
        "Missing or inconsistent spamtp_smiles_engine_version across chunks.",
        call. = FALSE
    )
}
final_version <- if (length(part_versions) > 0L) {
    unique(part_versions)[[1L]]
} else {
    smiles_engine_version
}

smiles_features <- do.call(rbind, parts)
rownames(smiles_features) <- NULL
stopifnot(nrow(smiles_features) == length(smiles))
smiles_features$smiles_engine_version <- rep(
    final_version, nrow(smiles_features)
)

generation <- list(
    resource_version = version,
    engine = "deconvolveSMILES",
    smiles_engine_version = final_version,
    engine_md5 = engine_md5,
    input_md5 = unname(tools::md5sum(chem_file))
)
attr(smiles_features, "spamtp_smiles_engine_version") <- final_version
attr(smiles_features, "spamtp_generation") <- generation
if (inherits(smiles_features, "DataFrame")) {
    S4Vectors::metadata(smiles_features)$spamtp_smiles_engine_version <-
        final_version
    S4Vectors::metadata(smiles_features)$spamtp_generation <- generation
}

saveRDS(smiles_features, target_file, compress = "xz", version = 3L)
if (file.exists(checkpoint_file)) file.remove(checkpoint_file)
message(
    "Wrote ", target_file, " (", nrow(smiles_features), " rows, ",
    "smiles_engine_version = ", final_version, ")"
)
