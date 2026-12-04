.spamtpdb_gene_manifest <- function() {
    path <- system.file(
        "manifest", "gene_reference_manifest.csv",
        package = "SpaMTPdb"
    )
    if (!nzchar(path)) {
        stop("SpaMTPdb gene reference manifest is unavailable.", call. = FALSE)
    }
    read.csv(path, stringsAsFactors = FALSE)
}

.spamtpdb_gene_local_dir <- function(localDir = NULL) {
    .spamtpdb_resolve_configured_dir(
        localDir,
        "SpaMTPdb.gene_reference_dir",
        "SPAMTPDB_GENE_REFERENCE_DIR"
    )
}

.spamtpdb_gene_offline_error <- function(
    row, cache_state, local_dir = NULL, cacheDir = NULL
) {
    res <- as.character(row$resource[[1L]])
    resolved_cache <- .spamtpdb_cache_dir(cacheDir, create = FALSE)
    if (identical(cache_state$status, "corrupt")) {
        .spamtpdb_offline_error(res, cache_state, local_dir, cacheDir)
    }
    if (!is.null(local_dir)) {
        stop(
            "HGNC gene reference '", res, "' is absent from localDir '",
            local_dir, "' and verified cacheDir '", resolved_cache,
            "' and offline = TRUE. ",
            "On HPC systems, run prefetchSpaMTPdb() on a login node ",
            "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
            call. = FALSE
        )
    }
    stop(
        "HGNC gene reference '", res,
        "' is absent from verified cacheDir '", resolved_cache,
        "' and offline = TRUE. ",
        "On HPC systems, run prefetchSpaMTPdb() on a login node ",
        "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
        call. = FALSE
    )
}

.spamtpdb_resolve_gene_path <- function(
    row, localDir, offline, cacheDir, timeout, retries
) {
    resolved_local <- .spamtpdb_gene_local_dir(localDir)
    path <- .spamtpdb_local_file(row, resolved_local)
    if (!is.null(path)) {
        return(.spamtpdb_verify_local(path, row, TRUE))
    }
    cache_state <- .spamtpdb_cache_lookup(row, cacheDir)
    if (identical(cache_state$status, "hit")) {
        return(cache_state$path)
    }
    if (offline) {
        .spamtpdb_gene_offline_error(row, cache_state, resolved_local, cacheDir)
    }
    .spamtpdb_download(row, cacheDir, timeout, retries)
}

.spamtpdb_prefetch_gene <- function(version, cacheDir, timeout, retries) {
    manifest <- .spamtpdb_gene_manifest()
    resolved_ver <- .spamtpdb_resolve_version(manifest, version)
    row <- manifest[manifest$version == resolved_ver, , drop = FALSE]
    if (nrow(row) != 1L) {
        stop("Gene reference version is not unique.", call. = FALSE)
    }
    p <- .spamtpdb_download(row, cacheDir, timeout, retries)
    data.frame(
        resource = as.character(row$resource[[1L]]),
        version = as.character(row$version[[1L]]),
        category = "gene_reference",
        bytes = as.numeric(row$bytes[[1L]]),
        md5 = as.character(row$md5[[1L]]),
        path = p,
        stringsAsFactors = FALSE
    )
}

#' Retrieve a versioned human gene identifier reference
#'
#' Retrieves a fixed HGNC quarterly archive, independently of the RaMP resource
#' version. The archive contains approved symbols, previous and alias symbols,
#' and HGNC, Entrez, Ensembl, and UniProt identifiers.
#'
#' Files are resolved from a local directory, a verified `BiocFileCache`
#' cache, then the official HGNC archive URL.
#' Size and MD5 are checked before parsing. No live symbol queries or changing
#' HGNC "current" downloads are used. The large reference file is not included
#' in the installed package. This reference covers human genes and does not
#' implement orthology mapping.
#'
#' @param version HGNC archive version or `"latest"`, resolved only against the
#'   gene reference registry, independently of [spaMTPdbVersion()].
#' @param localDir Directory containing the archived TSV, optionally under a
#'   version subdirectory. Defaults to `SpaMTPdb.gene_reference_dir` or the
#'   `SPAMTPDB_GENE_REFERENCE_DIR` environment variable.
#' @param metadata Return the version registry row as an [S4Vectors::DataFrame]
#'   without reading or downloading.
#' @param offline Use local files or a verified cache only.
#' @param cacheDir Download cache root managed by `BiocFileCache`; see
#'   [spaMTPdbResource()].
#' @param timeout One finite numeric timeout in seconds, at least 1.
#' @param retries One positive whole number of verified download attempts,
#'   no greater than `.Machine$integer.max`.
#'
#' @details `spaMTPdbGeneReference()` complements rather than replaces
#'   `org.Hs.eg.db` and `OrgDb` objects from `AnnotationHub`. SpaMTP uses a
#'   fixed quarterly HGNC archive specifically to provide reproducible,
#'   date-pinned `prev_symbol`, `alias_symbol`, and HGNC approval-status
#'   provenance when harmonising historical RaMP gene symbols. For general
#'   Bioconductor gene annotation (such as GO terms, genomic coordinates,
#'   `AnnotationDbi::mapIds()`/`select()` workflows, or non-human organisms),
#'   prefer `org.Hs.eg.db` or an organism-specific `OrgDb` from
#'   `AnnotationHub`.
#'
#' @return An [S4Vectors::DataFrame] with provenance stored in
#'   `S4Vectors::metadata(x)$spamtp_gene_reference` (recording the HGNC
#'   version, organism, source URL, and MD5 checksum), or a single-row
#'   [S4Vectors::DataFrame] when `metadata = TRUE`.
#' @export
#' @examples
#' spaMTPdbGeneReference(metadata = TRUE)
spaMTPdbGeneReference <- function(
    version = "latest", localDir = NULL,
    metadata = FALSE, offline = FALSE,
    cacheDir = NULL, timeout = 1800, retries = 3L
) {
    .spamtpdb_validate_version_arg(version)
    .spamtpdb_validate_optional_string(localDir, "localDir")
    if (is.null(localDir)) .spamtpdb_option_dir("SpaMTPdb.gene_reference_dir")
    .spamtpdb_validate_flag(metadata, "metadata")
    .spamtpdb_validate_flag(offline, "offline")
    .spamtpdb_validate_optional_string(cacheDir, "cacheDir")
    if (is.null(cacheDir)) .spamtpdb_option_dir("SpaMTPdb.cache_dir")
    .spamtpdb_validate_download_args(timeout, retries)
    manifest <- .spamtpdb_gene_manifest()
    version <- .spamtpdb_resolve_version(manifest, version)
    row <- manifest[manifest$version == version, , drop = FALSE]
    if (nrow(row) != 1L) {
        stop("Gene reference version is not unique.", call. = FALSE)
    }
    if (metadata) return(.spamtpdb_as_dataframe(row))
    path <- .spamtpdb_resolve_gene_path(
        row, localDir, offline, cacheDir, timeout, retries
    )
    raw_table <- read.delim(
        path,
        quote = "\"", comment.char = "",
        colClasses = "character", check.names = FALSE
    )
    required <- c(
        "hgnc_id", "symbol", "status", "prev_symbol", "alias_symbol",
        "entrez_id", "ensembl_gene_id", "uniprot_ids"
    )
    if (!all(required %in% names(raw_table))) {
        stop(
            "HGNC reference is missing required identifier columns.",
            call. = FALSE
        )
    }
    value <- .spamtpdb_as_dataframe(raw_table)
    metadata(value)$spamtp_gene_reference <- list(
        provider = "SpaMTPdb",
        resource = "hgnc_gene_reference",
        version = version,
        organism = "Homo sapiens",
        taxonomy_id = 9606L,
        source_url = paste0(row$location_prefix, row$rdata_path),
        md5 = row$md5
    )
    value
}
