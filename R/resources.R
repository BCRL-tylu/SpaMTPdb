.spamtpdb_hub_state <- new.env(parent = emptyenv())

.spamtpdb_resource_descriptions <- c(
    chem_props =
        "Pruned RaMP chemical properties, formulas, masses, and SMILES",
    source_df =
        "Cross-database compound and gene identifier mappings",
    analyte =
        "RaMP compound and gene analyte table",
    analytehaspathway =
        "Compound and gene pathway membership links",
    pathway =
        "RaMP pathway metadata and source identifiers",
    ramp_db_metadata =
        "RaMP build provenance and graph harmonisation summary",
    ramp_hmdb =
        "Harmonised HMDB/SMPDB pathway reaction/interaction topology graphs",
    ramp_kegg =
        "Harmonised KEGG pathway reaction/interaction topology graphs",
    ramp_reactome =
        "Harmonised Reactome pathway reaction/interaction topology graphs",
    ramp_wikipathway =
        "Harmonised WikiPathways reaction/interaction topology graphs",
    hmdb_db =
        "Legacy Nature Methods HMDB metabolite mass reference table",
    chebi_db =
        "Legacy Nature Methods ChEBI metabolite mass reference table",
    lipidmaps_db =
        "Legacy Nature Methods LIPID MAPS metabolite mass reference table",
    gnps_db =
        "Legacy Nature Methods GNPS metabolite mass reference table",
    filtered_fmp10 =
        "Curated FMP-10 derivatised metabolite mass reference",
    smiles_features =
        "Precomputed SMILES functional-group counts and ionisation priors"
)

.spamtpdb_validate_flag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
        stop(name, " must be TRUE or FALSE.", call. = FALSE)
    }
    invisible(NULL)
}

.spamtpdb_validate_optional_string <- function(x, name) {
    valid <- is.null(x) ||
        (is.character(x) && length(x) == 1L &&
            !is.na(x) && nzchar(trimws(x)))
    if (!valid) {
        stop(
            name, " must be NULL or one non-empty character string.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_validate_string <- function(x, name) {
    if (!is.character(x) || length(x) != 1L ||
        is.na(x) || !nzchar(trimws(x))) {
        stop(
            name, " must be one non-empty character string.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_validate_string_vector <- function(x, name) {
    valid <- is.null(x) ||
        (is.character(x) && length(x) >= 1L &&
            !anyNA(x) && all(nzchar(trimws(x))))
    if (!valid) {
        stop(
            name,
            " must be NULL or a character vector of non-empty strings.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_validate_version_arg <- function(version, name = "version") {
    if (is.null(version)) return(invisible(NULL))
    if (!is.character(version) || length(version) != 1L ||
        is.na(version) || !nzchar(trimws(version))) {
        stop(
            name, " must be a single non-empty character string or ",
            "\"latest\".",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_validate_hub <- function(hub) {
    if (!is.null(hub) && !is(hub, "Hub")) {
        stop(
            "hub must be NULL or an AnnotationHub 'Hub' object.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_option_dir <- function(option_name) {
    val <- getOption(option_name)
    if (is.null(val)) return("")
    if (!is.character(val) || length(val) != 1L || is.na(val)) {
        stop(
            "Option '", option_name,
            "' must be NULL or one character string.",
            call. = FALSE
        )
    }
    if (!nzchar(val)) return("")
    if (!nzchar(trimws(val))) {
        stop(
            "Option '", option_name,
            "' must not be whitespace-only.",
            call. = FALSE
        )
    }
    val
}

.spamtpdb_validate_resource_options <- function(
    localDir = NULL, hub = NULL, metadata = FALSE, offline = FALSE,
    fallbackUrl = TRUE, cacheDir = NULL, timeout = 1800, retries = 3L,
    verify = TRUE
) {
    .spamtpdb_validate_optional_string(localDir, "localDir")
    if (is.null(localDir)) .spamtpdb_option_dir("SpaMTPdb.resource_dir")
    .spamtpdb_validate_hub(hub)
    .spamtpdb_validate_flag(metadata, "metadata")
    .spamtpdb_validate_flag(offline, "offline")
    .spamtpdb_validate_flag(fallbackUrl, "fallbackUrl")
    .spamtpdb_validate_optional_string(cacheDir, "cacheDir")
    if (is.null(cacheDir)) .spamtpdb_option_dir("SpaMTPdb.cache_dir")
    .spamtpdb_validate_download_args(timeout, retries)
    .spamtpdb_validate_flag(verify, "verify")
    invisible(NULL)
}

.spamtpdb_manifest <- function() {
    ## The manifest lives outside inst/extdata because AnnotationHubData reads
    ## every CSV in that directory as Hub metadata.
    path <- system.file(
        "manifest", "resource_manifest.csv", package = "SpaMTPdb"
    )
    if (!nzchar(path)) {
        stop("SpaMTPdb resource manifest is unavailable.", call. = FALSE)
    }
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

.spamtpdb_attach_descriptions <- function(manifest) {
    res_names <- tolower(as.character(manifest$resource))
    desc <- unname(.spamtpdb_resource_descriptions[res_names])
    missing_idx <- is.na(desc) | !nzchar(desc)
    if (any(missing_idx)) {
        fallback <- if ("title" %in% names(manifest)) {
            as.character(manifest$title[missing_idx])
        } else {
            as.character(manifest$resource[missing_idx])
        }
        desc[missing_idx] <- fallback
    }
    manifest$description <- as.character(desc)
    manifest
}

.spamtpdb_as_dataframe <- function(x) {
    rownames(x) <- NULL
    if (inherits(x, "DataFrame")) x else DataFrame(x, check.names = FALSE)
}

.spamtpdb_resolve_version <- function(manifest, version) {
    .spamtpdb_validate_version_arg(version)
    versions <- unique(as.character(manifest$version))
    if (is.null(version) || identical(version, "latest")) {
        latest <- tail(sort(package_version(versions)), 1L)
        return(as.character(latest))
    }
    if (!version %in% versions) {
        stop(
            "SpaMTPdb version '", version, "' is unavailable. Available: ",
            paste(versions, collapse = ", "),
            call. = FALSE
        )
    }
    version
}

.spamtpdb_resolve_configured_dir <- function(
    localDir, option_name, env_name
) {
    if (!is.null(localDir)) {
        if (!dir.exists(localDir)) {
            stop("localDir does not exist: ", localDir, call. = FALSE)
        }
        return(normalizePath(localDir, mustWork = FALSE))
    }
    opt_dir <- .spamtpdb_option_dir(option_name)
    if (nzchar(opt_dir)) {
        if (!dir.exists(opt_dir)) {
            stop(
                "Configured option '", option_name,
                "' points to a directory that does not exist: ", opt_dir,
                call. = FALSE
            )
        }
        return(normalizePath(opt_dir, mustWork = FALSE))
    }
    env_dir <- Sys.getenv(env_name, "")
    if (nzchar(env_dir)) {
        if (!dir.exists(env_dir)) {
            stop(
                "Configured environment variable ", env_name,
                " points to a directory that does not exist: ", env_dir,
                call. = FALSE
            )
        }
        return(normalizePath(env_dir, mustWork = FALSE))
    }
    NULL
}

.spamtpdb_local_dir <- function(localDir = NULL) {
    .spamtpdb_resolve_configured_dir(
        localDir, "SpaMTPdb.resource_dir", "SPAMTPDB_RESOURCE_DIR"
    )
}

.spamtpdb_local_file <- function(row, localDir) {
    if (is.null(localDir)) return(NULL)
    candidates <- unique(c(
        file.path(localDir, row$version, row$file_name),
        file.path(localDir, row$file_name),
        file.path(localDir, paste0(row$resource, "_", row$version, ".rds")),
        file.path(localDir, paste0(row$resource, ".rds"))
    ))
    found <- candidates[file.exists(candidates)]
    if (length(found)) found[[1L]] else NULL
}

.spamtpdb_read_local <- function(path, dispatch_class) {
    if (tolower(dispatch_class) %in% c("rds", "rda")) {
        if (tolower(dispatch_class) == "rds") return(readRDS(path))
        environment <- new.env(parent = emptyenv())
        loaded <- load(path, envir = environment)
        if (length(loaded) != 1L) {
            stop(
                "Local Rda resource must contain exactly one object.",
                call. = FALSE
            )
        }
        return(environment[[loaded]])
    }
    normalizePath(path, mustWork = TRUE)
}

.spamtpdb_chmod_shared <- function(path, mode = "0664") {
    if (.Platform$OS.type == "windows" || !file.exists(path)) {
        return(invisible(FALSE))
    }
    info <- file.info(path)
    if (nrow(info) != 1L || is.na(info$mode)) return(invisible(FALSE))
    target <- as.octmode(mode)
    if ((info$mode & target) == target) return(invisible(TRUE))
    current_user <- Sys.info()[["user"]]
    if (!is.na(info$uname) && nzchar(current_user) &&
        !identical(info$uname, current_user)) {
        return(invisible(FALSE))
    }
    Sys.chmod(path, mode = mode, use_umask = FALSE)
}

.spamtpdb_assert_cache_writable <- function(target) {
    resolved <- normalizePath(target, mustWork = FALSE)
    sqlite_path <- file.path(resolved, "BiocFileCache.sqlite")
    bfc_lock <- file.path(resolved, "BiocFileCache.sqlite.LOCK")
    writable <- dir.exists(resolved) &&
        file.access(resolved, 2) == 0L &&
        (!file.exists(sqlite_path) || file.access(sqlite_path, 2) == 0L) &&
        (!file.exists(bfc_lock) || file.access(bfc_lock, 2) == 0L)
    if (!writable) {
        stop(
            "SpaMTPdb cache directory is not writable: ", resolved,
            ". Relocate the cache via cacheDir = ..., ",
            "options(SpaMTPdb.cache_dir = ...), or SPAMTPDB_CACHE_DIR.",
            call. = FALSE
        )
    }
    invisible(resolved)
}

.spamtpdb_cache_dir <- function(cacheDir = NULL, create = TRUE) {
    if (is.null(cacheDir)) {
        cacheDir <- .spamtpdb_option_dir("SpaMTPdb.cache_dir")
    }
    if (!nzchar(cacheDir)) {
        cacheDir <- Sys.getenv("SPAMTPDB_CACHE_DIR", "")
    }
    if (!nzchar(cacheDir)) {
        cacheDir <- tools::R_user_dir("SpaMTPdb", which = "cache")
    }
    if (!create) return(normalizePath(cacheDir, mustWork = FALSE))
    if (!dir.exists(cacheDir)) {
        dir.create(cacheDir, recursive = TRUE, showWarnings = FALSE)
    }
    .spamtpdb_assert_cache_writable(cacheDir)
    normalizePath(cacheDir, mustWork = TRUE)
}

.spamtpdb_with_lock <- function(
    lock_path, expr, timeout_ms = 60000, wait_message = NULL
) {
    dir.create(dirname(lock_path), recursive = TRUE, showWarnings = FALSE)
    lk <- if (!is.null(wait_message)) {
        lock(lock_path, timeout = 0)
    } else {
        lock(lock_path, timeout = as.numeric(timeout_ms))
    }
    if (is.null(lk) && !is.null(wait_message)) {
        message(wait_message)
        lk <- lock(lock_path, timeout = as.numeric(timeout_ms))
    }
    if (is.null(lk)) {
        stop(
            "Timed out acquiring SpaMTPdb cache lock: ", lock_path,
            call. = FALSE
        )
    }
    on.exit(unlock(lk), add = TRUE)
    .spamtpdb_chmod_shared(lock_path, "0664")
    force(expr)
}

.spamtpdb_key_lock_path <- function(root, key) {
    safe_key <- gsub("[^A-Za-z0-9._-]", "_", as.character(key[[1L]]))
    file.path(root, paste0(".spamtpdb_key_", safe_key, ".lock"))
}

.spamtpdb_cache_key <- function(row) {
    paste0(
        as.character(row$resource[[1L]]), "_",
        as.character(row$version[[1L]])
    )
}

.spamtpdb_bfc <- function(cacheDir = NULL, create = TRUE) {
    root <- .spamtpdb_cache_dir(cacheDir, create = create)
    sqlite_path <- file.path(root, "BiocFileCache.sqlite")
    bfc_lock <- file.path(root, "BiocFileCache.sqlite.LOCK")
    sqlite_ready <- file.exists(sqlite_path) &&
        isTRUE(file.info(sqlite_path)$size > 0)
    if (!create) {
        if (!dir.exists(root) || !sqlite_ready) return(NULL)
        can_lock <- file.access(root, 2) == 0L &&
            (!file.exists(bfc_lock) || file.access(bfc_lock, 2) == 0L)
        if (!can_lock) return(NULL)
        return(BiocFileCache(root, ask = FALSE))
    }
    if (!sqlite_ready) {
        init_lock <- file.path(root, ".spamtpdb_bfc_init.lock")
        bfc <- .spamtpdb_with_lock(init_lock, BiocFileCache(root, ask = FALSE))
    } else {
        bfc <- BiocFileCache(root, ask = FALSE)
    }
    .spamtpdb_chmod_shared(sqlite_path, "0664")
    .spamtpdb_chmod_shared(bfc_lock, "0664")
    bfc
}

.spamtpdb_file_valid <- function(path, row) {
    if (!file.exists(path) || isTRUE(file.info(path)$isdir)) return(FALSE)
    expected_bytes <- row$bytes
    if (!is.numeric(expected_bytes) || is.complex(expected_bytes) ||
        length(expected_bytes) != 1L || !is.finite(expected_bytes) ||
        expected_bytes <= 0 || file.info(path)$size != expected_bytes) {
        return(FALSE)
    }
    expected_md5 <- tolower(as.character(row$md5))
    if (length(expected_md5) != 1L || is.na(expected_md5) ||
        !grepl("^[0-9a-f]{32}$", expected_md5)) {
        return(FALSE)
    }
    identical(tolower(unname(tools::md5sum(path))), expected_md5)
}

.spamtpdb_sqlite_ro_paths <- function(root, key) {
    sqlite_path <- file.path(root, "BiocFileCache.sqlite")
    if (!file.exists(sqlite_path) || file.access(sqlite_path, 4) != 0L ||
        !isTRUE(file.info(sqlite_path)$size > 0) ||
        !requireNamespace("DBI", quietly = TRUE) ||
        !requireNamespace("RSQLite", quietly = TRUE)) {
        return(NULL)
    }
    tryCatch({
        con <- DBI::dbConnect(
            RSQLite::SQLite(), sqlite_path, flags = RSQLite::SQLITE_RO
        )
        on.exit(DBI::dbDisconnect(con), add = TRUE)
        res <- DBI::dbGetQuery(
            con,
            "SELECT rpath FROM resource WHERE rname = ?",
            params = list(as.character(key[[1L]]))
        )
        if (!nrow(res)) return(character())
        paths <- as.character(res$rpath)
        rel <- !grepl("^(/|[A-Za-z]:[/\\\\])", paths)
        paths[rel] <- file.path(root, paths[rel])
        paths
    }, error = function(e) NULL)
}

.spamtpdb_cache_status <- function(bfc, key, row) {
    hits <- bfcquery(bfc, key, field = "rname", exact = TRUE)
    if (nrow(hits) == 0L) return(list(status = "miss", path = NULL))
    paths <- unname(bfcpath(bfc, rids = hits$rid))
    valid <- vapply(paths, .spamtpdb_file_valid, logical(1), row = row)
    if (any(valid)) {
        return(list(status = "hit", path = paths[which(valid)[[1L]]]))
    }
    list(status = "corrupt", path = NULL)
}

.spamtpdb_cache_read_state <- function(row, cacheDir = NULL) {
    key <- .spamtpdb_cache_key(row)
    bfc <- .spamtpdb_bfc(cacheDir, create = FALSE)
    if (!is.null(bfc)) return(.spamtpdb_cache_status(bfc, key, row))
    root <- .spamtpdb_cache_dir(cacheDir, create = FALSE)
    ro_paths <- .spamtpdb_sqlite_ro_paths(root, key)
    if (is.null(ro_paths) || !length(ro_paths)) {
        return(list(status = "miss", path = NULL))
    }
    valid <- vapply(ro_paths, .spamtpdb_file_valid, logical(1), row = row)
    if (any(valid)) {
        return(list(status = "hit", path = ro_paths[which(valid)[[1L]]]))
    }
    list(status = "corrupt", path = NULL)
}

.spamtpdb_cache_lookup <- function(row, cacheDir = NULL, wait_ms = 60000) {
    state <- .spamtpdb_cache_read_state(row, cacheDir)
    if (!identical(state$status, "corrupt")) return(state)
    root <- .spamtpdb_cache_dir(cacheDir, create = FALSE)
    if (!dir.exists(root) || file.access(root, 2) != 0L) return(state)
    key <- .spamtpdb_cache_key(row)
    key_lock <- .spamtpdb_key_lock_path(root, key)
    probe <- lock(key_lock, timeout = 0)
    if (!is.null(probe)) {
        unlock(probe)
        .spamtpdb_chmod_shared(key_lock, "0664")
        return(state)
    }
    wait_note <- paste(
        c(
            "Waiting for another process to finish downloading SpaMTPdb ",
            "resource '", as.character(row$resource[[1L]]), "'..."
        ),
        collapse = ""
    )
    .spamtpdb_with_lock(
        key_lock,
        .spamtpdb_cache_read_state(row, cacheDir),
        timeout_ms = wait_ms,
        wait_message = wait_note
    )
}

.spamtpdb_cached_file <- function(row, cacheDir = NULL) {
    .spamtpdb_cache_lookup(row, cacheDir)$path
}

.spamtpdb_verify_local <- function(path, row, verify) {
    if (verify && !.spamtpdb_file_valid(path, row)) {
        stop(
            "Local resource '", row$resource,
            "' failed its size or MD5 check. ",
            "Use verify = FALSE only for intentional development fixtures, ",
            "not to label modified data as an official release.",
            call. = FALSE
        )
    }
    path
}

.spamtpdb_validate_download_args <- function(timeout, retries) {
    if (!is.numeric(timeout) || is.complex(timeout) || length(timeout) != 1L ||
        !is.finite(timeout) || timeout < 1) {
        stop(
            "timeout must be one finite number of seconds >= 1.",
            call. = FALSE
        )
    }
    if (!is.numeric(retries) || is.complex(retries) || length(retries) != 1L ||
        !is.finite(retries) || retries < 1 ||
        retries > .Machine$integer.max || retries != floor(retries)) {
        stop(
            "retries must be one positive whole number <= ",
            .Machine$integer.max, ".",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.spamtpdb_set_timeout <- function(timeout) {
    old_timeout <- getOption("timeout")
    old_numeric <- 60
    if (is.numeric(old_timeout) && !is.complex(old_timeout) &&
        length(old_timeout) == 1L && is.finite(old_timeout) &&
        old_timeout >= 1) {
        old_numeric <- old_timeout
    }
    options(timeout = max(old_numeric, timeout))
    old_timeout
}

.spamtpdb_format_bytes <- function(bytes) {
    b <- as.numeric(bytes[[1L]])
    if (!is.finite(b) || b < 0) return("unknown size")
    if (b >= 1e9) return(sprintf("%.2f GB", b / 1e9))
    if (b >= 1e6) return(sprintf("%.1f MB", b / 1e6))
    if (b >= 1e3) return(sprintf("%.1f KB", b / 1e3))
    paste(c(as.character(round(b)), " B"), collapse = "")
}

.spamtpdb_source_label <- function(url) {
    if (grepl("^file://", url, ignore.case = TRUE)) return("local URI")
    if (grepl("zenodo\\.org", url, ignore.case = TRUE)) return("Zenodo")
    if (grepl("hgnc|genenames|googleapis", url, ignore.case = TRUE)) {
        return("HGNC archive")
    }
    "source URL"
}

.spamtpdb_bfc_prune_key <- function(bfc, key, row) {
    existing <- bfcquery(bfc, key, field = "rname", exact = TRUE)
    if (nrow(existing) == 0L) return(NULL)
    paths <- unname(bfcpath(bfc, rids = existing$rid))
    valid <- vapply(paths, .spamtpdb_file_valid, logical(1), row = row)
    if (any(valid)) {
        keep_idx <- which(valid)[[1L]]
        drop_rids <- existing$rid[-keep_idx]
        if (length(drop_rids)) bfcremove(bfc, rids = drop_rids)
        return(paths[[keep_idx]])
    }
    bfcremove(bfc, rids = existing$rid)
    NULL
}

.spamtpdb_http_get <- function(url, dest, timeout_sec) {
    old_timeout <- .spamtpdb_set_timeout(timeout_sec)
    on.exit(options(timeout = old_timeout), add = TRUE)
    status <- download.file(
        url, destfile = dest, method = "libcurl", mode = "wb", quiet = TRUE
    )
    if (!identical(as.integer(status), 0L)) {
        stop("download.file exited with status ", status, call. = FALSE)
    }
    dest
}

.spamtpdb_fetch_to_temp <- function(url, tmp_dl, row, timeout_sec) {
    state <- new.env(parent = emptyenv())
    state$warnings <- character()
    result <- tryCatch(
        withCallingHandlers(
            {
                .spamtpdb_http_get(url, tmp_dl, timeout_sec)
                if (!.spamtpdb_file_valid(tmp_dl, row)) {
                    stop(
                        "downloaded file failed its size or MD5 check",
                        call. = FALSE
                    )
                }
                list(success = TRUE, path = tmp_dl)
            },
            warning = function(w) {
                state$warnings <- c(state$warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(error) {
            msg <- conditionMessage(error)
            if (length(state$warnings)) {
                msg <- paste(c(msg, state$warnings), collapse = "; ")
            }
            list(success = FALSE, message = msg)
        }
    )
    if (!result$success && file.exists(tmp_dl)) unlink(tmp_dl)
    result
}

.spamtpdb_register_temp <- function(cacheDir, root, key, tmp_dl, row) {
    .spamtpdb_chmod_shared(tmp_dl, "0664")
    write_lock <- file.path(root, ".spamtpdb_bfc_write.lock")
    .spamtpdb_with_lock(write_lock, timeout_ms = 60000, expr = {
        bfc <- .spamtpdb_bfc(cacheDir, create = TRUE)
        existing <- .spamtpdb_bfc_prune_key(bfc, key, row)
        if (!is.null(existing)) {
            if (file.exists(tmp_dl)) unlink(tmp_dl)
            return(existing)
        }
        added <- bfcadd(
            bfc, rname = key, fpath = tmp_dl,
            rtype = "local", action = "move", fname = "unique"
        )
        dest <- unname(added)[[1L]]
        .spamtpdb_chmod_shared(dest, "0664")
        .spamtpdb_chmod_shared(file.path(root, "BiocFileCache.sqlite"), "0664")
        dest
    })
}

.spamtpdb_download_locked <- function(
    row, cacheDir, root, key, safe_key, url, effective_timeout, retries
) {
    recheck <- .spamtpdb_cache_read_state(row, cacheDir)
    if (identical(recheck$status, "hit")) return(recheck$path)
    message(
        "Downloading SpaMTPdb resource '", row$resource[[1L]],
        "' (v", row$version[[1L]], ", ",
        .spamtpdb_format_bytes(row$bytes), ") from ",
        .spamtpdb_source_label(url), "..."
    )
    ext <- paste0("_", basename(as.character(row$file_name[[1L]])))
    last_error <- NULL
    for (attempt in seq_len(retries)) {
        tmp_dl <- tempfile(
            pattern = paste0(".spamtpdb_dl_", safe_key, "_"),
            tmpdir = root, fileext = ext
        )
        on.exit(if (file.exists(tmp_dl)) unlink(tmp_dl), add = TRUE)
        fetched <- .spamtpdb_fetch_to_temp(url, tmp_dl, row, effective_timeout)
        if (fetched$success) {
            return(.spamtpdb_register_temp(cacheDir, root, key, tmp_dl, row))
        }
        last_error <- fetched$message
    }
    stop(
        "Failed to download verified SpaMTPdb resource '",
        row$resource[[1L]], "' after ", retries, " attempt(s): ",
        last_error,
        ". For offline or HPC use, run prefetchSpaMTPdb() on a ",
        "connected node first, stage files in localDir, or pass ",
        "offline = TRUE with a pre-populated cacheDir.",
        call. = FALSE
    )
}

.spamtpdb_download <- function(
    row, cacheDir = NULL, timeout = 1800, retries = 3L
) {
    .spamtpdb_validate_optional_string(cacheDir, "cacheDir")
    if (is.null(cacheDir)) .spamtpdb_option_dir("SpaMTPdb.cache_dir")
    .spamtpdb_validate_download_args(timeout, retries)
    cached <- .spamtpdb_cached_file(row, cacheDir)
    if (!is.null(cached)) return(cached)

    url <- paste0(
        as.character(row$location_prefix[[1L]]),
        as.character(row$rdata_path[[1L]])
    )
    old_timeout <- .spamtpdb_set_timeout(timeout)
    on.exit(options(timeout = old_timeout), add = TRUE)
    effective_timeout <- getOption("timeout")
    lock_ms <- (as.numeric(retries) * as.numeric(effective_timeout) + 30) *
        1000
    root <- .spamtpdb_cache_dir(cacheDir, create = TRUE)
    key <- .spamtpdb_cache_key(row)
    safe_key <- gsub("[^A-Za-z0-9._-]", "_", key)
    key_lock <- .spamtpdb_key_lock_path(root, key)
    wait_note <- paste(
        c(
            "Waiting for another process to finish downloading SpaMTPdb ",
            "resource '", as.character(row$resource[[1L]]), "'..."
        ),
        collapse = ""
    )
    .spamtpdb_with_lock(
        key_lock, timeout_ms = lock_ms, wait_message = wait_note, expr = {
            .spamtpdb_download_locked(
                row, cacheDir, root, key, safe_key, url,
                effective_timeout, retries
            )
        }
    )
}

.spamtpdb_maybe_note_cold_hub <- function() {
    if (isTRUE(.spamtpdb_hub_state$cold_note_shown)) return(invisible(NULL))
    ah_cache <- tryCatch(
        getAnnotationHubOption("CACHE"), error = function(e) ""
    )
    has_index <- is.character(ah_cache) && length(ah_cache) == 1L &&
        nzchar(ah_cache) && dir.exists(ah_cache) &&
        length(list.files(
            ah_cache, pattern = "annotationhub\\.sqlite3$", ignore.case = TRUE
        )) > 0L
    if (!has_index) {
        .spamtpdb_hub_state$cold_note_shown <- TRUE
        message(
            "Initializing local AnnotationHub metadata index on first use ",
            "(one-time setup; SpaMTPdb falls back to Zenodo automatically if ",
            "records are not yet in the current Bioconductor Hub snapshot)..."
        )
    }
    invisible(NULL)
}

.spamtpdb_hub_extract <- function(ah, rows) {
    hits <- query(ah, c("SpaMTPdb", rows$title))
    hit_metadata <- as.data.frame(mcols(hits))
    exact <- which(as.character(hit_metadata$title) == rows$title)
    if (!length(exact)) {
        stop(
            "resource has not yet been ingested into AnnotationHub",
            call. = FALSE
        )
    }
    list(success = TRUE, value = hits[[exact[[1L]]]])
}

.spamtpdb_hub_cache_key <- function() {
    paste(
        c(
            as.character(getAnnotationHubOption("URL")),
            as.character(getAnnotationHubOption("CACHE")),
            as.character(getAnnotationHubOption("LOCAL"))
        ),
        collapse = "\r"
    )
}

.spamtpdb_init_default_hub <- function(use_session_cache, hub_key) {
    if (use_session_cache) .spamtpdb_maybe_note_cold_hub()
    ah <- AnnotationHub(ask = FALSE)
    if (!use_session_cache) return(list(hub = ah, empty = NULL))
    if (length(query(ah, "SpaMTPdb")) == 0L) {
        msg <- paste(
            c("resource has not yet been ingested into AnnotationHub"),
            collapse = ""
        )
        .spamtpdb_hub_state[[hub_key]] <- list(status = "empty", message = msg)
        return(list(hub = ah, empty = list(success = FALSE, message = msg)))
    }
    .spamtpdb_hub_state[[hub_key]] <- list(status = "ready", hub = ah)
    list(hub = ah, empty = NULL)
}

.spamtpdb_lookup_hub <- function(rows, hub = NULL, bundle_state = NULL) {
    if (is.null(hub) && !is.null(bundle_state) &&
        !is.null(bundle_state$failed)) {
        return(bundle_state$failed)
    }
    use_session_cache <- is.null(hub) &&
        identical(AnnotationHub, AnnotationHub::AnnotationHub) &&
        identical(query, AnnotationHub::query)
    hub_key <- if (use_session_cache) .spamtpdb_hub_cache_key() else NULL
    if (use_session_cache) {
        entry <- .spamtpdb_hub_state[[hub_key]]
        if (!is.null(entry) && identical(entry$status, "empty")) {
            return(list(success = FALSE, message = entry$message))
        }
        if (!is.null(entry) && identical(entry$status, "ready")) {
            hub <- entry$hub
        }
    }
    if (is.null(hub) && !is.null(bundle_state) && !is.null(bundle_state$hub)) {
        hub <- bundle_state$hub
    }
    tryCatch(
        {
            if (is.null(hub)) {
                init <- .spamtpdb_init_default_hub(use_session_cache, hub_key)
                hub <- init$hub
                if (!is.null(bundle_state)) bundle_state$hub <- hub
                if (!is.null(init$empty)) return(init$empty)
            }
            .spamtpdb_hub_extract(hub, rows)
        },
        error = function(error) {
            out <- list(success = FALSE, message = conditionMessage(error))
            if (is.null(hub) && !is.null(bundle_state)) {
                bundle_state$failed <- out
            }
            out
        }
    )
}

.spamtpdb_check_class <- function(value, row, verified_md5 = FALSE) {
    expected <- strsplit(row$r_data_class, "/", fixed = TRUE)[[1L]]
    valid <- vapply(
        expected,
        function(expected_class) inherits(value, expected_class),
        logical(1)
    )
    if (!any(valid)) {
        stop(
            "Resource '", row$resource, "' has class ",
            paste(class(value), collapse = "/"), "; expected ",
            paste(expected, collapse = "/"), ".",
            call. = FALSE
        )
    }
    .spamtpdb_repair_pathway_interactions(
        value,
        resource = as.character(row$resource[[1L]]),
        version = as.character(row$version[[1L]]),
        verified_md5 = verified_md5
    )
}

.spamtpdb_offline_error <- function(
    resource, cache_state, local_dir = NULL, cacheDir = NULL
) {
    resolved_cache <- .spamtpdb_cache_dir(cacheDir, create = FALSE)
    if (identical(cache_state$status, "corrupt")) {
        if (!is.null(local_dir)) {
            stop(
                "Cached resource '", resource,
                "' failed its size or MD5 verification and cannot be ",
                "re-downloaded with offline = TRUE (searched localDir '",
                local_dir, "' and cacheDir '", resolved_cache, "'). ",
                "On HPC systems, run prefetchSpaMTPdb() on a login node ",
                "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
                call. = FALSE
            )
        }
        stop(
            "Cached resource '", resource,
            "' failed its size or MD5 verification and cannot be ",
            "re-downloaded with offline = TRUE (searched cacheDir '",
            resolved_cache, "'). ",
            "On HPC systems, run prefetchSpaMTPdb() on a login node ",
            "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
            call. = FALSE
        )
    }
    if (!is.null(local_dir)) {
        stop(
            "Resource '", resource, "' is not present in localDir '",
            local_dir, "' or verified cacheDir '", resolved_cache,
            "' and offline = TRUE. ",
            "On HPC systems, run prefetchSpaMTPdb() on a login node ",
            "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
            call. = FALSE
        )
    }
    stop(
        "Resource '", resource, "' is not present in verified cacheDir '",
        resolved_cache, "' and offline = TRUE. ",
        "On HPC systems, run prefetchSpaMTPdb() on a login node ",
        "first or set cacheDir / SPAMTPDB_CACHE_DIR.",
        call. = FALSE
    )
}

#' List SpaMTPdb resources
#'
#' @param version RaMP/SpaMTPdb resource version. `NULL` selects all versions.
#' @param category Optional character vector of resource categories.
#' @param defaultOnly Return only resources used by the default SpaMTP
#'   annotation and pathway pipelines.
#'
#' @return An [S4Vectors::DataFrame] describing available resources, including
#'   a `description` column summarising each table's role in `SpaMTP`.
#' @export
#'
#' @examples
#' spaMTPdbResources(defaultOnly = TRUE)
spaMTPdbResources <- function(
    version = NULL, category = NULL, defaultOnly = FALSE
) {
    .spamtpdb_validate_flag(defaultOnly, "defaultOnly")
    .spamtpdb_validate_string_vector(category, "category")
    .spamtpdb_validate_version_arg(version)
    manifest <- .spamtpdb_attach_descriptions(.spamtpdb_manifest())
    if (!is.null(category)) {
        valid_categories <- unique(as.character(manifest$category))
        unknown <- setdiff(category, valid_categories)
        if (length(unknown)) {
            stop(
                "Unknown SpaMTPdb category: ",
                paste(unknown, collapse = ", "),
                ". Valid categories: ",
                paste(valid_categories, collapse = ", "), ".",
                call. = FALSE
            )
        }
    }
    if (!is.null(version)) {
        version <- .spamtpdb_resolve_version(manifest, version)
        manifest <- manifest[manifest$version == version, , drop = FALSE]
    }
    if (!is.null(category)) {
        manifest <- manifest[manifest$category %in% category, , drop = FALSE]
    }
    if (isTRUE(defaultOnly)) {
        manifest <- manifest[manifest$default, , drop = FALSE]
    }
    .spamtpdb_as_dataframe(manifest)
}

#' Retrieve one SpaMTP annotation resource
#'
#' Resources are resolved in order: a staged local directory (`localDir`, the
#' `SpaMTPdb.resource_dir` option, or the `SPAMTPDB_RESOURCE_DIR` environment
#' variable), a verified `BiocFileCache` download cache, then
#' the matching AnnotationHub record, and finally the immutable Zenodo source
#' URL recorded in the resource manifest. Local files (when `verify = TRUE`),
#' `BiocFileCache` entries, and Zenodo fallback downloads are verified against
#' the recorded size and MD5 checksum, whereas `AnnotationHub`-served R objects
#' rely on `AnnotationHub`'s cache management and are checked for expected R
#' class on load. Verified `BiocFileCache` entries are usable with
#' `offline = TRUE`.
#'
#' @param resource Resource name; see [spaMTPdbResources()].
#' @param version Resource version or `"latest"`.
#' @param localDir Optional directory containing staged `.rds` resources.
#' @param hub Optional pre-created `AnnotationHub` object.
#' @param metadata Return the registry row as an [S4Vectors::DataFrame] without
#'   loading the resource.
#' @param offline If `TRUE`, use local files or a verified cache only; never
#'   query AnnotationHub or Zenodo.
#' @param fallbackUrl If `TRUE`, use the immutable Zenodo source URL when the
#'   resource has not yet been ingested into AnnotationHub.
#' @param cacheDir Cache directory managed by `BiocFileCache`
#'   for source-URL downloads. Defaults to `SpaMTPdb.cache_dir`,
#'   `SPAMTPDB_CACHE_DIR`, or [tools::R_user_dir()].
#' @param timeout One finite numeric timeout in seconds, at least 1, for the
#'   source-URL fallback.
#' @param retries One positive whole number of verified download attempts,
#'   no greater than `.Machine$integer.max`.
#' @param verify Verify local files against the published size and checksum.
#'   Set to `FALSE` only for intentional development fixtures. Downloaded and
#'   cached files are always verified; loaded object classes are always checked.
#'
#' @details Pathway interaction resources preserve source reaction labels and
#'   per-edge direction. For the immutable RaMP 3.0.7 files, correction maps
#'   are applied on load and recorded in the `spamtp_interaction_repair`
#'   attribute; unverified or Hub-loaded topology objects are checked against
#'   the expected SHA-256 fingerprint first, emitting a warning and returning
#'   the resource unpatched on mismatch. Published files and checksums remain
#'   unchanged.
#'
#'   Resources in category `"legacy"` (`default = FALSE`) are retained solely
#'   for reproducing published SpaMTP 1.x analyses and FMP10 workflows; new
#'   analyses should use the default RaMP 3.0.7 resources. Upstream database
#'   snapshots remain governed by their original provider terms as documented
#'   in `inst/COPYRIGHTS`.
#'
#' @return The requested R object, or a single-row [S4Vectors::DataFrame] when
#'   `metadata = TRUE`.
#' @export
#'
#' @examples
#' spaMTPdbResource("chem_props", metadata = TRUE)
spaMTPdbResource <- function(
    resource, version = "latest", localDir = NULL,
    hub = NULL, metadata = FALSE, offline = FALSE,
    fallbackUrl = TRUE, cacheDir = NULL,
    timeout = 1800, retries = 3L, verify = TRUE
) {
    .spamtpdb_validate_string(resource, "resource")
    .spamtpdb_validate_version_arg(version)
    .spamtpdb_validate_resource_options(
        localDir = localDir, hub = hub, metadata = metadata,
        offline = offline, fallbackUrl = fallbackUrl, cacheDir = cacheDir,
        timeout = timeout, retries = retries, verify = verify
    )
    manifest <- .spamtpdb_attach_descriptions(.spamtpdb_manifest())
    version <- .spamtpdb_resolve_version(manifest, version)
    key <- tolower(resource)
    rows <- manifest[
        tolower(manifest$resource) == key & manifest$version == version,
        , drop = FALSE
    ]
    if (nrow(rows) != 1L) {
        valid_names <- manifest$resource[manifest$version == version]
        stop(
            "Unknown SpaMTPdb resource '", resource, "' for version ",
            version, ". Valid resources: ",
            paste(valid_names, collapse = ", "), ".",
            call. = FALSE
        )
    }
    if (metadata) return(.spamtpdb_as_dataframe(rows))
    .spamtpdb_resolve_resource(
        resource, rows, localDir, hub, offline,
        fallbackUrl, cacheDir, timeout, retries, verify
    )
}

.spamtpdb_load_checked <- function(path, rows, verified_md5) {
    .spamtpdb_check_class(
        .spamtpdb_read_local(path, rows$dispatch_class),
        rows,
        verified_md5 = verified_md5
    )
}

.spamtpdb_resolve_resource <- function(
    resource, rows, localDir, hub, offline,
    fallbackUrl, cacheDir, timeout, retries, verify,
    bundle_state = NULL
) {
    resolved_local <- .spamtpdb_local_dir(localDir)
    local_file <- .spamtpdb_local_file(rows, resolved_local)
    if (!is.null(local_file)) {
        .spamtpdb_verify_local(local_file, rows, verify)
        return(.spamtpdb_load_checked(local_file, rows, verify))
    }
    cache_state <- .spamtpdb_cache_lookup(rows, cacheDir)
    if (identical(cache_state$status, "hit")) {
        return(.spamtpdb_load_checked(cache_state$path, rows, TRUE))
    }
    if (offline) {
        .spamtpdb_offline_error(resource, cache_state, resolved_local, cacheDir)
    }
    hub_result <- .spamtpdb_lookup_hub(rows, hub, bundle_state = bundle_state)
    if (hub_result$success) {
        return(.spamtpdb_check_class(hub_result$value, rows, FALSE))
    }
    if (fallbackUrl) {
        path <- .spamtpdb_download(rows, cacheDir, timeout, retries)
        return(.spamtpdb_load_checked(path, rows, TRUE))
    }
    stop(
        "AnnotationHub could not provide '", rows$title, "': ",
        hub_result$message,
        ". Configure localDir, run prefetchSpaMTPdb() for offline = TRUE, ",
        "or set fallbackUrl = TRUE.",
        call. = FALSE
    )
}

.spamtpdb_validate_bundle_dots <- function(extra) {
    arg_names <- names(extra)
    allowed <- setdiff(
        names(formals(spaMTPdbResource)), c("resource", "version")
    )
    if (is.null(arg_names) || any(!nzchar(arg_names)) ||
        anyDuplicated(arg_names) || !all(arg_names %in% allowed)) {
        bad <- if (is.null(arg_names)) "" else setdiff(arg_names, allowed)
        detail <- if (length(bad) && all(nzchar(bad))) {
            paste0(": ", paste(bad, collapse = ", "))
        } else {
            ""
        }
        stop(
            "Unused or unnamed argument(s) in spaMTPdbBundle()",
            detail, ".", call. = FALSE
        )
    }
    do.call(.spamtpdb_validate_resource_options, extra)
}

#' Retrieve a coherent set of SpaMTP annotation resources
#'
#' @param resources Character vector of resource names. By default, all core
#'   and topology resources marked `default = TRUE` for the selected version
#'   are returned.
#' @param version Resource version or `"latest"`.
#' @param ... Passed to [spaMTPdbResource()].
#'
#' @details Loading the entire default bundle (including all four pathway
#'   topology collections) requires roughly 1.4 GB in memory. Analyses that
#'   only require a subset of tables should specify `resources` explicitly:
#'
#'   \tabular{ll}{
#'     \strong{SpaMTP task} \tab \strong{Required SpaMTPdb resources} \cr
#'     Annotation (\code{annotateSM}) \tab
#'       \code{"chem_props"}, plus \code{"smiles_features"} for
#'       structure-aware ionisation scoring \cr
#'     Pathway enrichment \tab
#'       \code{c("chem_props", "source_df", "analyte",
#'       "analytehaspathway", "pathway")} (plus
#'       \code{\link{spaMTPdbGeneReference}} for human genes) \cr
#'     Pathway networks \tab
#'       Enrichment bundle above plus one or more of
#'       \code{c("ramp_kegg", "ramp_reactome", "ramp_wikipathway",
#'       "ramp_hmdb")} \cr
#'     Gene mapping \tab
#'       \code{"source_df"} plus \code{\link{spaMTPdbGeneReference}} \cr
#'   }
#'
#' @return A named list of resources from one database version.
#' @export
#'
#' @examples
#' spaMTPdbBundle(
#'     resources = c(
#'         "chem_props", "source_df", "analyte",
#'         "analytehaspathway", "pathway"
#'     ),
#'     metadata = TRUE
#' )
spaMTPdbBundle <- function(resources = NULL, version = "latest", ...) {
    extra <- list(...)
    if (...length()) .spamtpdb_validate_bundle_dots(extra)
    .spamtpdb_validate_string_vector(resources, "resources")
    .spamtpdb_validate_version_arg(version)
    manifest <- .spamtpdb_attach_descriptions(.spamtpdb_manifest())
    version <- .spamtpdb_resolve_version(manifest, version)
    if (is.null(resources)) {
        resources <- manifest$resource[
            manifest$version == version & manifest$default
        ]
    }
    if (isTRUE(extra$metadata)) {
        result <- lapply(resources, function(res) {
            do.call(
                spaMTPdbResource,
                c(list(resource = res, version = version), extra)
            )
        })
        return(stats::setNames(result, resources))
    }
    bundle_state <- new.env(parent = emptyenv())
    result <- lapply(resources, function(res) {
        .spamtpdb_bundle_one(res, version, manifest, extra, bundle_state)
    })
    stats::setNames(result, resources)
}

.spamtpdb_bundle_one <- function(res, version, manifest, extra, bundle_state) {
    .spamtpdb_validate_string(res, "resource")
    rows <- manifest[
        tolower(manifest$resource) == tolower(res) &
            manifest$version == version,
        , drop = FALSE
    ]
    if (nrow(rows) != 1L) {
        valid_names <- manifest$resource[manifest$version == version]
        stop(
            "Unknown SpaMTPdb resource '", res, "' for version ",
            version, ". Valid resources: ",
            paste(valid_names, collapse = ", "), ".",
            call. = FALSE
        )
    }
    defaults <- list(
        localDir = NULL, hub = NULL, offline = FALSE,
        fallbackUrl = TRUE, cacheDir = NULL,
        timeout = 1800, retries = 3L, verify = TRUE
    )
    opts <- utils::modifyList(defaults, extra, keep.null = TRUE)
    .spamtpdb_resolve_resource(
        res, rows, opts$localDir, opts$hub, opts$offline,
        opts$fallbackUrl, opts$cacheDir, opts$timeout, opts$retries,
        opts$verify, bundle_state = bundle_state
    )
}

#' Prefetch SpaMTPdb resources for offline and HPC compute nodes
#'
#' Downloads and verifies requested `SpaMTPdb` files into `BiocFileCache`
#' without deserialising large R objects into memory, preparing a local or
#' shared `cacheDir` on an HPC login node so compute-node jobs can run with
#' `offline = TRUE`.
#'
#' @param version RaMP/SpaMTPdb resource version or `"latest"`.
#' @param resources Optional character vector of RaMP resource names. When
#'   `NULL`, all `default = TRUE` resources for `version` are prefetched
#'   (plus `"smiles_features"` when `includeSmiles = TRUE`).
#' @param includeSmiles Logical; when `resources = NULL`, also prefetch
#'   `"smiles_features"` so offline structure-aware annotation works.
#' @param includeGeneReference Logical; also prefetch the fixed HGNC gene
#'   identifier archive used by [spaMTPdbGeneReference()].
#' @param geneReferenceVersion HGNC archive version or `"latest"`.
#' @param cacheDir Target `BiocFileCache` directory; defaults to
#'   `options(SpaMTPdb.cache_dir)`, `SPAMTPDB_CACHE_DIR`, or
#'   [tools::R_user_dir()].
#' @param timeout One finite numeric timeout in seconds (`>= 1`).
#' @param retries One positive whole number of download attempts.
#'
#' @return Invisibly returns an [S4Vectors::DataFrame] recording `resource`,
#'   `version`, `category`, `bytes`, `md5`, and verified cached `path`.
#' @export
#'
#' @examples
#' ## Inspect default resources that prefetchSpaMTPdb() caches on a login node:
#' spaMTPdbResources(version = "3.0.7", defaultOnly = TRUE)[, c(
#'     "resource", "bytes", "description"
#' )]
prefetchSpaMTPdb <- function(
    version = "latest", resources = NULL, includeSmiles = TRUE,
    includeGeneReference = TRUE, geneReferenceVersion = "latest",
    cacheDir = NULL, timeout = 1800, retries = 3L
) {
    .spamtpdb_validate_version_arg(version, "version")
    .spamtpdb_validate_string_vector(resources, "resources")
    .spamtpdb_validate_flag(includeSmiles, "includeSmiles")
    .spamtpdb_validate_flag(includeGeneReference, "includeGeneReference")
    .spamtpdb_validate_version_arg(geneReferenceVersion, "geneReferenceVersion")
    .spamtpdb_validate_optional_string(cacheDir, "cacheDir")
    if (is.null(cacheDir)) .spamtpdb_option_dir("SpaMTPdb.cache_dir")
    .spamtpdb_validate_download_args(timeout, retries)

    manifest <- .spamtpdb_manifest()
    resolved_ver <- .spamtpdb_resolve_version(manifest, version)
    ver_rows <- manifest[manifest$version == resolved_ver, , drop = FALSE]
    target_rows <- .spamtpdb_select_prefetch_rows(
        ver_rows, resources, includeSmiles, resolved_ver
    )
    records <- lapply(seq_len(nrow(target_rows)), function(i) {
        .spamtpdb_prefetch_row(
            target_rows[i, , drop = FALSE], cacheDir, timeout, retries
        )
    })
    if (isTRUE(includeGeneReference)) {
        records <- c(records, list(.spamtpdb_prefetch_gene(
            geneReferenceVersion, cacheDir, timeout, retries
        )))
    }
    out <- do.call(rbind, records)
    resolved_cache <- .spamtpdb_cache_dir(cacheDir, create = TRUE)
    message(
        "Prefetched ", nrow(out), " SpaMTPdb resource(s) (",
        .spamtpdb_format_bytes(sum(out$bytes)), ") in cacheDir: ",
        resolved_cache
    )
    invisible(.spamtpdb_as_dataframe(out))
}

.spamtpdb_prefetch_row <- function(row, cacheDir, timeout, retries) {
    p <- .spamtpdb_download(row, cacheDir, timeout, retries)
    data.frame(
        resource = as.character(row$resource[[1L]]),
        version = as.character(row$version[[1L]]),
        category = as.character(row$category[[1L]]),
        bytes = as.numeric(row$bytes[[1L]]),
        md5 = as.character(row$md5[[1L]]),
        path = p,
        stringsAsFactors = FALSE
    )
}

.spamtpdb_select_prefetch_rows <- function(
    ver_rows, resources, includeSmiles, resolved_ver
) {
    valid_names <- as.character(ver_rows$resource)
    if (is.null(resources)) {
        chosen <- valid_names[ver_rows$default]
        if (isTRUE(includeSmiles) && "smiles_features" %in% valid_names) {
            chosen <- unique(c(chosen, "smiles_features"))
        }
    } else {
        norm_req <- tolower(trimws(resources))
        idx <- match(norm_req, tolower(valid_names))
        if (anyNA(idx)) {
            unknown <- resources[is.na(idx)]
            stop(
                "Unknown SpaMTPdb resource(s) for version ", resolved_ver,
                ": ", paste(unknown, collapse = ", "),
                ". Valid resources: ",
                paste(valid_names, collapse = ", "), ".",
                call. = FALSE
            )
        }
        chosen <- unique(valid_names[idx])
    }
    ver_rows[match(chosen, valid_names), , drop = FALSE]
}

#' Report the available SpaMTPdb versions
#'
#' @return A character vector of resource versions, newest first.
#' @export
#'
#' @examples
#' spaMTPdbVersion()
spaMTPdbVersion <- function() {
    versions <- unique(as.character(.spamtpdb_manifest()$version))
    rev(as.character(sort(package_version(versions))))
}
