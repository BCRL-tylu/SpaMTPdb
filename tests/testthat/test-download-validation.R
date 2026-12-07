test_that("download arguments are validated before lookup or cache creation", {
    invalid <- list(NULL, numeric(), c(1, 2), "3", TRUE, NA_real_,
                    NaN, Inf, -Inf, 0, -1, 1 + 1i)
    cache <- tempfile("spamtpdb-invalid-")
    for (value in invalid) {
        expect_error(.spamtpdb_download(NULL, cache, timeout = value), "timeout")
        expect_error(.spamtpdb_download(NULL, cache, retries = value), "retries")
        expect_error(spaMTPdbResource("chem_props", metadata = TRUE,
                                      timeout = value), "timeout")
        expect_error(spaMTPdbGeneReference(metadata = TRUE,
                                           retries = value), "retries")
    }
    expect_false(dir.exists(cache))
    for (value in list(1.5, .Machine$integer.max + 1)) {
        expect_error(spaMTPdbResource("chem_props", metadata = TRUE,
                                      retries = value), "whole number")
    }
    expect_error(spaMTPdbGeneReference(metadata = TRUE, timeout = "60"),
                 "timeout")
    expect_no_error(spaMTPdbResource("chem_props", metadata = TRUE,
                                     timeout = 1.5, retries = 2))
    expect_no_error(spaMTPdbGeneReference(metadata = TRUE,
                                          timeout = 60L, retries = 1L))
})

test_that("invalid manifest sizes are rejected without coercion warnings", {
    path <- tempfile("spamtpdb-size-")
    on.exit(unlink(path), add = TRUE)
    writeLines("fixture", path)
    row <- list(bytes = file.info(path)$size,
                md5 = unname(tools::md5sum(path)))
    expect_true(.spamtpdb_file_valid(path, row))
    for (value in list(NULL, numeric(), "invalid", as.character(row$bytes),
                       c(1, 2), TRUE, NA_real_, Inf, 1 + 1i)) {
        row$bytes <- value
        expect_warning(valid <- .spamtpdb_file_valid(path, row), NA)
        expect_false(valid)
    }
})

test_that("downloads retry checksum failures and restore the caller's timeout", {
    path <- tempfile("spamtpdb-retry-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    source <- file.path(path, "fixture.rds")
    saveRDS(data.frame(value = 1), source)
    row <- spaMTPdbResource("chem_props", metadata = TRUE)
    row$bytes <- file.info(source)$size
    row$md5 <- unname(tools::md5sum(source))
    state <- new.env(parent = emptyenv())
    state$calls <- 0L
    state$timeouts <- numeric()
    local_mocked_bindings(
        .spamtpdb_http_get = function(url, dest, timeout_sec) {
            state$calls <- state$calls + 1L
            state$timeouts <- c(state$timeouts, timeout_sec)
            if (state$calls == 1L) {
                writeLines("corrupt", dest)
            } else {
                file.copy(source, dest, overwrite = TRUE)
            }
            dest
        }
    )
    old <- options(timeout = 2400)
    on.exit(options(old), add = TRUE)
    cache <- file.path(path, "cache")
    downloaded <- .spamtpdb_download(row, cache, timeout = 60, retries = 2)
    expect_identical(readRDS(downloaded), readRDS(source))
    expect_identical(state$calls, 2L)
    expect_equal(state$timeouts, c(2400, 2400))
    expect_equal(getOption("timeout"), 2400)
    bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
    hits <- BiocFileCache::bfcquery(bfc, "chem_props_3.0.7", field = "rname",
                                    exact = TRUE)
    expect_identical(nrow(hits), 1L)
    expect_identical(.spamtpdb_download(row, cache), downloaded)
    expect_identical(state$calls, 2L)
})

test_that("failed retries retain the error and leave cache clean", {
    cache <- tempfile("spamtpdb-failed-")
    on.exit(unlink(cache, recursive = TRUE), add = TRUE)
    state <- new.env(parent = emptyenv())
    state$calls <- 0L
    local_mocked_bindings(
        .spamtpdb_http_get = function(url, dest, timeout_sec) {
            state$calls <- state$calls + 1L
            writeLines("partial", dest)
            stop("temporary download failure")
        }
    )
    old <- options(timeout = 60)
    on.exit(options(old), add = TRUE)
    row <- spaMTPdbResource("chem_props", metadata = TRUE)
    expect_error(
        .spamtpdb_download(row, cache, timeout = 120, retries = 2),
        "after 2 attempt.*temporary download failure.*prefetchSpaMTPdb"
    )
    expect_identical(state$calls, 2L)
    expect_equal(getOption("timeout"), 60)
    expect_length(list.files(cache, pattern = "\\.rds$", recursive = TRUE), 0L)
    expect_length(
        list.files(cache, all.files = TRUE, pattern = "^\\.spamtpdb_dl_"),
        0L
    )
})

test_that("spaMTPdbBundle initializes AnnotationHub at most once and download prints size", {
    path <- tempfile("spamtpdb-bundle-hub-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    f_chem <- file.path(path, "chem_props.rds")
    f_path <- file.path(path, "pathway.rds")
    saveRDS(data.frame(ramp_id = "C1"), f_chem)
    saveRDS(data.frame(pathwayRampId = "P1"), f_path)

    manifest <- as.data.frame(spaMTPdbResources(version = "3.0.7"))
    sub_manifest <- manifest[
        manifest$resource %in% c("chem_props", "pathway"), , drop = FALSE
    ]
    sub_manifest$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    sub_manifest$rdata_path <- c("chem_props.rds", "pathway.rds")
    sub_manifest$bytes <- c(file.info(f_chem)$size, file.info(f_path)$size)
    sub_manifest$md5 <- c(
        unname(tools::md5sum(f_chem)), unname(tools::md5sum(f_path))
    )

    hub_calls <- 0L
    local_mocked_bindings(
        .spamtpdb_manifest = function() sub_manifest,
        AnnotationHub = function(...) {
            hub_calls <<- hub_calls + 1L
            stop("Hub offline")
        }
    )
    cache_dir <- file.path(path, "cache")
    empty_local <- file.path(path, "empty")
    dir.create(empty_local)
    msgs <- character()
    out <- withCallingHandlers(
        spaMTPdbBundle(
            resources = c("chem_props", "pathway"),
            version = "3.0.7",
            localDir = empty_local,
            cacheDir = cache_dir
        ),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_identical(hub_calls, 1L)
    expect_named(out, c("chem_props", "pathway"))
    expect_true(any(grepl("Downloading SpaMTPdb resource 'chem_props'", msgs)))
    expect_true(any(grepl("Downloading SpaMTPdb resource 'pathway'", msgs)))
})

test_that("Hub errors remain informative with or without the URL fallback", {
    path <- tempfile("spamtpdb-hub-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    fixture <- data.frame(value = 1)
    filename <- file.path(path, "fixture.rds")
    saveRDS(fixture, filename)
    state <- new.env(parent = emptyenv())
    state$calls <- 0L
    local_mocked_bindings(
        AnnotationHub = function(...) stop("Hub unavailable"),
        .spamtpdb_download = function(...) {
            state$calls <- state$calls + 1L
            filename
        }
    )
    empty_local <- file.path(path, "empty")
    dir.create(empty_local)
    args <- list(resource = "chem_props", localDir = empty_local,
                 cacheDir = file.path(path, "cache"))
    expect_error(do.call(spaMTPdbResource, c(args, list(fallbackUrl = FALSE))),
                 "AnnotationHub could not provide.*Hub unavailable")
    expect_identical(state$calls, 0L)
    expect_identical(do.call(spaMTPdbResource, args), fixture)
    expect_identical(state$calls, 1L)
})

test_that("a successful Hub lookup returns the resource without a fallback", {
    path <- tempfile("spamtpdb-hub-success-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    row <- spaMTPdbResource("chem_props", metadata = TRUE)
    fixture <- data.frame(value = 1)
    local_mocked_bindings(
        AnnotationHub = function(...) list(),
        query = function(...) list(fixture),
        mcols = function(...) data.frame(title = row$title),
        .spamtpdb_download = function(...) stop("unexpected URL fallback")
    )
    expect_identical(spaMTPdbResource("chem_props", localDir = path,
                                      cacheDir = path), fixture)
})
