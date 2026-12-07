test_that("resource registry exposes versioned defaults and descriptions as a DataFrame", {
    resources <- spaMTPdbResources(defaultOnly = TRUE)
    expect_s4_class(resources, "DataFrame")
    expect_null(rownames(resources))
    expect_true(all(c(
        "resource", "version", "rdata_path", "description"
    ) %in% names(resources)))
    expect_true(all(nzchar(resources$description)))
    expect_true("chem_props" %in% resources$resource)
    expect_identical(spaMTPdbVersion(), "3.0.7")

    all_res <- spaMTPdbResources(version = "3.0.7")
    expect_type(all_res$description, "character")
    expect_false(anyNA(all_res$description))
    expect_true(all(nzchar(all_res$description)))
})

test_that("local staged resources are loaded and checked", {
    path <- tempfile("spamtpdb-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    fixture <- data.frame(ramp_id = "RAMP_C_000000001", monoisotop_mass = 100)
    saveRDS(fixture, file.path(path, "chem_props.rds"))
    observed <- spaMTPdbResource("chem_props", localDir = path, offline = TRUE,
                                 verify = FALSE)
    expect_identical(observed, fixture)
})

test_that("metadata lookup returns a DataFrame without downloading data", {
    metadata <- spaMTPdbResource("pathway", metadata = TRUE)
    expect_s4_class(metadata, "DataFrame")
    expect_null(rownames(metadata))
    expect_identical(metadata$version, "3.0.7")
    expect_identical(metadata$category, "core")
})

test_that("SMILES features remain an independent structure resource", {
    metadata <- spaMTPdbResource("smiles_features", metadata = TRUE)
    expect_s4_class(metadata, "DataFrame")
    expect_identical(metadata$category, "structure")
    expect_false(metadata$default)
    expect_identical(metadata$r_data_class, "data.frame")
})

test_that("every resource records an external download location", {
    manifest <- spaMTPdbResources()
    expect_s4_class(manifest, "DataFrame")
    required <- c(
        "file_name", "location_prefix", "rdata_path", "dispatch_class",
        "bytes", "md5"
    )
    expect_true(all(required %in% names(manifest)))

    ## Bioconductor does not host these files, so no resource may point at the
    ## Hub bucket and every download URL must be absolute.
    expect_false(any(grepl("^s3://", manifest$location_prefix)))
    urls <- paste0(manifest$location_prefix, manifest$rdata_path)
    expect_true(all(grepl("^https://", urls)))

    expect_true(all(nzchar(manifest$file_name)))
    expect_false(any(duplicated(paste(manifest$version, manifest$file_name))))
    expect_true(all(manifest$bytes > 0))
    expect_true(all(grepl("^[0-9a-f]{32}$", manifest$md5)))
})

test_that("cached files are rejected when size or checksum disagree", {
    path <- tempfile("spamtpdb-", fileext = ".rds")
    on.exit(unlink(path), add = TRUE)
    saveRDS(seq_len(10L), path)

    row <- data.frame(
        bytes = file.info(path)$size,
        md5 = unname(tools::md5sum(path)),
        stringsAsFactors = FALSE
    )
    expect_true(.spamtpdb_file_valid(path, row))

    row$md5 <- strrep("0", 32L)
    expect_false(.spamtpdb_file_valid(path, row))

    row$md5 <- unname(tools::md5sum(path))
    row$bytes <- row$bytes + 1
    expect_false(.spamtpdb_file_valid(path, row))

    expect_false(.spamtpdb_file_valid(tempfile("absent-"), row))
})

test_that("offline lookups do not fall back to the network and report searched paths", {
    empty <- tempfile("spamtpdb-empty-")
    dir.create(empty)
    on.exit(unlink(empty, recursive = TRUE), add = TRUE)
    cache_target <- file.path(empty, "cache")
    expect_error(
        spaMTPdbResource("chem_props", localDir = empty, offline = TRUE,
                         cacheDir = cache_target),
        "localDir.*cacheDir.*offline = TRUE.*prefetchSpaMTPdb"
    )
    expect_false(dir.exists(cache_target))
})

test_that("unknown resources list valid names and malformed version inputs are rejected", {
    expect_error(
        spaMTPdbResource("chem_prop"),
        "Unknown SpaMTPdb resource 'chem_prop'.*Valid resources:.*chem_props.*analytehaspathway.*smiles_features"
    )
    expect_error(spaMTPdbResources(version = "0.0.0"), "unavailable")
    expect_error(
        spaMTPdbResources(version = c("3.0.7", "9")),
        "single non-empty character"
    )
    expect_error(
        spaMTPdbResource("chem_props", version = c("3.0.7", "9"), metadata = TRUE),
        "single non-empty character"
    )
    expect_error(
        spaMTPdbResources(version = NA_character_),
        "single non-empty character"
    )
    expect_error(
        spaMTPdbResources(version = ""),
        "single non-empty character"
    )
    expect_error(
        spaMTPdbResources(version = 3.07),
        "single non-empty character"
    )
})

test_that("BiocFileCache stores verified downloads and handles corruption", {
    path <- tempfile("spamtpdb-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    fixture <- data.frame(ramp_id = "demo", monoisotop_mass = 100)
    filename <- file.path(path, "chem_props.rds")
    saveRDS(fixture, filename)
    row <- spaMTPdbResource("chem_props", metadata = TRUE)
    row$bytes <- file.info(filename)$size
    row$md5 <- unname(tools::md5sum(filename))
    row$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    row$rdata_path <- basename(filename)
    cache <- file.path(path, "cache")
    cached_path <- .spamtpdb_download(row, cache, retries = 1L)
    expect_true(file.exists(file.path(cache, "BiocFileCache.sqlite")))
    bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
    hits <- BiocFileCache::bfcquery(bfc, "chem_props_3.0.7", field = "rname",
                                    exact = TRUE)
    expect_identical(nrow(hits), 1L)
    empty_local <- file.path(path, "empty")
    dir.create(empty_local)
    local_mocked_bindings(.spamtpdb_manifest = function() row)
    expect_identical(
        spaMTPdbResource("chem_props", localDir = empty_local,
                         cacheDir = cache, offline = TRUE),
        fixture
    )
    ## Corrupting the cached BiocFileCache file fails offline with a specific
    ## verification error naming cacheDir and prefetchSpaMTPdb()...
    expect_identical(hits$rtype, "local")
    saveRDS("corrupt", cached_path)
    expect_error(
        spaMTPdbResource("chem_props", localDir = empty_local,
                         cacheDir = cache, offline = TRUE),
        "Cached resource 'chem_props' failed its size or MD5 verification.*offline = TRUE.*prefetchSpaMTPdb"
    )
    ## ...and re-downloads cleanly when online without duplicating entries.
    repaired_path <- .spamtpdb_download(row, cache, retries = 1L)
    expect_identical(readRDS(repaired_path), fixture)
    hits_after <- BiocFileCache::bfcquery(bfc, "chem_props_3.0.7",
                                          field = "rname", exact = TRUE)
    expect_identical(nrow(hits_after), 1L)
})

test_that("loose files in cacheDir without BiocFileCache registration are ignored", {
    path <- tempfile("spamtpdb-legacy-cache-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    fixture <- data.frame(ramp_id = "demo", monoisotop_mass = 100)
    row <- spaMTPdbResource("chem_props", metadata = TRUE)
    cache <- file.path(path, "cache")
    dir.create(file.path(cache, row$version), recursive = TRUE)
    staged_versioned <- file.path(cache, row$version, row$file_name)
    staged_flat <- file.path(cache, row$file_name)
    saveRDS(fixture, staged_versioned)
    saveRDS(fixture, staged_flat)
    row$bytes <- file.info(staged_versioned)$size
    row$md5 <- unname(tools::md5sum(staged_versioned))
    empty_local <- file.path(path, "empty")
    dir.create(empty_local)
    local_mocked_bindings(.spamtpdb_manifest = function() row)
    expect_error(
        spaMTPdbResource("chem_props", localDir = empty_local,
                         cacheDir = cache, offline = TRUE),
        "not present.*offline = TRUE"
    )
})

test_that("all exported functions strictly validate arguments at entry without I/O", {
    no_cache <- tempfile("spamtpdb-no-io-")
    local_mocked_bindings(
        .spamtpdb_manifest = function() stop("unexpected manifest read"),
        .spamtpdb_gene_manifest = function() stop("unexpected gene manifest read"),
        AnnotationHub = function(...) stop("unexpected Hub access"),
        .spamtpdb_download = function(...) stop("unexpected network download")
    )

    ## Explicit break-test inputs from round-2 review
    expect_error(
        spaMTPdbResource("chem_props", offline = c(TRUE, FALSE)),
        "offline must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbResource("chem_props", metadata = "TRUE"),
        "metadata must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbResources(defaultOnly = "yes"),
        "defaultOnly must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbResource("chem_props", cacheDir = 123),
        "cacheDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbResource("chem_props", localDir = c("a", "b")),
        "localDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbResource("chem_props", fallbackUrl = NA),
        "fallbackUrl must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbResource(resource = 1),
        "resource must be one non-empty character string"
    )

    ## Additional entry checks across all 5 exports
    expect_error(
        spaMTPdbResources(defaultOnly = c(TRUE, FALSE)),
        "defaultOnly must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbResources(category = 123),
        "category must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbResources(category = character()),
        "category must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbResources(category = c("core", "")),
        "category must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbResources(category = c("core", NA_character_)),
        "category must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbResource("chem_props", hub = list()),
        "hub must be NULL or an AnnotationHub 'Hub' object"
    )
    expect_error(
        spaMTPdbResource("chem_props", localDir = "   "),
        "localDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbResource("chem_props", cacheDir = ""),
        "cacheDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbBundle(resources = 123),
        "resources must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbBundle(resources = character()),
        "resources must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbBundle(resources = c("chem_props", "")),
        "resources must be NULL or a character vector"
    )
    expect_error(
        spaMTPdbBundle("chem_props", offline = c(TRUE, FALSE)),
        "offline must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbBundle("chem_props", metadata = "TRUE"),
        "metadata must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbBundle("chem_props", cacheDir = 123),
        "cacheDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbGeneReference(offline = c(TRUE, FALSE)),
        "offline must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbGeneReference(metadata = "TRUE"),
        "metadata must be TRUE or FALSE"
    )
    expect_error(
        spaMTPdbGeneReference(cacheDir = 123),
        "cacheDir must be NULL or one non-empty character string"
    )
    expect_error(
        spaMTPdbGeneReference(localDir = c("a", "b")),
        "localDir must be NULL or one non-empty character string"
    )
    expect_error(
        prefetchSpaMTPdb(includeSmiles = "yes"),
        "includeSmiles must be TRUE or FALSE"
    )
    expect_error(
        prefetchSpaMTPdb(includeGeneReference = NA),
        "includeGeneReference must be TRUE or FALSE"
    )
    expect_error(
        prefetchSpaMTPdb(geneReferenceVersion = ""),
        "geneReferenceVersion must be a single non-empty character"
    )
    expect_error(
        prefetchSpaMTPdb(cacheDir = 123),
        "cacheDir must be NULL or one non-empty character string"
    )
    expect_error(
        prefetchSpaMTPdb(resources = character()),
        "resources must be NULL or a character vector"
    )
    expect_error(spaMTPdbVersion("3.0.7"), "unused argument")
    expect_false(dir.exists(no_cache))
})

test_that("local files cannot silently impersonate official resource snapshots", {
    path <- tempfile("spamtpdb-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    fixture <- data.frame(ramp_id = "demo")
    saveRDS(fixture, file.path(path, "chem_props.rds"))
    expect_error(
        spaMTPdbResource("chem_props", localDir = path, offline = TRUE),
        "MD5"
    )
    expect_identical(
        spaMTPdbResource("chem_props", localDir = path, offline = TRUE,
                         verify = FALSE),
        fixture
    )
    saveRDS(42, file.path(path, "chem_props.rds"))
    expect_error(
        spaMTPdbResource("chem_props", localDir = path, offline = TRUE,
                         verify = FALSE),
        "expected data.frame"
    )
    expect_error(spaMTPdbResource(character()), "one non-empty character string")
    expect_error(spaMTPdbResource("chem_props", verify = NA), "TRUE or FALSE")
})

test_that("bundle defaults are resolved from the requested version", {
    registry <- spaMTPdbResources()[1:2, ]
    registry$version <- c("3.0.7", "3.0.8")
    local_mocked_bindings(.spamtpdb_manifest = function() registry)
    result <- spaMTPdbBundle(version = "3.0.7", metadata = TRUE)
    expect_named(result, registry$resource[1])
    expect_s4_class(result[[1]], "DataFrame")
    expect_identical(result[[1]]$version, "3.0.7")
})

test_that("all exported functions and arguments follow camelCase", {
    exports <- getNamespaceExports("SpaMTPdb")
    expect_true(all(grepl("^[a-z][A-Za-z0-9]*$", exports)))
    ns <- asNamespace("SpaMTPdb")
    for (fn_name in exports) {
        arg_names <- setdiff(names(formals(get(fn_name, envir = ns))), "...")
        if (length(arg_names)) {
            expect_true(all(grepl("^[a-z][A-Za-z0-9]*$", arg_names)),
                        info = paste("Non-camelCase arg in", fn_name))
        }
    }
})

test_that("extdata keeps metadata.csv as the sole CSV for AnnotationHub ingestion", {
    extdata <- system.file("extdata", package = "SpaMTPdb")
    csv_files <- list.files(extdata, pattern = "\\.csv$", ignore.case = TRUE)
    expect_identical(csv_files, "metadata.csv")

    provenance <- system.file(
        "manifest", "pathway_interactions_provenance.csv",
        package = "SpaMTPdb"
    )
    audit <- system.file(
        "manifest", "pathway_interactions_audit.csv",
        package = "SpaMTPdb"
    )
    expect_true(nzchar(provenance) && file.exists(provenance))
    expect_true(nzchar(audit) && file.exists(audit))

    pkg_root <- normalizePath(file.path(testthat::test_path(), "..", ".."),
                              mustWork = FALSE)
    if (file.exists(file.path(pkg_root, "DESCRIPTION")) &&
        requireNamespace("AnnotationHubData", quietly = TRUE)) {
        meta <- AnnotationHubData::makeAnnotationHubMetadata(pkg_root)
        expect_true(length(meta) > 0L)
    }
})

test_that("spaMTPdbBundle rejects unused arguments even for empty resource vectors", {
    expect_error(
        spaMTPdbBundle(character(), unknownArg = TRUE),
        "unknownArg"
    )
    expect_error(
        spaMTPdbBundle(character(), "latest", "unnamed"),
        "Unused or unnamed"
    )
})

test_that("unknown categories, non-existent localDir, and malformed options are rejected", {
    expect_error(
        spaMTPdbResources(category = "nonexistent"),
        "Unknown SpaMTPdb category.*nonexistent.*Valid categories"
    )
    expect_error(
        spaMTPdbResources(category = c("core", "bogus")),
        "Unknown SpaMTPdb category.*bogus"
    )
    missing_dir <- tempfile("spamtpdb-missing-dir-")
    expect_false(dir.exists(missing_dir))
    expect_error(
        spaMTPdbResource("chem_props", localDir = missing_dir, offline = TRUE),
        "localDir does not exist"
    )
    expect_error(
        spaMTPdbGeneReference(localDir = missing_dir, offline = TRUE),
        "localDir does not exist"
    )

    old_opts <- options(
        SpaMTPdb.cache_dir = 123,
        SpaMTPdb.resource_dir = NULL,
        SpaMTPdb.gene_reference_dir = NULL
    )
    on.exit(options(old_opts), add = TRUE)
    expect_error(
        spaMTPdbResource("chem_props", metadata = TRUE),
        "Option 'SpaMTPdb.cache_dir'"
    )
    options(SpaMTPdb.cache_dir = NA_character_, SpaMTPdb.resource_dir = NULL)
    expect_error(
        spaMTPdbGeneReference(metadata = TRUE),
        "Option 'SpaMTPdb.cache_dir'"
    )
    options(SpaMTPdb.cache_dir = "   ", SpaMTPdb.resource_dir = NULL)
    expect_error(
        spaMTPdbResource("chem_props", metadata = TRUE),
        "Option 'SpaMTPdb.cache_dir'"
    )
    ## Empty string "" in options is treated as unset (consistent with env vars)
    options(
        SpaMTPdb.cache_dir = "",
        SpaMTPdb.resource_dir = "",
        SpaMTPdb.gene_reference_dir = ""
    )
    expect_no_error(spaMTPdbResource("chem_props", metadata = TRUE))
    expect_no_error(spaMTPdbGeneReference(metadata = TRUE))

    options(SpaMTPdb.cache_dir = NULL, SpaMTPdb.resource_dir = c("a", "b"))
    expect_error(
        spaMTPdbResource("chem_props", metadata = TRUE),
        "Option 'SpaMTPdb.resource_dir'"
    )
    options(SpaMTPdb.resource_dir = missing_dir)
    expect_error(
        spaMTPdbResource("chem_props", offline = TRUE),
        "SpaMTPdb\\.resource_dir.*does not exist"
    )
    options(
        SpaMTPdb.resource_dir = NULL,
        SpaMTPdb.gene_reference_dir = missing_dir
    )
    expect_error(
        spaMTPdbGeneReference(offline = TRUE),
        "SpaMTPdb\\.gene_reference_dir.*does not exist"
    )
    options(SpaMTPdb.gene_reference_dir = NULL)

    old_res_env <- Sys.getenv("SPAMTPDB_RESOURCE_DIR", unset = NA_character_)
    old_gene_env <- Sys.getenv(
        "SPAMTPDB_GENE_REFERENCE_DIR", unset = NA_character_
    )
    on.exit({
        if (is.na(old_res_env)) {
            Sys.unsetenv("SPAMTPDB_RESOURCE_DIR")
        } else {
            Sys.setenv(SPAMTPDB_RESOURCE_DIR = old_res_env)
        }
        if (is.na(old_gene_env)) {
            Sys.unsetenv("SPAMTPDB_GENE_REFERENCE_DIR")
        } else {
            Sys.setenv(SPAMTPDB_GENE_REFERENCE_DIR = old_gene_env)
        }
    }, add = TRUE)
    Sys.setenv(SPAMTPDB_RESOURCE_DIR = missing_dir)
    expect_error(
        spaMTPdbResource("chem_props", offline = TRUE),
        "SPAMTPDB_RESOURCE_DIR.*does not exist"
    )
    Sys.unsetenv("SPAMTPDB_RESOURCE_DIR")
    Sys.setenv(SPAMTPDB_GENE_REFERENCE_DIR = missing_dir)
    expect_error(
        spaMTPdbGeneReference(offline = TRUE),
        "SPAMTPDB_GENE_REFERENCE_DIR.*does not exist"
    )
})

test_that("unwritable caches give actionable errors without poisoning BiocFileCache and set 0664 permissions", {
    skip_on_os("windows")
    skip_if(
        identical(Sys.info()[["effective_user"]], "root"),
        "root bypasses POSIX write checks"
    )
    root <- tempfile("spamtpdb-perms-")
    dir.create(root)
    on.exit({
        all_paths <- list.files(
            root, all.files = TRUE, full.names = TRUE, recursive = TRUE,
            include.dirs = TRUE
        )
        if (length(all_paths)) Sys.chmod(rev(all_paths), "0755")
        Sys.chmod(root, "0755")
        unlink(root, recursive = TRUE)
    }, add = TRUE)

    fixture <- data.frame(ramp_id = "RAMP_C_1", monoisotop_mass = 100.1)
    src <- file.path(root, "chem_props.rds")
    saveRDS(fixture, src)
    row <- as.data.frame(spaMTPdbResource("chem_props", metadata = TRUE))
    row$bytes <- file.info(src)$size
    row$md5 <- unname(tools::md5sum(src))
    row$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(root, winslash = "/")), "/"
    )
    row$rdata_path <- "chem_props.rds"

    ## 1. Empty read-only cacheDir raises an actionable error naming the path.
    ro_empty <- file.path(root, "ro_empty")
    dir.create(ro_empty)
    Sys.chmod(ro_empty, "0555")
    expect_error(
        .spamtpdb_download(row, cacheDir = ro_empty, retries = 1L),
        "not writable.*ro_empty.*SpaMTPdb\\.cache_dir.*SPAMTPDB_CACHE_DIR"
    )

    ## 2. Populated read-only cacheDir (0555 dir + 0444 SQLite/.LOCK) still
    ## serves offline cached hits AND fails cleanly on uncached writes without
    ## poisoning subsequent writable downloads in the same R session!
    ro_pop <- file.path(root, "ro_pop")
    cached_file <- .spamtpdb_download(row, cacheDir = ro_pop, retries = 1L)
    lock_files <- list.files(
        ro_pop, all.files = TRUE, pattern = "\\.lock$|\\.LOCK$",
        full.names = TRUE
    )
    expect_gt(length(lock_files), 0L)
    modes <- file.info(c(lock_files, cached_file))$mode
    expect_true(all((modes & as.octmode("0660")) == as.octmode("0660")))

    pop_files <- list.files(
        ro_pop, all.files = TRUE, full.names = TRUE, no.. = TRUE
    )
    Sys.chmod(pop_files, "0444")
    Sys.chmod(ro_pop, "0555")

    empty_local <- file.path(root, "empty_local")
    dir.create(empty_local)
    local_mocked_bindings(.spamtpdb_manifest = function() row)
    expect_identical(
        spaMTPdbResource(
            "chem_props", localDir = empty_local,
            cacheDir = ro_pop, offline = TRUE
        ),
        fixture
    )

    row_other <- row
    row_other$resource <- "pathway"
    row_other$file_name <- "pathway.rds"
    expect_error(
        .spamtpdb_download(row_other, cacheDir = ro_pop, retries = 1L),
        "not writable.*ro_pop.*SPAMTPDB_CACHE_DIR"
    )

    ## Subsequent download in the SAME R session into a writable cache succeeds!
    rw_after <- file.path(root, "rw_after")
    re_dl <- .spamtpdb_download(row, cacheDir = rw_after, retries = 1L)
    expect_identical(readRDS(re_dl), fixture)
})

test_that("prefetchSpaMTPdb caches defaults, smiles_features, and HGNC for offline use", {
    path <- tempfile("spamtpdb-prefetch-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)

    chem_file <- file.path(path, "chem_props.rds")
    smiles_file <- file.path(path, "smiles_features.rds")
    gene_file <- file.path(path, "hgnc.tsv")
    saveRDS(data.frame(ramp_id = "C1"), chem_file)
    saveRDS(data.frame(smiles = "CCO"), smiles_file)
    gene_df <- data.frame(
        hgnc_id = "HGNC:1", symbol = "A1BG", status = "Approved",
        prev_symbol = "", alias_symbol = "", entrez_id = "1",
        ensembl_gene_id = "ENSG00000121410", uniprot_ids = "P04217"
    )
    utils::write.table(
        gene_df, gene_file, sep = "\t", row.names = FALSE, quote = TRUE
    )

    manifest <- as.data.frame(spaMTPdbResources(version = "3.0.7"))
    sub_m <- manifest[
        manifest$resource %in% c("chem_props", "smiles_features"), ,
        drop = FALSE
    ]
    sub_m$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    sub_m$rdata_path <- c("chem_props.rds", "smiles_features.rds")
    sub_m$bytes <- c(file.info(chem_file)$size, file.info(smiles_file)$size)
    sub_m$md5 <- c(
        unname(tools::md5sum(chem_file)), unname(tools::md5sum(smiles_file))
    )

    gene_m <- as.data.frame(spaMTPdbGeneReference(metadata = TRUE))
    gene_m$file_name <- "hgnc.tsv"
    gene_m$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    gene_m$rdata_path <- "hgnc.tsv"
    gene_m$bytes <- file.info(gene_file)$size
    gene_m$md5 <- unname(tools::md5sum(gene_file))

    local_mocked_bindings(
        .spamtpdb_manifest = function() sub_m,
        .spamtpdb_gene_manifest = function() gene_m
    )
    expect_error(
        prefetchSpaMTPdb(resources = "chem_prop", cacheDir = file.path(path, "c0")),
        "Unknown SpaMTPdb resource.*chem_prop.*Valid resources:.*chem_props"
    )
    cache_dir <- file.path(path, "hpc_cache")
    vis <- withVisible(prefetchSpaMTPdb(
        version = "3.0.7",
        includeSmiles = TRUE,
        includeGeneReference = TRUE,
        geneReferenceVersion = "2026.7.7",
        cacheDir = cache_dir
    ))
    expect_false(vis$visible)
    expect_s4_class(vis$value, "DataFrame")
    expect_identical(
        vis$value$resource,
        c("chem_props", "smiles_features", "hgnc_gene_reference")
    )
    expect_true(all(file.exists(vis$value$path)))

    empty_local <- file.path(path, "empty_local")
    dir.create(empty_local)
    expect_identical(
        spaMTPdbResource(
            "smiles_features", version = "3.0.7",
            localDir = empty_local, cacheDir = cache_dir, offline = TRUE
        ),
        data.frame(smiles = "CCO")
    )
    genes_offline <- spaMTPdbGeneReference(
        version = "2026.7.7", localDir = empty_local,
        cacheDir = cache_dir, offline = TRUE
    )
    expect_identical(genes_offline$symbol, "A1BG")
})

test_that("real throttled HTTP server download deduplicates waiters without blocking offline reads or sending HEAD", {
    path <- tempfile("spamtpdb-http-concurrent-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)

    fixture_a <- data.frame(
        ramp_id = c("RAMP_C_1", "RAMP_C_2"),
        monoisotop_mass = c(100.1, 200.2),
        stringsAsFactors = FALSE
    )
    fixture_b <- data.frame(
        pathwayRampId = "RAMP_P_0001",
        pathwayName = "Glycolysis",
        stringsAsFactors = FALSE
    )
    file_a <- file.path(path, "chem_props.rds")
    file_b <- file.path(path, "pathway.rds")
    saveRDS(fixture_a, file_a)
    saveRDS(fixture_b, file_b)

    port_file <- file.path(path, "server.port")
    stop_file <- file.path(path, "server.stop")
    started_file <- file.path(path, "download.started")
    req_log <- file.path(path, "requests.log")
    server_script <- file.path(path, "http_server.R")

    writeLines(c(
        "args <- commandArgs(trailingOnly = TRUE)",
        "payload_path <- args[[1L]]",
        "port_file <- args[[2L]]",
        "stop_file <- args[[3L]]",
        "started_file <- args[[4L]]",
        "req_log <- args[[5L]]",
        "payload <- readBin(payload_path, 'raw', file.info(payload_path)$size)",
        "srv <- NULL",
        "for (p in sample(20000:48000, 60L)) {",
        "    s <- tryCatch(serverSocket(p), error = function(e) NULL)",
        "    if (!is.null(s)) { srv <- s; writeLines(as.character(p), port_file); break }",
        "}",
        "if (is.null(srv)) stop('Could not bind serverSocket')",
        "on.exit(close(srv), add = TRUE)",
        "while (!file.exists(stop_file)) {",
        "    ready <- socketSelect(list(srv), FALSE, timeout = 0.25)",
        "    if (!ready || file.exists(stop_file)) next",
        "    con <- tryCatch(socketAccept(srv, blocking = TRUE, open = 'r+b'), error = function(e) NULL)",
        "    if (is.null(con)) next",
        "    req_line <- tryCatch(readLines(con, n = 1L), error = function(e) character())",
        "    repeat {",
        "        hdr <- tryCatch(readLines(con, n = 1L), error = function(e) '')",
        "        if (!length(hdr) || !nzchar(gsub('\\r$', '', hdr))) break",
        "    }",
        "    if (length(req_line) && nzchar(req_line)) {",
        "        method <- strsplit(req_line, ' ', fixed = TRUE)[[1L]][[1L]]",
        "        cat(method, '\\n', sep = '', file = req_log, append = TRUE)",
        "        if (identical(method, 'HEAD')) {",
        "            resp <- paste0('HTTP/1.1 500 Internal Server Error\\r\\n',",
        "                           'Content-Length: 0\\r\\nConnection: close\\r\\n\\r\\n')",
        "            tryCatch(writeBin(charToRaw(resp), con), error = function(e) NULL)",
        "        } else {",
        "            writeLines('1', started_file)",
        "            Sys.sleep(3.5)",
        "            hdr_ok <- paste0('HTTP/1.1 200 OK\\r\\n',",
        "                             'Content-Type: application/octet-stream\\r\\n',",
        "                             'Content-Length: ', length(payload), '\\r\\n',",
        "                             'Connection: close\\r\\n\\r\\n')",
        "            tryCatch({",
        "                writeBin(charToRaw(hdr_ok), con)",
        "                writeBin(payload, con)",
        "                flush(con)",
        "            }, error = function(e) NULL)",
        "        }",
        "    }",
        "    tryCatch(close(con), error = function(e) NULL)",
        "}"
    ), server_script)

    system2(
        file.path(R.home("bin"), "Rscript"),
        c(
            shQuote(server_script), shQuote(file_a), shQuote(port_file),
            shQuote(stop_file), shQuote(started_file), shQuote(req_log)
        ),
        wait = FALSE, stdout = FALSE, stderr = FALSE
    )
    on.exit({
        file.create(stop_file)
        if (file.exists(port_file)) {
            p_wake <- as.integer(readLines(port_file, n = 1L, warn = FALSE))
            if (length(p_wake) == 1L && !is.na(p_wake)) {
                s_wake <- tryCatch(
                    socketConnection(
                        "127.0.0.1", port = p_wake, open = "r+b",
                        blocking = FALSE, timeout = 1
                    ),
                    error = function(e) NULL
                )
                if (!is.null(s_wake)) close(s_wake)
            }
        }
        Sys.sleep(0.2)
    }, add = TRUE, after = FALSE)

    t_port <- proc.time()[["elapsed"]]
    while (!file.exists(port_file) && (proc.time()[["elapsed"]] - t_port) < 15) {
        Sys.sleep(0.05)
    }
    expect_true(file.exists(port_file))
    if (!file.exists(port_file)) {
        fail("Background HTTP test server did not create server.port")
        return(invisible(NULL))
    }
    port <- as.integer(readLines(port_file, n = 1L, warn = FALSE))

    manifest <- as.data.frame(spaMTPdbResources(version = "3.0.7"))
    sub_m <- manifest[
        manifest$resource %in% c("chem_props", "pathway"), , drop = FALSE
    ]
    row_a_idx <- which(sub_m$resource == "chem_props")
    row_b_idx <- which(sub_m$resource == "pathway")
    sub_m$location_prefix[[row_a_idx]] <- paste0(
        "http://127.0.0.1:", port, "/"
    )
    sub_m$rdata_path[[row_a_idx]] <- "chem_props.rds"
    sub_m$bytes[[row_a_idx]] <- file.info(file_a)$size
    sub_m$md5[[row_a_idx]] <- unname(tools::md5sum(file_a))

    sub_m$location_prefix[[row_b_idx]] <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    sub_m$rdata_path[[row_b_idx]] <- "pathway.rds"
    sub_m$bytes[[row_b_idx]] <- file.info(file_b)$size
    sub_m$md5[[row_b_idx]] <- unname(tools::md5sum(file_b))

    shared_cache <- file.path(path, "shared_cache")
    empty_local <- file.path(path, "empty_local")
    dir.create(empty_local)

    ## Pre-populate resource B ("pathway") in shared_cache so Worker 3 can read
    ## it offline while Worker 1 is mid-download of resource A ("chem_props").
    .spamtpdb_download(
        sub_m[row_b_idx, , drop = FALSE], cacheDir = shared_cache, retries = 1L
    )

    lib_paths <- .libPaths()
    cl <- parallel::makePSOCKcluster(3L)
    on.exit(parallel::stopCluster(cl), add = TRUE, after = FALSE)
    parallel::clusterCall(cl, function(lp) {
        Sys.setenv(no_proxy = "127.0.0.1,localhost",
                   NO_PROXY = "127.0.0.1,localhost")
        .libPaths(lp)
        library(SpaMTPdb)
        TRUE
    }, lib_paths)

    results <- parallel::parLapply(
        cl, 1:3,
        function(worker_id, sub_m, cache_dir, local_dir, started_file) {
            warns <- character()
            msgs <- character()
            testthat::with_mocked_bindings(
                .spamtpdb_manifest = function() sub_m,
                AnnotationHub = function(...) stop("Hub not ingested"),
                .package = "SpaMTPdb",
                code = {
                    if (worker_id > 1L) {
                        t_w <- proc.time()[["elapsed"]]
                        while (!file.exists(started_file) &&
                            (proc.time()[["elapsed"]] - t_w) < 10) {
                            Sys.sleep(0.03)
                        }
                    }
                    t0 <- proc.time()[["elapsed"]]
                    val <- withCallingHandlers(
                        if (worker_id <= 2L) {
                            spaMTPdbResource(
                                "chem_props", version = "3.0.7",
                                localDir = local_dir, cacheDir = cache_dir,
                                timeout = 15, retries = 1L
                            )
                        } else {
                            spaMTPdbResource(
                                "pathway", version = "3.0.7",
                                localDir = local_dir, cacheDir = cache_dir,
                                offline = TRUE
                            )
                        },
                        warning = function(w) {
                            warns <<- c(warns, conditionMessage(w))
                            invokeRestart("muffleWarning")
                        },
                        message = function(m) {
                            msgs <<- c(msgs, conditionMessage(m))
                            invokeRestart("muffleMessage")
                        }
                    )
                    elapsed <- proc.time()[["elapsed"]] - t0
                    list(
                        value = val,
                        elapsed = elapsed,
                        warnings = warns,
                        messages = msgs
                    )
                }
            )
        },
        sub_m = sub_m, cache_dir = shared_cache,
        local_dir = empty_local, started_file = started_file
    )

    ## Worker 1 & Worker 2 both get verified resource A with zero HEAD warnings
    expect_identical(results[[1L]]$value, fixture_a)
    expect_identical(results[[2L]]$value, fixture_a)
    expect_length(results[[1L]]$warnings, 0L)
    expect_length(results[[2L]]$warnings, 0L)
    expect_true(any(grepl(
        "Waiting for another process.*chem_props", results[[2L]]$messages
    )))

    ## Worker 3 (offline read of cached resource B during A's 3.5 s download)
    ## finishes without blocking on resource A's in-flight HTTP transfer!
    expect_identical(results[[3L]]$value, fixture_b)
    expect_length(results[[3L]]$warnings, 0L)
    expect_lt(results[[3L]]$elapsed, results[[1L]]$elapsed - 0.5)

    ## Real HTTP server received exactly 1 GET and 0 HEAD requests!
    methods <- readLines(req_log, warn = FALSE)
    expect_identical(methods, "GET")

    bfc <- BiocFileCache::BiocFileCache(shared_cache, ask = FALSE)
    hits_a <- BiocFileCache::bfcquery(
        bfc, "chem_props_3.0.7", field = "rname", exact = TRUE
    )
    hits_b <- BiocFileCache::bfcquery(
        bfc, "pathway_3.0.7", field = "rname", exact = TRUE
    )
    expect_identical(nrow(hits_a), 1L)
    expect_identical(nrow(hits_b), 1L)
    expect_length(
        list.files(shared_cache, all.files = TRUE, pattern = "^\\.spamtpdb_dl_"),
        0L
    )
})
