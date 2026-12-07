geneReferenceFixture <- function(path) {
    dir.create(path)
    value <- data.frame(
        hgnc_id = "HGNC:1", symbol = "SYNTHETIC", status = "Approved",
        prev_symbol = "OLD", alias_symbol = "ALIAS", entrez_id = "1",
        ensembl_gene_id = "ENSG0001", uniprot_ids = "U1"
    )
    filename <- file.path(path, "reference.tsv")
    utils::write.table(value, filename, sep = "\t", row.names = FALSE,
                       quote = TRUE)
    row <- spaMTPdbGeneReference(metadata = TRUE)
    row$file_name <- "reference.tsv"
    row$bytes <- file.info(filename)$size
    row$md5 <- unname(tools::md5sum(filename))
    list(value = value, file = filename, row = row)
}

test_that("HGNC versions are independent of the unchanged RaMP registry", {
    row <- spaMTPdbGeneReference(metadata = TRUE)
    expect_s4_class(row, "DataFrame")
    expect_null(rownames(row))
    expect_identical(row$version, "2026.7.7")
    expect_identical(row$organism, "Homo sapiens")
    expect_true(grepl("quarterly/tsv/", row$location_prefix))
    expect_true(grepl("2026-07-07", row$rdata_path))
    expect_true(grepl("^[0-9a-f]{32}$", row$md5))
    expect_identical(spaMTPdbVersion(), "3.0.7")
    expect_error(
        spaMTPdbGeneReference(version = "3.0.7", metadata = TRUE),
        "unavailable"
    )
    expect_error(
        spaMTPdbGeneReference(version = c("2026.7.7", "9"), metadata = TRUE),
        "single non-empty character"
    )
})

test_that("gene references return a DataFrame with metadata() provenance", {
    path <- tempfile("gene-reference-")
    f <- geneReferenceFixture(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    local_mocked_bindings(.spamtpdb_gene_manifest = function() f$row)
    out <- spaMTPdbGeneReference(localDir = path, offline = TRUE)
    expect_s4_class(out, "DataFrame")
    expect_equal(out$symbol, "SYNTHETIC")
    expect_type(out$entrez_id, "character")
    expect_null(attr(out, "spamtp_gene_reference", exact = TRUE))
    prov <- S4Vectors::metadata(out)$spamtp_gene_reference
    expect_identical(prov$md5, f$row$md5)
    expect_identical(prov$provider, "SpaMTPdb")
    expect_identical(prov$version, "2026.7.7")
    writeLines("changed", f$file)
    expect_error(spaMTPdbGeneReference(localDir = path, offline = TRUE), "MD5")
})

test_that("gene references use BiocFileCache offline without live queries", {
    path <- tempfile("gene-reference-")
    f <- geneReferenceFixture(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    f$row$location_prefix <- paste0(
        "file:///", sub("^/+", "", normalizePath(path, winslash = "/")), "/"
    )
    f$row$rdata_path <- basename(f$file)
    local_mocked_bindings(.spamtpdb_gene_manifest = function() f$row)
    cache <- file.path(path, "cache")
    cached_path <- .spamtpdb_download(f$row, cache, retries = 1L)
    expect_true(file.exists(file.path(cache, "BiocFileCache.sqlite")))
    absent_local <- file.path(path, "absent")
    dir.create(absent_local)
    loaded <- spaMTPdbGeneReference(
        localDir = absent_local,
        cacheDir = cache, offline = TRUE
    )
    expect_s4_class(loaded, "DataFrame")
    expect_equal(loaded$symbol, "SYNTHETIC")
    writeLines("corrupt", cached_path)
    expect_error(
        spaMTPdbGeneReference(localDir = absent_local,
                              cacheDir = cache,
                              offline = TRUE),
        "Cached resource 'hgnc_gene_reference' failed its size or MD5 verification.*offline = TRUE"
    )
    expect_error(
        spaMTPdbGeneReference(localDir = absent_local,
                              cacheDir = file.path(path, "empty"),
                              offline = TRUE),
        "absent.*offline = TRUE"
    )
})
