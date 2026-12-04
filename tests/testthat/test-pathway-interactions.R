interaction_utils <- function() {
    path <- system.file("scripts", "pathway_interaction_utils.R",
                        package = "SpaMTPdb")
    skip_if_not(file.exists(path),
                "Maintainer source utilities are not installed")
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

test_that("conversion preserves every interaction and direction, independent of factor levels", {
    util <- interaction_utils()
    edge <- data.frame(
        src_type = "ENTREZID", src = c("1", "1", "2"),
        dest_type = "ENTREZID", dest = c("2", "3", "3"),
        direction = factor(c("directed", "undirected", "directed"),
            levels = c("undirected", "directed")
        ),
        type = factor(
            c("Process(inhibition)", "Process(activation)",
              "Process(phosphorylation)"),
            levels = c("Process(phosphorylation)", "Process(inhibition)",
                       "Process(activation)")
        )
    )
    identifiers <- list2env(list(
        "entrez:1" = "RAMP_G_1", "entrez:2" = "RAMP_G_2",
        "entrez:3" = "RAMP_G_3"
    ), parent = emptyenv())
    result <- util$.pi_convert_edges(edge, identifiers)
    expect_identical(result$reaction_type, c(4L, 6L, 5L))
    expect_identical(result$directed, c(1L, 2L, 1L))
    expect_identical(result$source_reaction_type, as.character(edge$type))
    expect_identical(result$src, c("RAMP_G_1", "RAMP_G_1", "RAMP_G_2"))
    expect_identical(result$dest, c("RAMP_G_2", "RAMP_G_3", "RAMP_G_3"))
    empty <- util$.pi_convert_edges(edge[FALSE, ], identifiers)
    expect_true(all(is.na(empty)))
})

test_that("database-specific labels share style codes without confusing activation and inhibition", {
    util <- interaction_utils()
    expect_identical(util$.pi_reaction_codes(c(
        "Binding", "Control(In: ACTIVATION of BiochemicalReaction)",
        "Control(Out: INHIBITION of BiochemicalReaction)",
        "Process(BiochemicalReaction)",
        "Control(indirect)"
    )), c(2L, 6L, 4L, 16L, 1L))
    expect_error(util$.pi_reaction_codes("new unrecognised interaction"),
                 "Unmapped source")
    expect_error(util$.pi_direction_codes("new direction"), "Unknown source")
})

test_that("corrections restore collapsed parallel interactions and warn on fingerprint mismatch", {
    value <- list(list(id = "hsa:04110", protEdges = data.frame(
        src = "RAMP_G_1", dest = "RAMP_G_2", directed = 1L, reaction_type = 4L
    )))
    patch <- list(
        input_sha256 = SpaMTPdb:::.spamtpdb_graph_fingerprint(value),
        provenance = list(repair = "fixture"),
        pathways = list(list(protEdges = list(
            rows = c(1L, 1L), directed = c(1L, 2L), reaction_type = c(4L, 6L),
            source_reaction_type = c("Process(inhibition)",
                                     "Process(activation)")
        )))
    )
    attr(value, "spamtp_database") <- list(version = "3.0.7")
    result <- SpaMTPdb:::.spamtpdb_apply_interaction_patch(
        value, patch, resource = "ramp_kegg"
    )
    expect_identical(result[[1]]$protEdges$reaction_type, c(4L, 6L))
    expect_identical(result[[1]]$protEdges$src, rep("RAMP_G_1", 2))
    expect_identical(attr(result, "spamtp_database"),
                     attr(value, "spamtp_database"))
    ## Already-repaired objects return silently without re-applying.
    expect_warning(
        again <- SpaMTPdb:::.spamtpdb_apply_interaction_patch(
            result, patch, resource = "ramp_kegg"
        ),
        NA
    )
    expect_identical(again, result)

    ## Fingerprint mismatch emits a clear warning and returns unpatched.
    modified <- value
    modified[[1]]$protEdges$dest <- "CUSTOM"
    expect_warning(
        unpatched <- SpaMTPdb:::.spamtpdb_apply_interaction_patch(
            modified, patch, resource = "ramp_kegg"
        ),
        "fingerprint mismatch.*ramp_kegg.*unpatched"
    )
    expect_identical(unpatched, modified)
    expect_null(attr(unpatched, "spamtp_interaction_repair", exact = TRUE))

    ## End-to-end repair wrapper also warns on mismatched topology resources.
    expect_warning(
        unpatched2 <- SpaMTPdb:::.spamtpdb_repair_pathway_interactions(
            modified, "ramp_kegg"
        ),
        "fingerprint mismatch.*ramp_kegg.*unpatched"
    )
    expect_identical(unpatched2, modified)
})

test_that("the Cell Cycle correction recovers every archived source label offline", {
    fixture <- readRDS(
        testthat::test_path("fixtures", "cell_cycle_interactions.rds")
    )
    patch <- readRDS(
        system.file("extdata", "ramp_kegg_interactions_v1.rds",
                    package = "SpaMTPdb")
    )
    # Exercise the real correction on a small, unmodified excerpt.
    value <- list(fixture$legacy_topology)
    patch$input_sha256 <- SpaMTPdb:::.spamtpdb_graph_fingerprint(value)
    patch$pathways <- patch$pathways[fixture$pathway_index]
    fixed <- SpaMTPdb:::.spamtpdb_apply_interaction_patch(value, patch)[[1L]]
    expect_true(all(fixture$legacy_topology$protEdges$reaction_type == 4L))
    expect_identical(fixed$protEdges$source_reaction_type,
                     fixture$source_reaction_type)
    expect_identical(
        fixed$protEdges$directed,
        match(fixture$source_direction, c("directed", "undirected"))
    )
    expect_length(unique(fixed$protEdges$reaction_type), 11L)
    expect_equal(sum(fixed$protEdges$reaction_type == 4L), 286L)
    expect_equal(sum(fixed$protEdges$reaction_type == 6L), 113L)
})

test_that("interaction repair is keyed to version 3.0.7 and skips SHA-256 when MD5-verified", {
    value <- list(list(id = "hsa:04110", protEdges = data.frame(
        src = "RAMP_G_1", dest = "RAMP_G_2", directed = 1L, reaction_type = 4L
    )))
    patch_dir <- tempfile("spamtpdb-patch-")
    dir.create(patch_dir)
    on.exit(unlink(patch_dir, recursive = TRUE), add = TRUE)
    patch <- list(
        input_sha256 = SpaMTPdb:::.spamtpdb_graph_fingerprint(value),
        provenance = list(repair = "v1-fixture"),
        pathways = list(list(protEdges = list(
            rows = c(1L, 1L), directed = c(1L, 2L), reaction_type = c(4L, 6L),
            source_reaction_type = c("Process(inhibition)",
                                     "Process(activation)")
        )))
    )
    saveRDS(patch, file.path(patch_dir, "ramp_kegg_interactions_v1.rds"))

    ## Future versions (> 3.0.7) skip the 3.0.7 patch and skip hashing.
    local_mocked_bindings(
        .spamtpdb_graph_fingerprint = function(...) {
            stop("unexpected SHA-256 fingerprint calculation")
        }
    )
    untouched <- SpaMTPdb:::.spamtpdb_repair_pathway_interactions(
        value, "ramp_kegg", version = "3.0.8",
        verified_md5 = FALSE, patch_dir = patch_dir
    )
    expect_identical(untouched, value)
    expect_null(attr(untouched, "spamtp_interaction_repair", exact = TRUE))

    ## Version 3.0.7 with verified_md5 = TRUE applies the patch WITHOUT hashing.
    repaired <- SpaMTPdb:::.spamtpdb_repair_pathway_interactions(
        value, "ramp_kegg", version = "3.0.7",
        verified_md5 = TRUE, patch_dir = patch_dir
    )
    expect_identical(repaired[[1]]$protEdges$reaction_type, c(4L, 6L))
    expect_identical(
        attr(repaired, "spamtp_interaction_repair", exact = TRUE),
        list(repair = "v1-fixture")
    )
})

test_that("unverified modified 3.0.7 topology via spaMTPdbResource emits fingerprint warning", {
    path <- tempfile("spamtpdb-topo-unverified-")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    modified <- list(list(id = "hsa:04110", protEdges = data.frame(
        src = "RAMP_G_1", dest = "CUSTOM", directed = 1L, reaction_type = 4L
    )))
    saveRDS(modified, file.path(path, "ramp_kegg.rds"))
    expect_warning(
        out <- spaMTPdbResource(
            "ramp_kegg", version = "3.0.7",
            localDir = path, offline = TRUE, verify = FALSE
        ),
        "fingerprint mismatch.*ramp_kegg.*unpatched"
    )
    expect_identical(out, modified)
})
