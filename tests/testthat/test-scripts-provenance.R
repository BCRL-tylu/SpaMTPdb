test_that("extract_ramp_tables.R defines exact RaMP 3.0.7 column-pruning and 14-field graph_harmonisation schema", {
    script <- system.file("scripts", "extract_ramp_tables.R", package = "SpaMTPdb")
    rgu_script <- system.file("scripts", "ramp_graph_utils.R", package = "SpaMTPdb")
    skip_if_not(file.exists(script), "extract_ramp_tables.R not installed")
    env <- new.env(parent = globalenv())
    sys.source(script, envir = env)

    cols <- env$ramp_pruned_columns()
    manifest <- spaMTPdbResources(version = "3.0.7")
    for (res_name in names(cols)) {
        row <- manifest[manifest$resource == res_name, , drop = FALSE]
        expect_identical(length(cols[[res_name]]), as.integer(row$columns[[1L]]),
                         info = paste("Column count mismatch for", res_name))
    }

    skip_if_not_installed("DBI")
    skip_if_not_installed("RSQLite")
    tmp <- tempfile("spamtpdb-ramp-sqlite-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    sqlite_file <- file.path(tmp, "RaMP_SQLite_v3.0.7.sqlite")
    con <- DBI::dbConnect(RSQLite::SQLite(), sqlite_file)
    DBI::dbWriteTable(con, "db_version", data.frame(
        ramp_version = "3.0.7", load_timestamp = "2024-08-01",
        version_notes = "fixture"
    ))
    DBI::dbWriteTable(con, "version_info", data.frame(
        data_source_id = "hmdb", data_source_name = "HMDB",
        data_source_url = "https://hmdb.ca", data_source_version = "5.0",
        status = "current"
    ))
    DBI::dbWriteTable(con, "analyte", data.frame(
        rampId = c("RAMP_C_000000001", "RAMP_C_000000002"),
        type = c("compound", "compound"),
        extra_col = c("dropped", "dropped")
    ))
    DBI::dbWriteTable(con, "source", data.frame(
        sourceId = c("hmdb:HMDB0000001", "hmdb:HMDB0000002"),
        rampId = c("RAMP_C_000000001", "RAMP_C_000000002"),
        IDtype = c("hmdb", "hmdb"),
        geneOrCompound = c("compound", "compound"),
        commonName = c("Demo1", "Demo2"),
        priorityHMDBStatus = c("predicted", "predicted"),
        dataSource = c("hmdb", "hmdb"),
        pathwayCount = c(1L, 1L),
        unused = c("dropped", "dropped")
    ))
    DBI::dbWriteTable(con, "analytehaspathway", data.frame(
        rampId = "RAMP_C_000000001", pathwayRampId = "RAMP_P_0001",
        pathwaySource = "kegg", extra = "dropped"
    ))
    DBI::dbWriteTable(con, "pathway", data.frame(
        pathwayRampId = "RAMP_P_0001", sourceId = "map00010",
        type = "kegg", pathwayCategory = "Metabolism",
        pathwayName = "Glycolysis", extra = "dropped"
    ))
    DBI::dbWriteTable(con, "chem_props", data.frame(
        ramp_id = c("RAMP_C_000000001", "RAMP_C_000000002"),
        chem_data_source = c("hmdb", "hmdb"),
        chem_source_id = c("hmdb:HMDB0000001", "hmdb:HMDB0000002"),
        iso_smiles = c("CC(=O)O", "CCO"),
        inchi_key_prefix = c("QTBSBXVTEAMEQO", "LFQSCWFLJHTTHZ"),
        inchi_key = c("QTBSBXVTEAMEQO-UHFFFAOYSA-N", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
        inchi = c("InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
        mw = c(60.05, 46.07),
        monoisotop_mass = c(60.02113, 46.04186),
        common_name = c("Acetic acid", "Ethanol"),
        mol_formula = c("C2H4O2", "C2H6O"),
        extra = c("dropped", "dropped")
    ))
    DBI::dbDisconnect(con)

    out_root <- file.path(tmp, "staged")
    staged_dir <- env$extract_ramp_sqlite(
        sqlite_file, output_root = out_root, verbose = FALSE
    )
    expect_true(file.exists(file.path(staged_dir, "chem_props.rds")))
    expect_identical(names(readRDS(file.path(staged_dir, "chem_props.rds"))),
                     cols$chem_props)
    expect_identical(names(readRDS(file.path(staged_dir, "source_df.rds"))),
                     cols$source_df)
    expect_identical(names(readRDS(file.path(staged_dir, "analyte.rds"))),
                     cols$analyte)
    expect_identical(names(readRDS(file.path(staged_dir, "pathway.rds"))),
                     cols$pathway)
    meta <- readRDS(file.path(staged_dir, "ramp_db_metadata.rds"))
    expect_identical(meta$ramp_version, "3.0.7")
    expect_identical(meta$pruning, cols)

    ## Exercise topology ID harmonisation and verify all 14 graph_harmonisation fields
    if (file.exists(rgu_script)) {
        prev_source_file <- file.path(tmp, "prev_source.rds")
        saveRDS(data.frame(
            sourceId = c("hmdb:HMDB0000001", "hmdb:HMDB0000002"),
            rampId = c("RAMP_C_OLD000001", "RAMP_C_000000002"),
            geneOrCompound = c("compound", "compound"),
            commonName = c("Demo1", "Demo2"),
            stringsAsFactors = FALSE
        ), prev_source_file)
        topo_dir <- file.path(tmp, "topo_in")
        dir.create(topo_dir)
        sample_topo <- list(list(
            id = "RAMP_P_0001",
            metabolEdges = data.frame(
                src = "RAMP_C_OLD000001", dest = "RAMP_C_000000002",
                directed = 1L, reaction_type = 16L,
                stringsAsFactors = FALSE
            )
        ))
        for (nm in c("ramp_hmdb", "ramp_kegg", "ramp_reactome", "ramp_wikipathway")) {
            saveRDS(sample_topo, file.path(topo_dir, paste0(nm, ".rds")))
        }
        out_topo_root <- file.path(tmp, "staged_topo")
        staged_topo_dir <- env$extract_ramp_sqlite(
            sqlite_file, output_root = out_topo_root,
            previous_source_path = prev_source_file,
            topology_dir = topo_dir,
            script_dir = dirname(rgu_script),
            verbose = FALSE
        )
        meta_topo <- readRDS(file.path(staged_topo_dir, "ramp_db_metadata.rds"))
        expected_14 <- c(
            "ramp_version", "harmonised_at", "previous_source_file",
            "strategy", "graph_nodes_before", "graph_nodes_after",
            "stale_ids_migrated", "current_targets", "split_ids_expanded",
            "curated_overrides", "edges_before", "edges_after",
            "stale_ids_remaining", "unnamed_nodes_remaining"
        )
        expect_identical(names(meta_topo$graph_harmonisation), expected_14)
        expect_identical(meta_topo$graph_harmonisation$stale_ids_migrated, 1L)
        expect_identical(meta_topo$graph_harmonisation$stale_ids_remaining, 0L)
    }
})

test_that("maintainer scripts require a SpaMTPdb source checkout", {
    script <- system.file("scripts", "stage_resources.R", package = "SpaMTPdb")
    skip_if_not(file.exists(script), "Maintainer scripts not installed")
    isolated <- tempfile("spamtpdb-isolated-script-")
    dir.create(isolated)
    on.exit(unlink(isolated, recursive = TRUE), add = TRUE)
    copied <- file.path(isolated, "stage_resources.R")
    file.copy(script, copied)
    log_file <- file.path(isolated, "run.log")
    status <- system2(
        file.path(R.home("bin"), "Rscript"),
        c(shQuote(copied), shQuote(""), shQuote(isolated), "3.0.7", "22045311"),
        stdout = log_file, stderr = log_file
    )
    out <- readLines(log_file, warn = FALSE)
    expect_gt(status, 0L)
    expect_true(any(grepl("Run maintainer scripts from a SpaMTPdb source checkout",
                          out, fixed = TRUE)))
})

test_that("precompute_smiles_features.R enforces >= 2.2.0 6-probe check and strict version stamping", {
    tmp <- tempfile("spamtpdb-smiles-cli-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    pkg_root <- normalizePath(file.path(testthat::test_path(), "..", ".."),
                              mustWork = FALSE)
    script <- file.path(pkg_root, "inst", "scripts", "precompute_smiles_features.R")
    if (!file.exists(file.path(pkg_root, "DESCRIPTION")) || !file.exists(script)) {
        ## Reconstruct minimal source-checkout layout from installed package
        ## so this test runs unconditionally on R CMD check builders.
        installed_script <- system.file(
            "scripts", "precompute_smiles_features.R", package = "SpaMTPdb"
        )
        installed_desc <- system.file("DESCRIPTION", package = "SpaMTPdb")
        skip_if_not(
            nzchar(installed_script) && file.exists(installed_script),
            "precompute_smiles_features.R not installed"
        )
        checkout <- file.path(tmp, "checkout")
        dir.create(file.path(checkout, "inst", "scripts"), recursive = TRUE)
        dir.create(file.path(checkout, "inst", "manifest"), recursive = TRUE)
        file.copy(installed_desc, file.path(checkout, "DESCRIPTION"))
        file.copy(
            installed_script,
            file.path(checkout, "inst", "scripts", "precompute_smiles_features.R")
        )
        script <- file.path(
            checkout, "inst", "scripts", "precompute_smiles_features.R"
        )
    }

    make_mock_spamtp <- function(
        dir, ver, bad_salt = FALSE, bad_pc = FALSE,
        bad_org_salt = FALSE, bad_dup_salt = FALSE,
        omit_attr = FALSE
    ) {
        dir.create(file.path(dir, "R"), recursive = TRUE, showWarnings = FALSE)
        writeLines("Package: SpaMTP\nVersion: 0.99.21", file.path(dir, "DESCRIPTION"))
        attr_line <- if (omit_attr) {
            "    out"
        } else {
            '    attr(out, "spamtp_smiles_engine_version") <- .SPAMTP_SMILES_ENGINE_VERSION\n    out'
        }
        code <- sprintf(
            paste(
                '.SPAMTP_SMILES_ENGINE_VERSION <- "%s"',
                'deconvolveSMILES <- function(smiles, backend = "native", strict = FALSE, ...) {',
                '    n <- length(smiles)',
                '    out <- data.frame(',
                '        smiles = as.character(smiles),',
                '        phosphate_acid_sites = integer(n),',
                '        sulfonic_acid_sites = integer(n),',
                '        carboxyl_sites = integer(n),',
                '        positive_mode_score = rep(0.5, n),',
                '        negative_mode_score = rep(0.5, n),',
                '        stringsAsFactors = FALSE',
                '    )',
                '    for (i in seq_len(n)) {',
                '        s <- smiles[[i]]',
                '        if (identical(s, "COP(=O)([O-])[O-]")) {',
                '            out$phosphate_acid_sites[[i]] <- 1L',
                '            out$negative_mode_score[[i]] <- 0.85',
                '        } else if (identical(s, "CS(=O)(=O)[O-]")) {',
                '            out$sulfonic_acid_sites[[i]] <- 1L',
                '            out$negative_mode_score[[i]] <- 0.88',
                '        } else if (identical(s, "C[N+](C)(C)CCOP(=O)([O-])OC")) {',
                '            out$phosphate_acid_sites[[i]] <- %s',
                '            out$positive_mode_score[[i]] <- %s',
                '        } else if (identical(s, "[Na+].CC(=O)[O-]")) {',
                '            out$carboxyl_sites[[i]] <- %s',
                '            out$negative_mode_score[[i]] <- %s',
                '        } else if (identical(s, "[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O")) {',
                '            out$carboxyl_sites[[i]] <- %s',
                '            out$positive_mode_score[[i]] <- %s',
                '        } else if (identical(s, "[Ca+2].CC(O)C(=O)[O-].CC(O)C(=O)[O-]")) {',
                '            out$carboxyl_sites[[i]] <- %s',
                '            out$negative_mode_score[[i]] <- %s',
                '        }',
                '    }',
                '%s',
                '}',
                sep = "\n"
            ),
            ver,
            if (bad_pc) "1L" else "0L",
            if (bad_pc) "0.62" else "0.88",
            if (bad_salt) "0L" else "1L",
            if (bad_salt) "0.15" else "0.85",
            if (bad_org_salt) "2L" else "0L",
            if (bad_org_salt) "0.65" else "1.0",
            if (bad_dup_salt) "2L" else "1L",
            if (bad_dup_salt) "0.94" else "0.88",
            attr_line
        )
        writeLines(code, file.path(dir, "R", "SMILESStructure.R"))
    }

    res_root <- file.path(tmp, "resources")
    dir.create(file.path(res_root, "3.0.8"), recursive = TRUE)
    saveRDS(
        data.frame(
            iso_smiles = c(
                "COP(=O)([O-])[O-]",
                "[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O"
            ),
            stringsAsFactors = FALSE
        ),
        file.path(res_root, "3.0.8", "chem_props.rds")
    )

    old_r_libs_user <- Sys.getenv("R_LIBS_USER", unset = NA_character_)
    on.exit({
        if (is.na(old_r_libs_user)) {
            Sys.unsetenv("R_LIBS_USER")
        } else {
            Sys.setenv(R_LIBS_USER = old_r_libs_user)
        }
    }, add = TRUE)
    Sys.setenv(R_LIBS_USER = paste(.libPaths(), collapse = .Platform$path.sep))

    run_script <- function(spamtp_dir) {
        log_file <- tempfile("smiles-cli-", tmpdir = tmp, fileext = ".log")
        status <- system2(
            file.path(R.home("bin"), "Rscript"),
            c(shQuote(script), shQuote(spamtp_dir), shQuote(res_root),
              "3.0.8", "1", "10"),
            stdout = log_file, stderr = log_file
        )
        list(status = status, output = readLines(log_file, warn = FALSE))
    }

    ## 1. Rejects engine version < 2.2.0
    old_dir <- file.path(tmp, "spamtp-210")
    make_mock_spamtp(old_dir, "2.1.0")
    out_old <- run_script(old_dir)
    expect_gt(out_old$status, 0L)
    expect_true(any(grepl("below 2.2.0", out_old$output, fixed = TRUE)))

    ## 2. Rejects unversioned deconvolveSMILES() output (never stamps undetected version)
    noattr_dir <- file.path(tmp, "spamtp-noattr")
    make_mock_spamtp(noattr_dir, "2.2.0", omit_attr = TRUE)
    out_noattr <- run_script(noattr_dir)
    expect_gt(out_noattr$status, 0L)
    expect_true(any(grepl("spamtp_smiles_engine_version", out_noattr$output, fixed = TRUE)))

    ## 3. Rejects engine failing the organic counter-ion probe
    org_dir <- file.path(tmp, "spamtp-bad-org")
    make_mock_spamtp(org_dir, "2.2.0", bad_org_salt = TRUE)
    out_org <- run_script(org_dir)
    expect_gt(out_org$status, 0L)
    expect_true(any(grepl("self-check", out_org$output, fixed = TRUE)))

    ## 4. Rejects engine failing the duplicate salt component probe
    dup_dir <- file.path(tmp, "spamtp-bad-dup")
    make_mock_spamtp(dup_dir, "2.2.0", bad_dup_salt = TRUE)
    out_dup <- run_script(dup_dir)
    expect_gt(out_dup$status, 0L)
    expect_true(any(grepl("self-check", out_dup$output, fixed = TRUE)))

    ## 5. Accepts compliant 2.2.0 engine and stamps exact detected version
    ok_dir <- file.path(tmp, "spamtp-220")
    make_mock_spamtp(ok_dir, "2.2.0")
    out_ok <- run_script(ok_dir)
    expect_identical(out_ok$status, 0L)
    built <- readRDS(file.path(res_root, "3.0.8", "smiles_features.rds"))
    expect_true("smiles_engine_version" %in% names(built))
    expect_identical(built$smiles_engine_version, rep("2.2.0", 2L))
    expect_identical(
        attr(built, "spamtp_smiles_engine_version", exact = TRUE),
        "2.2.0"
    )
})
