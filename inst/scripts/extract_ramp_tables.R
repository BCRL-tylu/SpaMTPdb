#!/usr/bin/env Rscript

## Extract and column-prune SpaMTPdb core tables from an upstream NCATS RaMP-DB
## SQLite release (e.g. RaMP_SQLite_v3.0.7.sqlite from
## https://github.com/ncats/RaMP-DB).
##
## Run from a SpaMTPdb source checkout:
##   Rscript inst/scripts/extract_ramp_tables.R <ramp_sqlite> [output_root] [version] [previous_source_file] [topology_dir]
##
## Arguments:
##   ramp_sqlite           Path to decompressed RaMP-DB 3.x SQLite file.
##   output_root           Staging directory root (default ../SpaMTPdb-resources).
##   version               Target resource version (default: ramp_version in db_version).
##   previous_source_file  Optional prior source_df (.rds or .rda) used to
##                         migrate pathway topology node IDs when topology_dir
##                         is also supplied.
##   topology_dir          Optional directory containing RAMP_hmdb, RAMP_kegg,
##                         RAMP_Reactome, and RAMP_wikipathway (.rds or .rda)
##                         to harmonise to the extracted RaMP IDs.

.ert_locate_checkout <- function() {
    script_arg <- grep(
        "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
    )[1L]
    script_path <- if (!is.na(script_arg) && nzchar(script_arg)) {
        sub("^--file=", "", script_arg)
    } else {
        file.path("inst", "scripts", "extract_ramp_tables.R")
    }
    script_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
    package_root <- normalizePath(
        file.path(script_dir, "..", ".."), mustWork = FALSE
    )
    graph_utils <- file.path(script_dir, "ramp_graph_utils.R")
    if (!file.exists(file.path(package_root, "DESCRIPTION")) ||
        !dir.exists(file.path(package_root, "inst", "manifest")) ||
        !file.exists(graph_utils)) {
        stop(
            "Run maintainer scripts from a SpaMTPdb source checkout.",
            call. = FALSE
        )
    }
    list(script_dir = script_dir, package_root = package_root)
}

ramp_pruned_columns <- function() {
    list(
        analyte = c("rampId", "type"),
        source_df = c(
            "sourceId", "rampId", "IDtype", "geneOrCompound", "commonName",
            "priorityHMDBStatus", "dataSource", "pathwayCount"
        ),
        analytehaspathway = c("rampId", "pathwayRampId", "pathwaySource"),
        pathway = c(
            "pathwayRampId", "sourceId", "type", "pathwayCategory",
            "pathwayName"
        ),
        chem_props = c(
            "ramp_id", "chem_data_source", "chem_source_id", "iso_smiles",
            "inchi_key_prefix", "inchi_key", "inchi", "mw", "monoisotop_mass",
            "common_name", "mol_formula"
        )
    )
}

ramp_pruned_queries <- function() {
    cols <- ramp_pruned_columns()
    upstream_table <- c(
        analyte = "analyte",
        source_df = "source",
        analytehaspathway = "analytehaspathway",
        pathway = "pathway",
        chem_props = "chem_props"
    )
    stats::setNames(
        lapply(names(cols), function(resource) {
            paste0(
                "SELECT ", paste(cols[[resource]], collapse = ", "),
                " FROM ", upstream_table[[resource]]
            )
        }),
        names(cols)
    )
}

.ert_read_any <- function(path, object_name = NULL) {
    if (grepl("\\.rds$", path, ignore.case = TRUE)) {
        return(readRDS(path))
    }
    env <- new.env(parent = emptyenv())
    loaded <- load(path, envir = env)
    if (!is.null(object_name) && object_name %in% loaded) {
        return(env[[object_name]])
    }
    if (length(loaded) != 1L) {
        stop("Ambiguous Rda archive: ", path, call. = FALSE)
    }
    env[[loaded[[1L]]]]
}

extract_ramp_sqlite <- function(
    sqlite_path, output_root = "../SpaMTPdb-resources", version = NULL,
    previous_source_path = NULL, topology_dir = NULL, script_dir = NULL,
    verbose = TRUE
) {
    for (pkg in c("DBI", "RSQLite")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop("Install build dependency '", pkg, "'.", call. = FALSE)
        }
    }
    sqlite_path <- normalizePath(sqlite_path, mustWork = TRUE)
    con <- DBI::dbConnect(
        RSQLite::SQLite(), sqlite_path, flags = RSQLite::SQLITE_RO
    )
    on.exit(DBI::dbDisconnect(con), add = TRUE)

    required_tables <- c(
        "db_version", "version_info", "analyte", "source",
        "analytehaspathway", "pathway", "chem_props"
    )
    missing_tables <- setdiff(required_tables, DBI::dbListTables(con))
    if (length(missing_tables)) {
        stop(
            "RaMP SQLite database is missing table(s): ",
            paste(missing_tables, collapse = ", "),
            call. = FALSE
        )
    }

    db_version <- DBI::dbGetQuery(con, "SELECT * FROM db_version")
    if (nrow(db_version) != 1L ||
        !grepl("^3\\.", as.character(db_version$ramp_version[[1L]]))) {
        stop("extract_ramp_tables.R requires a RaMP 3.x SQLite database.",
             call. = FALSE)
    }
    ramp_ver <- as.character(db_version$ramp_version[[1L]])
    target_version <- if (is.null(version) || !nzchar(version)) {
        ramp_ver
    } else {
        as.character(version)
    }

    version_dir <- file.path(
        normalizePath(output_root, mustWork = FALSE), target_version
    )
    dir.create(version_dir, recursive = TRUE, showWarnings = FALSE)

    queries <- ramp_pruned_queries()
    planned <- file.path(
        version_dir, paste0(c(names(queries), "ramp_db_metadata"), ".rds")
    )
    existing <- planned[file.exists(planned)]
    if (length(existing)) {
        stop(
            "Refusing to overwrite existing staged file(s): ",
            paste(basename(existing), collapse = ", "),
            ". Use a fresh staging directory or version.",
            call. = FALSE
        )
    }

    source_versions <- DBI::dbGetQuery(
        con,
        paste(
            "SELECT data_source_id, data_source_name, data_source_url,",
            "data_source_version FROM version_info WHERE status = 'current'",
            "ORDER BY data_source_id"
        )
    )

    snapshot_counts <- stats::setNames(numeric(length(queries)), names(queries))
    for (resource in names(queries)) {
        if (isTRUE(verbose)) message("Extracting ", resource, " ...")
        table_df <- DBI::dbGetQuery(con, queries[[resource]])
        if (!nrow(table_df)) {
            stop("Extracted table is empty: ", resource, call. = FALSE)
        }
        snapshot_counts[[resource]] <- nrow(table_df)
        saveRDS(
            table_df,
            file.path(version_dir, paste0(resource, ".rds")),
            compress = "xz",
            version = 3L
        )
        rm(table_df)
        gc(verbose = FALSE)
    }

    ramp_db_metadata <- list(
        ramp_version = ramp_ver,
        load_timestamp = as.character(db_version$load_timestamp[[1L]]),
        version_notes = as.character(db_version$version_notes[[1L]]),
        source_versions = source_versions,
        snapshot_counts = snapshot_counts,
        upstream_repository = "https://github.com/ncats/RaMP-DB",
        upstream_database_file = basename(sqlite_path),
        pruning = ramp_pruned_columns()
    )

    if (!is.null(previous_source_path) && nzchar(previous_source_path) &&
        !is.null(topology_dir) && nzchar(topology_dir)) {
        if (is.null(script_dir)) {
            script_dir <- .ert_locate_checkout()$script_dir
        }
        rgu_env <- new.env(parent = globalenv())
        sys.source(file.path(script_dir, "ramp_graph_utils.R"), envir = rgu_env)
        previous_source <- .ert_read_any(
            normalizePath(previous_source_path, mustWork = TRUE), "source_df"
        )
        analyte <- readRDS(file.path(version_dir, "analyte.rds"))
        current_source <- readRDS(file.path(version_dir, "source_df.rds"))
        chem_props <- readRDS(file.path(version_dir, "chem_props.rds"))

        topo_map <- c(
            ramp_hmdb = "RAMP_hmdb",
            ramp_kegg = "RAMP_kegg",
            ramp_reactome = "RAMP_Reactome",
            ramp_wikipathway = "RAMP_wikipathway"
        )
        graphs <- stats::setNames(lapply(names(topo_map), function(res_name) {
            obj_name <- topo_map[[res_name]]
            candidates <- file.path(
                topology_dir,
                c(paste0(res_name, ".rds"), paste0(obj_name, ".rda"))
            )
            found <- candidates[file.exists(candidates)]
            if (!length(found)) {
                stop("Missing topology input for ", res_name, " in ",
                     topology_dir, call. = FALSE)
            }
            .ert_read_any(found[[1L]], obj_name)
        }), names(topo_map))

        ids_before <- rgu_env$.rgu_graph_ids(graphs)
        migration <- rgu_env$.rgu_build_id_migration(
            ids_before, analyte, previous_source, current_source
        )
        updated <- rgu_env$.rgu_update_graphs(graphs, migration)
        ids_after <- rgu_env$.rgu_graph_ids(updated)
        name_audit <- rgu_env$.rgu_name_audit(
            ids_after, current_source, chem_props
        )
        for (res_name in names(updated)) {
            saveRDS(
                updated[[res_name]],
                file.path(version_dir, paste0(res_name, ".rds")),
                compress = "xz",
                version = 3L
            )
        }
        count_edges <- function(graph_list) {
            sum(vapply(graph_list, function(graph) {
                sum(vapply(graph, function(topology) {
                    fields <- intersect(rgu_env$.rgu_edge_fields, names(topology))
                    sum(vapply(fields, function(f) nrow(topology[[f]]), integer(1)))
                }, integer(1)))
            }, integer(1)))
        }
        stale_after <- setdiff(ids_after, as.character(analyte$rampId))
        ramp_db_metadata$graph_harmonisation <- list(
            ramp_version = ramp_ver,
            harmonised_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
            previous_source_file = basename(previous_source_path),
            strategy = paste(
                "maximum shared stable source identifiers; tied entity splits",
                "are expanded; curated overrides are validated against the",
                "current analyte table"
            ),
            graph_nodes_before = length(ids_before),
            graph_nodes_after = length(ids_after),
            stale_ids_migrated = length(unique(migration$old_id)),
            current_targets = length(unique(migration$new_id)),
            split_ids_expanded = length(unique(migration$old_id[migration$split])),
            curated_overrides = sum(migration$method == "curated_override"),
            edges_before = count_edges(graphs),
            edges_after = count_edges(updated),
            stale_ids_remaining = length(stale_after),
            unnamed_nodes_remaining = sum(!name_audit$current_name_available)
        )
    }

    meta_file <- file.path(version_dir, "ramp_db_metadata.rds")
    saveRDS(ramp_db_metadata, meta_file, compress = "xz", version = 3L)
    if (isTRUE(verbose)) {
        message(
            "Staged RaMP ", ramp_ver, " tables in ", version_dir, ": ",
            paste(
                names(snapshot_counts), snapshot_counts,
                sep = "=", collapse = ", "
            )
        )
    }
    invisible(version_dir)
}

if (sys.nframe() == 0L) {
    checkout <- .ert_locate_checkout()
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args)) {
        stop(
            "Usage: Rscript inst/scripts/extract_ramp_tables.R ",
            "<ramp_sqlite> [output_root] [version] [previous_source_file] ",
            "[topology_dir]",
            call. = FALSE
        )
    }
    extract_ramp_sqlite(
        sqlite_path = args[[1L]],
        output_root = if (length(args) >= 2L) args[[2L]] else "../SpaMTPdb-resources",
        version = if (length(args) >= 3L) args[[3L]] else NULL,
        previous_source_path = if (length(args) >= 4L) args[[4L]] else NULL,
        topology_dir = if (length(args) >= 5L) args[[5L]] else NULL,
        script_dir = checkout$script_dir
    )
}
