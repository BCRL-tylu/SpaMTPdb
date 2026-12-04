.spamtpdb_interaction_repair_cache <- new.env(parent = emptyenv())

.spamtpdb_graph_fingerprint <- function(value) {
    # Provenance attached by a loader does not change the resource contents.
    kept <- intersect(names(attributes(value)), "names")
    attributes(value) <- attributes(value)[kept]
    digest(value, algo = "sha256", serializeVersion = 2L)
}

.spamtpdb_patch_edge_df <- function(orig, fix) {
    rows <- fix$rows
    n_out <- length(rows)
    same_rows <- n_out == length(orig[[1L]]) && all(rows == seq_len(n_out))
    cols <- if (same_rows) unclass(orig) else lapply(unclass(orig), `[`, rows)
    cols$directed <- fix$directed
    cols$reaction_type <- fix$reaction_type
    cols$source_reaction_type <- fix$source_reaction_type
    structure(cols, class = "data.frame", row.names = .set_row_names(n_out))
}

.spamtpdb_apply_interaction_patch <- function(
    value, patch, resource = NULL, verified_md5 = FALSE
) {
    if (!is.null(attr(value, "spamtp_interaction_repair", exact = TRUE))) {
        return(value)
    }
    needs_hash <- !isTRUE(verified_md5) ||
        length(value) != length(patch$pathways)
    if (needs_hash &&
        !identical(.spamtpdb_graph_fingerprint(value), patch$input_sha256)) {
        label <- if (is.null(resource)) {
            "pathway topology resource"
        } else {
            paste0("'", resource, "'")
        }
        warning(
            "Interaction patch fingerprint mismatch for ", label,
            "; returning the topology resource unpatched.",
            call. = FALSE
        )
        return(value)
    }
    for (i in seq_along(patch$pathways)) {
        fields <- patch$pathways[[i]]
        pw <- value[[i]]
        for (field in names(fields)) {
            pw[[field]] <- .spamtpdb_patch_edge_df(pw[[field]], fields[[field]])
        }
        value[[i]] <- pw
    }
    attr(value, "spamtp_interaction_repair") <- patch$provenance
    value
}

.spamtpdb_load_interaction_patch <- function(resource, patch_dir = NULL) {
    filename <- paste0(resource, "_interactions_v1.rds")
    if (!is.null(patch_dir)) {
        path <- file.path(patch_dir, filename)
        if (!file.exists(path)) {
            stop(
                "Cannot locate the pathway interaction correction resource.",
                call. = FALSE
            )
        }
        return(readRDS(path))
    }
    if (is.null(.spamtpdb_interaction_repair_cache[[resource]])) {
        path <- system.file("extdata", filename, package = "SpaMTPdb")
        if (!nzchar(path)) {
            stop(
                "Cannot locate the pathway interaction correction resource.",
                call. = FALSE
            )
        }
        .spamtpdb_interaction_repair_cache[[resource]] <- readRDS(path)
    }
    .spamtpdb_interaction_repair_cache[[resource]]
}

.spamtpdb_repair_pathway_interactions <- function(
    value, resource, version = "3.0.7",
    verified_md5 = FALSE, patch_dir = NULL
) {
    repaired <- attr(value, "spamtp_interaction_repair", exact = TRUE)
    topology_resources <- c(
        "ramp_kegg", "ramp_reactome", "ramp_wikipathway", "ramp_hmdb"
    )
    if (!identical(as.character(version), "3.0.7") ||
        !resource %in% topology_resources ||
        !is.list(value) || !is.null(repaired)) {
        return(value)
    }
    patch <- .spamtpdb_load_interaction_patch(resource, patch_dir = patch_dir)
    .spamtpdb_apply_interaction_patch(
        value, patch, resource = resource, verified_md5 = verified_md5
    )
}
