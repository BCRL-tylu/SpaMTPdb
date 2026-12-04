# SpaMTPdb Maintainer Scripts and Resource Provenance

All resource extraction, staging, provenance, and publication recipes live in
`inst/scripts/` as the single canonical location (the former duplicate
`data-raw/` directory has been removed).

**Source-checkout requirement:** Run all maintainer scripts from a `SpaMTPdb`
source checkout (for example, `Rscript inst/scripts/<script>.R ...`). Installed
R packages compile `R/` into a lazy-load database and strip the `inst/` prefix,
so each maintainer entry point verifies that it is running inside a `SpaMTPdb`
source checkout before sourcing sibling utilities.

## End-to-end provenance chain (RaMP-DB 3.0.7 -> Zenodo / AnnotationHub)

1. **`extract_ramp_tables.R`** — connects read-only to the upstream NCATS
   RaMP-DB SQLite release (`RaMP_SQLite_v3.0.7.sqlite` from
   `https://github.com/ncats/RaMP-DB`) and extracts the column-pruned core
   tables plus `ramp_db_metadata.rds` into `<output_root>/<version>/`:

   | Resource file | Upstream SQLite table | Retained columns | RaMP 3.0.7 rows |
   |---|---|---|---|
   | `chem_props.rds` | `chem_props` | `ramp_id`, `chem_data_source`, `chem_source_id`, `iso_smiles`, `inchi_key_prefix`, `inchi_key`, `inchi`, `mw`, `monoisotop_mass`, `common_name`, `mol_formula` | 289,754 |
   | `source_df.rds` | `source` | `sourceId`, `rampId`, `IDtype`, `geneOrCompound`, `commonName`, `priorityHMDBStatus`, `dataSource`, `pathwayCount` | 1,051,927 |
   | `analyte.rds` | `analyte` | `rampId`, `type` | 463,257 |
   | `analytehaspathway.rds` | `analytehaspathway` | `rampId`, `pathwayRampId`, `pathwaySource` | 1,355,476 |
   | `pathway.rds` | `pathway` | `pathwayRampId`, `sourceId`, `type`, `pathwayCategory`, `pathwayName` | 122,936 |
   | `ramp_db_metadata.rds` | `db_version`, `version_info` | List recording `ramp_version`, `load_timestamp`, `version_notes`, active `source_versions`, `snapshot_counts`, `pruning`, and optional `graph_harmonisation` | 9 elements |

   When `previous_source_file` and `topology_dir` are supplied,
   `extract_ramp_tables.R` also invokes `ramp_graph_utils.R` to harmonise node
   RaMP identifiers across `ramp_hmdb.rds`, `ramp_kegg.rds`,
   `ramp_reactome.rds`, and `ramp_wikipathway.rds`.

2. **`ramp_graph_utils.R`, `pathway_interaction_utils.R`, and
   `rebuild_pathway_interactions.R`** — convert archived `graphite` pathway
   collections (pinned by URL and MD5 in
   `inst/manifest/pathway_interactions_provenance.csv`) while preserving source
   interaction labels, edge direction, and parallel edges. For the immutable
   RaMP `3.0.7` files already published on Zenodo (`22045311`),
   `rebuild_pathway_interactions.R` produces the compact correction maps in
   `inst/extdata/*_interactions_v1.rds` and audit counts in
   `inst/manifest/pathway_interactions_audit.csv` (applied only when loading
   version `"3.0.7"`). Future resource versions (`> 3.0.7`) extract interactions
   directly through `pathway_interaction_utils.R` rather than applying the
   `3.0.7` runtime patch during staging.

3. **`precompute_smiles_features.R`** — precomputes `smiles_features.rds` from
   the unique `iso_smiles` in a staged `chem_props.rds` using
   `deconvolveSMILES()` from a `SpaMTP` source checkout (engine `>= 2.2.0`).

4. **Legacy 1.x compatibility tables (`category = "legacy"`, `default = FALSE`)**
   — `hmdb_db.rds`, `chebi_db.rds`, `lipidmaps_db.rds`, `gnps_db.rds`, and
   `filtered_fmp10.rds` were converted once from the archival `SpaMTP` 1.1
   `data/*.rda` objects (`https://github.com/GenomicsMachineLearning/SpaMTP`)
   for reproducing published SpaMTP 1.x and FMP10 analyses. They are carried
   unchanged by checksum and are not regenerated for new RaMP releases.

5. **`stage_resources.R` and `make-metadata.R`** — verify staged `.rds`
   snapshots, write `inst/manifest/resource_manifest.csv` for a published
   Zenodo record ID (refusing to overwrite or repoint an immutable registered
   version), and generate and validate `inst/extdata/metadata.csv` via
   `AnnotationHubData::makeAnnotationHubMetadata()`.

6. **`prepare-shared-release.R`, `shared-release-utils.R`,
   `upload-shared-release.R`, and `zenodo_upload.R`** — maintainer-only helpers
   for preparing and uploading draft shared Zenodo releases (offline dry-run by
   default; never auto-publishing or overwriting remote files).

## Shared Zenodo version family and release coordination

The Zenodo version family rooted at record `22045311` (concept record
`22045310`) hosts the immutable RaMP 3.0.7 annotation snapshots owned by
`SpaMTPdb` and can also host native `SpatialExperiment` files catalogued by
`SpaMTPData`. Publication is coordinated through `prepare-shared-release.R`
and `upload-shared-release.R`, while logical ownership, manifests, and Hub
registries remain strictly separate:

* `SpaMTPdb` owns `inst/manifest/resource_manifest.csv`,
  `inst/manifest/gene_reference_manifest.csv`, and `AnnotationHub` metadata.
* `SpaMTPData` owns experimental resource manifests and `ExperimentHub`
  metadata.
* Published snapshots retain their immutable URLs and MD5 checksums. New
  builds or regenerated tables are always registered under a new resource
  version rather than modifying existing records.

## SMILES features (`smiles_engine_version >= 2.2.0`)

The RaMP 3.0.7 `smiles_features.rds` snapshot on Zenodo record `22045311` is
immutable. Future versions of `smiles_features.rds` must be generated using
`inst/scripts/precompute_smiles_features.R` against a `SpaMTP` source checkout
whose SMILES engine is version `>= 2.2.0` (charged-anion neutralisation,
quaternary N+ zwitterion preservation, inorganic and organic salt counter-ion
stripping, and duplicate salt component de-duplication).

`precompute_smiles_features.R` enforces a six-compound functional self-check
and verifies `attr(features, "spamtp_smiles_engine_version")` before running:

1. `"COP(=O)([O-])[O-]"` (deprotonated phosphate): `phosphate_acid_sites >= 1L`
   and `negative_mode_score >= 0.7`;
2. `"CS(=O)(=O)[O-]"` (deprotonated sulfonate): `sulfonic_acid_sites >= 1L`
   and `negative_mode_score >= 0.7`;
3. `"C[N+](C)(C)CCOP(=O)([O-])OC"` (phosphatidylcholine zwitterion):
   `phosphate_acid_sites == 0L` and `positive_mode_score >= 0.7`;
4. `"[Na+].CC(=O)[O-]"` (metal carboxylate salt): `carboxyl_sites >= 1L` and
   `negative_mode_score >= 0.7`;
5. `"[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O"` (choline bitartrate organic
   salt): `carboxyl_sites == 0L` and `positive_mode_score >= 0.88`;
6. `"[Ca+2].CC(O)C(=O)[O-].CC(O)C(=O)[O-]"` (calcium lactate duplicate salt
   component): `carboxyl_sites == 1L` and `negative_mode_score >= 0.7`.

The generated table records `smiles_engine_version` in:

1. an explicit `smiles_features$smiles_engine_version` column on every row,
2. `attr(smiles_features, "spamtp_smiles_engine_version")`,
3. `attr(smiles_features, "spamtp_generation")$smiles_engine_version`, and
4. `S4Vectors::metadata(smiles_features)$spamtp_smiles_engine_version` when the
   output is an `S4Vectors::DataFrame`.

## Planned flat long-edge-table format for future topology releases

In the immutable RaMP 3.0.7 snapshot (`22045311`), the four pathway topology
resources (`ramp_hmdb`, `ramp_kegg`, `ramp_reactome`, `ramp_wikipathway`) are
stored as nested lists of per-pathway data frames. Loading all default
resources simultaneously requires roughly 1.4 GB in memory, with `ramp_hmdb`
alone expanding from a 1.2 MB compressed RDS to ~679 MB across 48,671 pathway
entries.

To preserve reproducibility, the published RaMP 3.0.7 files and their MD5
checksums are never modified in place. Future topology resource versions (for
example, RaMP 3.1+ or topology schema v2) should store each pathway source as
a single flat `S4Vectors::DataFrame` edge table loaded on demand when network
topology is requested, with the schema:

| Column | Type | Description |
|---|---|---|
| `pathway_id` | `character` | Canonical RaMP pathway identifier or normalised `sourceId` |
| `pathway_name` | `character` | Pathway display name |
| `source` | `character` | Source database (`kegg`, `reactome`, `wikipathway`, `hmdb`) |
| `edge_type` | `character` | Edge compartment (`protEdges`, `protPropEdges`, `metabolEdges`, `metabolPropEdges`, `mixedEdges`) |
| `src` | `character` | Source node RaMP ID |
| `dest` | `character` | Destination node RaMP ID |
| `directed` | `integer` | `1L` = directed, `2L` = undirected |
| `reaction_type` | `integer` | Harmonised interaction style code |
| `source_reaction_type` | `character` | Verbatim upstream graphite interaction label |

Maintainers preparing a future topology release can flatten a repaired nested
topology list into this compact `S4Vectors::DataFrame` representation with:

```r
flatten_pathway_topology <- function(topology_list, source_name) {
    edge_fields <- c(
        "protEdges", "protPropEdges", "metabolEdges",
        "metabolPropEdges", "mixedEdges"
    )
    chunks <- list()
    k <- 0L
    for (entry in topology_list) {
        pid <- as.character(entry$id[[1L]])
        pname <- if (is.null(entry$title)) {
            NA_character_
        } else {
            as.character(entry$title[[1L]])
        }
        for (field in intersect(edge_fields, names(entry))) {
            edges <- entry[[field]]
            if (!is.data.frame(edges) || !nrow(edges)) next
            if (all(is.na(edges$src) & is.na(edges$dest))) next
            k <- k + 1L
            chunks[[k]] <- data.frame(
                pathway_id = rep(pid, nrow(edges)),
                pathway_name = rep(pname, nrow(edges)),
                source = rep(as.character(source_name), nrow(edges)),
                edge_type = rep(field, nrow(edges)),
                src = as.character(edges$src),
                dest = as.character(edges$dest),
                directed = as.integer(edges$directed),
                reaction_type = as.integer(edges$reaction_type),
                source_reaction_type = if ("source_reaction_type" %in% names(edges)) {
                    as.character(edges$source_reaction_type)
                } else {
                    rep(NA_character_, nrow(edges))
                },
                stringsAsFactors = FALSE
            )
        }
    }
    combined <- if (length(chunks)) do.call(rbind, chunks) else data.frame()
    S4Vectors::DataFrame(combined, check.names = FALSE)
}
```

## Upstream licences

Do not relabel restricted upstream databases (notably HMDB/SMPDB non-commercial
terms and KEGG redistribution restrictions) as CC BY 4.0 when drafting Zenodo
or Hub metadata. Always verify per-database terms against `inst/COPYRIGHTS`.
