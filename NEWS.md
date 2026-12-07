# SpaMTPdb 0.99.8

* Use `method = "libcurl"` in direct `download.file()` transfers and inherit
  child-process environment variables via `Sys.setenv()` instead of Unix-only
  `system2(..., env = ...)` arguments in `Rscript` unit tests so Windows
  `R CMD check` passes cleanly alongside Linux, macOS, and WebAssembly.

# SpaMTPdb 0.99.7

* Standardised all exported function arguments to camelCase (`defaultOnly`,
  `localDir`, `fallbackUrl`, `cacheDir`) to match SpaMTP across the package
  family.
* Added strict upfront argument validation at entry across all exported
  functions (`spaMTPdbResources()`, `spaMTPdbResource()`, `spaMTPdbBundle()`,
  `spaMTPdbGeneReference()`, and `prefetchSpaMTPdb()`), rejecting invalid
  logical flags, path arguments, resource names, `Hub` handles, and
  multi-element vectors before touching any manifest, cache, or network
  resource, and ensured every `stop()` in `R/` uses `call. = FALSE`.
* Replaced the private `tools::R_user_dir()` download cache (and dropped the
  legacy 0.99.6 loose-file fallback inside `cacheDir`) with verified
  `BiocFileCache` storage: downloads use direct HTTP `GET` into a temporary file
  in `cacheDir` (eliminating `BiocFileCache::bfcdownload()` HTTP `HEAD` 500
  warnings against Zenodo), verify size and MD5 before touching
  `BiocFileCache`, and register verified files atomically via
  `bfcadd(rtype = "local", action = "move")` under a millisecond-duration write
  lock so concurrent `offline = TRUE` reads and downloads of other resources
  never block on in-flight network transfers.
* Scaled per-resource download lock timeouts to `(retries * timeout + 30)` s
  with informative waiting messages when another process is already downloading
  the same resource, restricted `.spamtpdb_bfc_init.lock` strictly to initial
  `BiocFileCache.sqlite` creation, cleaned up temporary download files on
  failure or exit, checked cache writability upfront with actionable relocation
  guidance, and applied group-writable (`0664`) permissions to lock and cache
  files for shared HPC directories.
* Treated empty strings (`""`) in `SpaMTPdb.cache_dir`, `SpaMTPdb.resource_dir`,
  and `SpaMTPdb.gene_reference_dir` options as unset (consistent with
  environment variables), rejected unknown `category` names in
  `spaMTPdbResources()`, and raised an immediate actionable error whenever an
  explicit `localDir` or configured option/environment directory
  (`SPAMTPDB_RESOURCE_DIR`, `SPAMTPDB_GENE_REFERENCE_DIR`) does not exist.
* Added `prefetchSpaMTPdb()` to stage and verify default RaMP resources,
  `smiles_features`, and the HGNC gene archive on HPC login nodes without
  deserialising large objects into memory; added a `description` column to
  `spaMTPdbResources()` and a task-to-resources mapping table in
  `?spaMTPdbBundle` and the vignette; added download size/source progress
  messages, one-time cold `AnnotationHub` index notices, and single-Hub session
  reuse; documented cache paths, disk usage, and cleanup in the vignette; and
  included valid resource names and offline/prefetch hints in error messages.
* Returned `S4Vectors::DataFrame` from `spaMTPdbResources()`,
  `spaMTPdbResource(..., metadata = TRUE)`, and `spaMTPdbGeneReference()`,
  moving HGNC provenance from `attr()` to
  `S4Vectors::metadata(x)$spamtp_gene_reference` and documenting how the fixed
  HGNC archive relates to `org.Hs.eg.db` / `AnnotationHub` `OrgDb` resources.
* Keyed the RaMP `3.0.7` pathway interaction correction maps explicitly by
  resource version (`version == "3.0.7"`), skipping redundant SHA-256 object
  re-serialisation when the underlying `.rds` file has already passed manifest
  size and MD5 verification while retaining full SHA-256 fingerprint checking
  and mismatch warnings for unverified or Hub-loaded objects.
* Updated the vignette to load and inspect the real `ramp_db_metadata`
  resource, show the AnnotationHub lookup pattern, clarify how manifest
  size/MD5 verification on local/Zenodo/`BiocFileCache` files differs from
  class checking on `AnnotationHub`-served R objects, and move maintainer
  release notes to `inst/scripts/README.md`.
* Consolidated all maintainer recipes into `inst/scripts/` (removing the
  duplicate `data-raw/` directory), added `inst/scripts/extract_ramp_tables.R`
  documenting the exact NCATS RaMP-DB 3.0.7 SQLite extraction and
  column-pruning queries, and verified source-checkout paths across all
  maintainer scripts.
* Optimised `ramp_hmdb` and pathway topology interaction-patch application by
  avoiding per-pathway `[.data.frame` dispatch across 48,671 pathways, reducing
  load overhead by ~6x while preserving identical R objects.
* Updated `inst/scripts/precompute_smiles_features.R` to require SpaMTP SMILES
  engine >= 2.2.0 (verifying deprotonated phosphate, deprotonated sulfonate,
  phosphatidylcholine zwitterion, metal carboxylate salt, organic counter-ion
  stripping, and duplicate salt component de-duplication probes), stamp
  `smiles_engine_version` strictly from detected output attributes, align the
  14-field `graph_harmonisation` metadata in `extract_ramp_tables.R`, and
  declare `DBI` and `RSQLite` in `Suggests`.
* Documented per-database upstream licences and terms of use in
  `inst/COPYRIGHTS`, `inst/extdata/metadata.csv`, and `README.md`, and aligned
  author ORCIDs and `FunctionalAnnotation` `biocViews` in `DESCRIPTION`.

# SpaMTPdb 0.99.6

* Own pathway interaction conversion and provenance in the resource package.
  New staged versions preserve each source label, direction and parallel edge.
* Store pathway interaction provenance and audit CSVs in `inst/manifest/` so
  `inst/extdata/` contains only `metadata.csv` among `.csv` files for
  `AnnotationHubData::makeAnnotationHubMetadata()` ingestion.
* Correct exact-fingerprint matches of the immutable RaMP 3.0.7 topology
  snapshots after file verification. Published files and checksums are unchanged.
  The returned object records correction provenance separately.
* Update README installation guidance for Bioconductor release and validate
  forwarded arguments in `spaMTPdbBundle()`.

# SpaMTPdb 0.99.5

* Simplified the README with staging installation instructions, a minimal
  usage example, cache guidance and the package citation.
* Validate download timeout and retry types before resource lookup. Invalid
  values now produce an explicit error instead of being coerced or replaced.
* Return download and AnnotationHub errors to the calling scope without
  super-assignment, and validate manifest sizes without suppressing warnings.
* Updated the resource introduction and maintainer publication guidance;
  excluded local check output and development artifacts from package builds.

# SpaMTPdb 0.99.4

* Added `spaMTPdbGeneReference()` for a versioned HGNC quarterly archive with
  approved/previous/alias symbols and stable gene identifiers. The reference
  is retrieved from the official fixed archive and verified locally or in the
  cache; no changing current-file or live symbol lookup is used.
* HGNC versions and provenance are separate from the existing RaMP 3.0.7
  registry. Experiment resources remain owned by SpaMTPData.

# SpaMTPdb 0.99.3

* Added a maintainer-only shared release workflow for annotation database and
  native experimental files in the existing Zenodo version family. Logical
  resource ownership, Hub registries and resource versions remain separate.
* Shared preparation verifies all files and preserves published registries.
  Uploads use an explicit new-version or existing-draft target, validate the
  version family, resume matching files, and reject conflicts without deleting
  or overwriting remote files. Default execution is an offline dry run.
* Removed automatic publication and independent-record creation from the legacy
  upload entry point. Publishing remains a separate manual action.

# SpaMTPdb 0.99.2

* Added explicit roxygen2 importFrom declarations for every Imports package
  and regression coverage for namespace dependency declarations.
* Replaced PascalCase resource exports with spaMTPdbResource(),
  spaMTPdbResources(), spaMTPdbBundle() and spaMTPdbVersion(), synchronized with
  SpaMTP >= 0.99.3. The RaMP 3.0.7 resource contents and checksums are unchanged.
* Verify local files by default, allow explicit unverified development fixtures,
  and reuse a verified download cache before Hub access, including offline.
  Bundle defaults now follow the requested resource version.
* Updated the SMILES recipe to the native deconvolveSMILES() API and refuse
  accidental overwrites of an existing structure resource. data-raw entry
  points delegate to shipped recipes instead of keeping duplicate code.
* Made the vignette offline-reproducible and documented the responsibilities
  and coordinated versions of all three packages.

# SpaMTPdb 0.99.1

* Version bump only. The Zenodo download fallback shipped inside 0.99.0, so an
  installation cached by version alone could still hold the pre-Zenodo build
  that failed with "AnnotationHub does not yet contain ...". Bumping the version
  lets those caches invalidate.

# SpaMTPdb 0.99.0

* Initial Bioconductor submission scaffold.
* Added versioned AnnotationHub metadata for RaMP 3.0.7 and legacy metabolite
  annotation resources.
* Resource files are published on Zenodo rather than in the Bioconductor Hub
  bucket, which no longer accepts data from external contributors. Hub records
  point at the Zenodo copy through `Location_Prefix` and `RDataPath`.
* Added a verified download and cache path so a resource can be retrieved from
  its immutable Zenodo URL before the AnnotationHub records are published.
  Downloads are checked against the recorded size and MD5 checksum.
* Added `inst/scripts/zenodo_upload.R` to deposit staged resources on Zenodo,
  and taught `inst/scripts/stage_resources.R` and `inst/scripts/make-metadata.R`
  to regenerate the manifest and Hub metadata from a Zenodo record ID.
* Moved `resource_manifest.csv` out of `inst/extdata`, because
  `AnnotationHubData::makeAnnotationHubMetadata()` reads every CSV in that
  directory as Hub metadata.
* Recorded RaMP-derived resources with `SourceType: MySQL`; the Hub controlled
  vocabulary has no SQLite term.
* Added local-resource support for development before Hub ingestion.
* Added an independent, precomputed `smiles_features` resource for functional
  groups and positive-, negative-, neutral-, and alkali-adduct priors.
