# SpaMTPdb

**SpaMTPdb** provides versioned annotation resources for
[SpaMTP](https://bioconductor.org/packages/SpaMTP/): RaMP metabolite and pathway
tables, pathway topology, precomputed SMILES features, and a human gene
identifier reference from HGNC. Resources are downloaded on demand and cached
locally via `BiocFileCache`. Companion experimental datasets are provided
separately by [SpaMTPData](https://bioconductor.org/packages/SpaMTPData/).

RaMP resource versions, HGNC archive versions and R package versions are
independent. Pin the resource version used by each analysis.

## Installation

To install `SpaMTPdb` from Bioconductor, start R (>= 4.6.0) and enter:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("SpaMTPdb")
```

Installing `SpaMTP` from Bioconductor installs `SpaMTPdb` automatically; run the
command above when using `SpaMTPdb` standalone.

## Quick start

```r
library(SpaMTPdb)

# Inspect available RaMP resources and descriptions without downloading data.
spaMTPdbVersion()
spaMTPdbResources(version = "3.0.7", defaultOnly = TRUE)[, c(
    "resource", "version", "category", "description"
)]

# Download and cache the resources needed for an analysis.
ramp_meta <- spaMTPdbResource("ramp_db_metadata", version = "3.0.7")
chem_props <- spaMTPdbResource("chem_props", version = "3.0.7")
genes <- spaMTPdbGeneReference(version = "2026.7.7")

# On HPC login nodes, prefetch all defaults + SMILES + HGNC for offline jobs:
prefetchSpaMTPdb(version = "3.0.7", geneReferenceVersion = "2026.7.7")
```

Use `metadata = TRUE` in either retrieval function to inspect a resource
registry entry (returned as an `S4Vectors::DataFrame`) without downloading
data. Use `prefetchSpaMTPdb()` on an internet-connected node and `offline = TRUE`
on compute nodes to read previously cached (`BiocFileCache`) or locally staged
(`localDir`) files without network access.

RaMP resources are retrieved through AnnotationHub when available, with a
verified Zenodo fallback (`fallbackUrl = TRUE`); the HGNC reference uses a
fixed quarterly archive. Direct downloads and cached entries are verified
against the file sizes and MD5 checksums recorded in the package manifest.

Legacy metabolite reference tables (`category = "legacy"`, `default = FALSE`)
are retained only for reproducing historical SpaMTP 1.x and FMP10 workflows;
new analyses should use the default RaMP 3.0.7 resources.

## Upstream licences

The MIT licence in `LICENSE` applies to the `SpaMTPdb` R package code and build
scripts only. Externally hosted annotation snapshots remain governed by their
originating database licences and terms of use — including HMDB/SMPDB
non-commercial academic terms and KEGG redistribution restrictions — and are
not blanket-relicensed under CC BY 4.0. See `inst/COPYRIGHTS` for per-resource
licence details.

See the [vignette](vignettes/SpaMTPdb.Rmd) (`browseVignettes("SpaMTPdb")`) for
workflow resource bundles, HPC prefetching, disk usage, cache cleanup,
AnnotationHub queries, and local directory configuration. Post usage questions
on the [Bioconductor Support Site](https://support.bioconductor.org/) and
report bugs in the
[GitHub issue tracker](https://github.com/BCRL-tylu/SpaMTPdb/issues).

## Citation

Causer, Lu, Kriel *et al.* (2026).
[SpaMTP: integrative statistical analysis and visualization of spatial
metabolomics and transcriptomics data](https://doi.org/10.1038/s41592-026-03140-8).
*Nature Methods*, 23, 1501–1506.
