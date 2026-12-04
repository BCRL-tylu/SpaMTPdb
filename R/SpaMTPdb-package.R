#' SpaMTPdb: annotation resources for SpaMTP
#'
#' `SpaMTPdb` provides version-aware access to RaMP-derived chemical,
#' identifier, pathway, pathway-network, and precomputed SMILES ionisation
#' resources, plus a separately versioned human HGNC gene reference. RaMP
#' resources are retrieved through AnnotationHub with a verified Zenodo
#' fallback; the gene reference uses a fixed HGNC archive. Local files and
#' verified BiocFileCache entries support offline use.
#'
#' @importFrom AnnotationHub AnnotationHub getAnnotationHubOption query
#' @importFrom BiocFileCache BiocFileCache bfcadd bfcpath bfcquery bfcremove
#' @importFrom digest digest
#' @importFrom filelock lock unlock
#' @importFrom methods is
#' @importFrom S4Vectors DataFrame mcols metadata metadata<-
#' @importFrom utils download.file read.csv read.delim tail
#' @keywords internal
"_PACKAGE"
