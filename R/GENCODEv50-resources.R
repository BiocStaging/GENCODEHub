#' GENCODE release 50 AnnotationHub resources
#'
#' @description
#' Ten annotation resources derived from the GENCODE release 50 GTF for the
#' human GRCh38.p14 reference chromosomes. The collection contains nine
#' `GRanges` resources and one `TxDb` resource.
#'
#' @details
#' The `annotation` resource contains every imported GTF row. The `gene`,
#' `transcript`, `exon`, `CDS`, `UTR`, `start_codon`, `stop_codon`, and
#' `Selenocysteine` resources contain the corresponding original feature type.
#' The `TxDb` resource stores gene, transcript, exon, and coding-sequence
#' relationships.
#'
#' The `GRanges` resources preserve versioned GENCODE identifiers and imported
#' GTF attributes. Coordinates are one-based, closed intervals on GRCh38.p14.
#' The `TxDb` is intended for structural queries and does not retain every GTF
#' attribute.
#'
#' @section Source:
#' GENCODE Human Release 50, Ensembl release 116:
#' <https://www.gencodegenes.org/human/release_50.html>.
#'
#' The processed resources and checksums are deposited at
#' <https://doi.org/10.5281/zenodo.21784647>.
#'
#' @section Access:
#' Use [gencodeV50Resources()] to list the resources and [gencodeV50()] to load
#' one resource. AnnotationHub caches downloaded files for reuse.
#'
#' @return The help topic documents a collection of `GRanges` and `TxDb`
#'   resources accessed through AnnotationHub.
#'
#' @examples
#' if (interactive()) {
#'     hub <- AnnotationHub::AnnotationHub()
#'     gencodeV50Resources(hub)
#'     genes <- gencodeV50("gene", hub)
#'     txdb <- gencodeV50("TxDb", hub)
#' }
#'
#' @name GENCODEv50-resources
NULL
