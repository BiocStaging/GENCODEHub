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
#' attribute. Sequence lengths are not present in the source GTF and are
#' therefore `NA`. The `TxDb` records `chrM` as circular; the imported
#' `GRanges` objects do not set circularity.
#'
#' @section AnnotationHub identifiers:
#' `annotation`: `AH122277`; `gene`: `AH122278`; `transcript`: `AH122279`;
#' `exon`: `AH122280`; `CDS`: `AH122281`; `UTR`: `AH122282`;
#' `start_codon`: `AH122283`; `stop_codon`: `AH122284`;
#' `Selenocysteine`: `AH122285`; and `TxDb`: `AH122286`.
#'
#' @section Source:
#' GENCODE Human Release 50, Ensembl release 116:
#' <https://www.gencodegenes.org/human/release_50.html>.
#'
#' The processed resources and checksums are deposited at
#' \doi{10.5281/zenodo.21784647}.
#'
#' @section Access:
#' Use [gencodeV50Resources()] to list the resources and [gencodeV50()] to load
#' one resource. The standard AnnotationHub interface can also be used directly,
#' for example `hub[["AH122278"]]` for genes. AnnotationHub caches downloaded
#' files for reuse.
#'
#' @return The help topic documents a collection of `GRanges` and `TxDb`
#'   resources accessed through AnnotationHub.
#'
#' @examples
#' hub <- AnnotationHub::AnnotationHub(ask = FALSE)
#' gencodeV50Resources(hub)
#' selenocysteine <- hub[["AH122285"]]
#' selenocysteine
#'
#' @aliases AH122277 AH122278 AH122279 AH122280 AH122281
#' @aliases AH122282 AH122283 AH122284 AH122285 AH122286
#' @name GENCODEv50-resources
NULL
