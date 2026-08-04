#' GENCODE annotation resources through AnnotationHub
#'
#' `GENCODEHub` provides GENCODE annotation features as `GRanges` and `TxDb`
#' resources. Data are stored outside the package and retrieved on demand
#' through [AnnotationHub::AnnotationHub()]. GENCODE identifiers and imported
#' attributes are retained as supplied in the source annotation. The resources
#' are derived from GENCODE release 50 for the human GRCh38.p14 assembly and
#' are hosted in the Zenodo record <https://doi.org/10.5281/zenodo.21784647>.
#'
#' @keywords internal
#' @import AnnotationDbi AnnotationHub GenomicFeatures GenomicRanges methods
#' @name GENCODEHub-package
"_PACKAGE"

.gencode_v50_titles <- c(
    annotation = "GENCODE v50 annotation: all GTF features (GRCh38.p14)",
    gene = "GENCODE v50 annotation: gene (GRCh38.p14)",
    transcript = "GENCODE v50 annotation: transcript (GRCh38.p14)",
    exon = "GENCODE v50 annotation: exon (GRCh38.p14)",
    CDS = "GENCODE v50 annotation: CDS (GRCh38.p14)",
    UTR = "GENCODE v50 annotation: UTR (GRCh38.p14)",
    start_codon = "GENCODE v50 annotation: start_codon (GRCh38.p14)",
    stop_codon = "GENCODE v50 annotation: stop_codon (GRCh38.p14)",
    Selenocysteine =
        "GENCODE v50 annotation: Selenocysteine (GRCh38.p14)",
    TxDb = "GENCODE v50 annotation: TxDb (GRCh38.p14)"
)

.validate_hub <- function(hub) {
    if (!methods::is(hub, "AnnotationHub")) {
        stop("'hub' must be an AnnotationHub object.", call. = FALSE)
    }
    invisible(hub)
}

.load_gencode_v50 <- function(resource, resources) {
    expected_title <- unname(.gencode_v50_titles[[resource]])
    hit <- names(resources)[resources$title == expected_title]
    if (length(hit) != 1L) {
        stop(
            "Expected exactly one GENCODE v50 resource titled '",
            expected_title, "', but found ", length(hit), ".",
            call. = FALSE
        )
    }
    resources[[hit]]
}

#' Discover GENCODE resources
#'
#' @param hub An `AnnotationHub` object. By default, a new hub connection is
#'   created with [AnnotationHub::AnnotationHub()]. Supplying an existing hub
#'   object avoids opening more than one connection in a session.
#'
#' @return An `AnnotationHub` object restricted to `GENCODEHub` resources.
#'
#' @details
#' Resource data are hosted remotely and cached by `AnnotationHub` after the
#' first download.
#'
#' @examples
#' if (interactive()) {
#'     hub <- AnnotationHub::AnnotationHub()
#'     gencodeResources(hub)
#' }
#'
#' @export
gencodeResources <- function(hub = AnnotationHub::AnnotationHub()) {
    .validate_hub(hub)
    AnnotationHub::query(hub, "GENCODEHub")
}

#' Discover GENCODE v50 resources
#'
#' @inheritParams gencodeResources
#'
#' @return An `AnnotationHub` object restricted to the ten GENCODE release 50
#'   resources.
#'
#' @examples
#' if (interactive()) {
#'     hub <- AnnotationHub::AnnotationHub()
#'     gencodeV50Resources(hub)
#' }
#'
#' @export
gencodeV50Resources <- function(hub = AnnotationHub::AnnotationHub()) {
    resources <- gencodeResources(hub)
    resources[resources$title %in% unname(.gencode_v50_titles)]
}

#' Retrieve a GENCODE v50 annotation resource
#'
#' @param resource One resource name: `"annotation"`, `"gene"`,
#'   `"transcript"`, `"exon"`, `"CDS"`, `"UTR"`, `"start_codon"`,
#'   `"stop_codon"`, `"Selenocysteine"`, or `"TxDb"`.
#' @param hub An `AnnotationHub` object. Supplying an existing hub object avoids
#'   opening more than one connection in a session.
#'
#' @return A `GRanges` object for GTF annotation resources or a `TxDb` object
#'   when `resource = "TxDb"`.
#'
#' @details
#' Gene- or transcript-level transcription start sites can be derived from the
#' applicable `GRanges` resource with
#' `GenomicRanges::resize(x, width = 1L, fix = "start")`.
#'
#' @examples
#' if (interactive()) {
#'     hub <- AnnotationHub::AnnotationHub()
#'     genes <- gencodeV50("gene", hub)
#'     transcripts <- gencodeV50("transcript", hub)
#'     txdb <- gencodeV50("TxDb", hub)
#' }
#'
#' @export
gencodeV50 <- function(
    resource = "annotation",
    hub = AnnotationHub::AnnotationHub()
) {
    resource <- match.arg(resource, names(.gencode_v50_titles))
    .validate_hub(hub)
    resources <- gencodeV50Resources(hub)
    result <- .load_gencode_v50(resource, resources)

    expected_class <- if (identical(resource, "TxDb")) "TxDb" else "GRanges"
    if (!methods::is(result, expected_class)) {
        stop(
            "The ", resource, " resource did not return a ",
            expected_class, " object.",
            call. = FALSE
        )
    }
    result
}
