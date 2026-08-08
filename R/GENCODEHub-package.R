#' GENCODE annotation resources through AnnotationHub
#'
#' `GENCODEHub` provides GENCODE annotation features as `GRanges` and `TxDb`
#' resources. Data are stored outside the package and retrieved on demand
#' through [AnnotationHub::AnnotationHub()]. GENCODE identifiers and imported
#' attributes are retained as supplied in the source annotation. The resources
#' are derived from GENCODE release 50 for the human GRCh38.p14 assembly and
#' are hosted in the Zenodo record \doi{10.5281/zenodo.21784647}.
#' The ten release 50 records have stable AnnotationHub identifiers
#' `AH122277` through `AH122286`.
#'
#' @keywords internal
#' @import AnnotationDbi AnnotationHub GenomicFeatures GenomicRanges methods
#' @name GENCODEHub-package
"_PACKAGE"

.gencode_v50_registry <- data.frame(
    resource = c(
        "annotation", "gene", "transcript", "exon", "CDS", "UTR",
        "start_codon", "stop_codon", "Selenocysteine", "TxDb"
    ),
    ah_id = c(
        "AH122277", "AH122278", "AH122279", "AH122280", "AH122281",
        "AH122282", "AH122283", "AH122284", "AH122285", "AH122286"
    ),
    title = c(
        "GENCODE v50 annotation: all GTF features (GRCh38.p14)",
        "GENCODE v50 annotation: gene (GRCh38.p14)",
        "GENCODE v50 annotation: transcript (GRCh38.p14)",
        "GENCODE v50 annotation: exon (GRCh38.p14)",
        "GENCODE v50 annotation: CDS (GRCh38.p14)",
        "GENCODE v50 annotation: UTR (GRCh38.p14)",
        "GENCODE v50 annotation: start_codon (GRCh38.p14)",
        "GENCODE v50 annotation: stop_codon (GRCh38.p14)",
        "GENCODE v50 annotation: Selenocysteine (GRCh38.p14)",
        "GENCODE v50 annotation: TxDb (GRCh38.p14)"
    ),
    expected_class = c(rep("GRanges", 9L), "TxDb"),
    stringsAsFactors = FALSE
)

.validate_hub <- function(hub) {
    if (!methods::is(hub, "AnnotationHub")) {
        stop("'hub' must be an AnnotationHub object.", call. = FALSE)
    }
    invisible(hub)
}

.gencode_v50_missing <- function(hub, ids) {
    missing_ids <- setdiff(ids, names(hub))
    if (length(missing_ids)) {
        snapshot <- as.character(AnnotationHub::snapshotDate(hub))
        stop(
            "GENCODE v50 resource(s) unavailable in AnnotationHub snapshot ",
            snapshot, ": ", paste(missing_ids, collapse = ", "), ". ",
            "Refresh the AnnotationHub metadata and use Bioconductor 3.24 ",
            "or later.",
            call. = FALSE
        )
    }
    invisible(ids)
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
#' first download. This function searches AnnotationHub metadata by the
#' `GENCODEHub` package name and can therefore include resources added in later
#' package releases.
#'
#' @examples
#' hub <- AnnotationHub::AnnotationHub(ask = FALSE)
#' gencodeResources(hub)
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
#'   resources, ordered from `AH122277` through `AH122286`.
#'
#' @details
#' The release 50 resources are selected by their stable AnnotationHub
#' identifiers rather than by mutable titles.
#'
#' @examples
#' hub <- AnnotationHub::AnnotationHub(ask = FALSE)
#' gencodeV50Resources(hub)
#'
#' @export
gencodeV50Resources <- function(hub = AnnotationHub::AnnotationHub()) {
    .validate_hub(hub)
    ids <- .gencode_v50_registry$ah_id
    .gencode_v50_missing(hub, ids)
    hub[ids]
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
#' Retrieval uses the stable AnnotationHub identifier recorded for the selected
#' resource. AnnotationHub downloads the file only on first use and then reuses
#' its local cache.
#'
#' @examples
#' hub <- AnnotationHub::AnnotationHub(ask = FALSE)
#' selenocysteine <- gencodeV50("Selenocysteine", hub)
#' selenocysteine
#'
#' @export
gencodeV50 <- function(
    resource = "annotation",
    hub = AnnotationHub::AnnotationHub()
) {
    resource <- match.arg(resource, .gencode_v50_registry$resource)
    .validate_hub(hub)
    registry_row <- .gencode_v50_registry[
        match(resource, .gencode_v50_registry$resource),
        ,
        drop = FALSE
    ]
    .gencode_v50_missing(hub, registry_row$ah_id)
    result <- hub[[registry_row$ah_id]]

    expected_class <- registry_row$expected_class
    if (!methods::is(result, expected_class)) {
        stop(
            "AnnotationHub resource ", registry_row$ah_id, " ('", resource,
            "') did not return a ", expected_class, " object.",
            call. = FALSE
        )
    }
    result
}
