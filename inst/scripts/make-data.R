#!/usr/bin/env Rscript

## Build the GENCODE v50 annotation resources used by GENCODEHub.
##
## Usage:
##   Rscript inst/scripts/make-data.R
##   Rscript inst/scripts/make-data.R \
##       --source=/path/to/gencode.v50.annotation.gtf.gz \
##       --output-dir=/path/to/output
##
## If --source is omitted, the official GTF is downloaded into the output
## directory. The output directory defaults to a sibling `build` directory
## outside the package source tree.

source_url <- paste0(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/",
    "release_50/gencode.v50.annotation.gtf.gz"
)
source_filename <- "gencode.v50.annotation.gtf.gz"
source_sha256 <-
    "83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453"
source_md5 <- "2d273848c6068682fabea72fae4896a9"
source_date <- "2026-04-08"

feature_types <- c(
    "gene", "transcript", "exon", "CDS", "UTR", "start_codon",
    "stop_codon", "Selenocysteine"
)
resource_filenames <- c(
    annotation = "gencode.v50.annotation.rds",
    gene = "gencode.v50.annotation.gene.rds",
    transcript = "gencode.v50.annotation.transcript.rds",
    exon = "gencode.v50.annotation.exon.rds",
    CDS = "gencode.v50.annotation.CDS.rds",
    UTR = "gencode.v50.annotation.UTR.rds",
    start_codon = "gencode.v50.annotation.start_codon.rds",
    stop_codon = "gencode.v50.annotation.stop_codon.rds",
    Selenocysteine = "gencode.v50.annotation.Selenocysteine.rds",
    TxDb = "gencode.v50.annotation.TxDb.sqlite"
)
resource_titles <- c(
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
manifest_filename <- "gencode.v50.annotation.manifest.tsv"
session_filename <- "gencode.v50.annotation.sessionInfo.txt"
readme_filename <- "README.md"
checksums_filename <- "SHA256SUMS.txt"
expected_gene_count <- 78733L
expected_seqnames <- c(
    paste0("chr", 1:22), "chrX", "chrY", "chrM"
)

parse_arguments <- function(arguments) {
    result <- list(source = NULL, output_dir = NULL)
    for (argument in arguments) {
        if (startsWith(argument, "--source=")) {
            result$source <- sub("^--source=", "", argument)
        } else if (startsWith(argument, "--output-dir=")) {
            result$output_dir <- sub("^--output-dir=", "", argument)
        } else {
            stop("Unknown argument: ", argument, call. = FALSE)
        }
    }
    result
}

script_path <- function() {
    file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_argument) != 1L) {
        stop("Could not determine the path of make-data.R.", call. = FALSE)
    }
    normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
}

require_build_package <- function(package) {
    if (!requireNamespace(package, quietly = TRUE)) {
        stop(
            "Package '", package, "' is required to build the resources. ",
            "Install it with BiocManager before running this script.",
            call. = FALSE
        )
    }
}

file_sha256 <- function(path) {
    tolower(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

file_md5 <- function(path) {
    unname(tolower(tools::md5sum(path)))
}

verify_source <- function(path) {
    observed_sha256 <- file_sha256(path)
    observed_md5 <- file_md5(path)
    if (!identical(observed_sha256, source_sha256)) {
        stop(
            "GENCODE source SHA-256 mismatch. Expected ", source_sha256,
            " but observed ", observed_sha256, ".",
            call. = FALSE
        )
    }
    if (!identical(observed_md5, source_md5)) {
        stop(
            "GENCODE source MD5 mismatch. Expected ", source_md5,
            " but observed ", observed_md5, ".",
            call. = FALSE
        )
    }

    connection <- gzfile(path, open = "rt")
    on.exit(close(connection), add = TRUE)
    header <- readLines(connection, n = 5L, warn = FALSE)
    if (!any(grepl("version 50 \\(Ensembl 116\\)", header))) {
        stop("The GTF header does not identify GENCODE v50 / Ensembl 116.",
            call. = FALSE
        )
    }
    if (!any(grepl("GRCh38", header, fixed = TRUE))) {
        stop("The GTF header does not identify the GRCh38 assembly.",
            call. = FALSE
        )
    }
    if (!any(grepl("GENCODE", header, fixed = TRUE))) {
        stop("The GTF header does not identify GENCODE.", call. = FALSE)
    }
    invisible(header)
}

validate_annotation <- function(annotation) {
    if (!methods::is(annotation, "GRanges")) {
        stop("The imported annotation must be a GRanges object.",
            call. = FALSE
        )
    }
    required_columns <- c(
        "source", "type", "score", "phase", "gene_id", "gene_type",
        "gene_name", "level"
    )
    missing_columns <- setdiff(
        required_columns,
        colnames(S4Vectors::mcols(annotation))
    )
    if (length(missing_columns)) {
        stop(
            "The imported GTF is missing required fields: ",
            paste(missing_columns, collapse = ", "),
            call. = FALSE
        )
    }
    observed_types <- unique(as.character(annotation$type))
    if (!setequal(observed_types, feature_types)) {
        stop(
            "Unexpected GTF feature types. Expected: ",
            paste(feature_types, collapse = ", "), ". Observed: ",
            paste(observed_types, collapse = ", "), ".",
            call. = FALSE
        )
    }
    if (anyNA(annotation$gene_id) || any(!nzchar(annotation$gene_id))) {
        stop("Every GTF record must retain a non-empty gene_id.",
            call. = FALSE
        )
    }
    if (!all(grepl("[.][0-9]+(_PAR_Y)?$", annotation$gene_id))) {
        stop("One or more gene_id values do not retain a version suffix.",
            call. = FALSE
        )
    }

    genes <- annotation[annotation$type == "gene"]
    transcripts <- annotation[annotation$type == "transcript"]
    if (length(genes) != expected_gene_count) {
        stop(
            "Expected ", expected_gene_count, " gene records but imported ",
            length(genes), ".",
            call. = FALSE
        )
    }
    if (anyDuplicated(genes$gene_id)) {
        stop("Versioned gene_id values must be unique among gene records.",
            call. = FALSE
        )
    }
    if (!"transcript_id" %in% colnames(S4Vectors::mcols(annotation))) {
        stop("The imported GTF does not contain transcript_id.",
            call. = FALSE
        )
    }
    if (anyNA(transcripts$transcript_id) ||
        any(!nzchar(transcripts$transcript_id))) {
        stop("Every transcript record must retain a transcript_id.",
            call. = FALSE
        )
    }
    if (anyDuplicated(transcripts$transcript_id)) {
        stop(
            "Versioned transcript_id values must be unique among ",
            "transcript records.",
            call. = FALSE
        )
    }

    observed_seqnames <- unique(as.character(GenomicRanges::seqnames(
        annotation
    )))
    if (!setequal(observed_seqnames, expected_seqnames)) {
        stop(
            "Unexpected sequence names. Expected GRCh38 reference ",
            "chromosomes chr1-chr22, chrX, chrY, and chrM.",
            call. = FALSE
        )
    }
    if (any(GenomicRanges::start(annotation) < 1L) ||
        any(GenomicRanges::end(annotation) <
            GenomicRanges::start(annotation))) {
        stop("The annotation contains invalid genomic coordinates.",
            call. = FALSE
        )
    }
    if (!all(as.character(GenomicRanges::strand(annotation)) %in%
        c("+", "-"))) {
        stop("Every GTF record must retain '+' or '-' strand.",
            call. = FALSE
        )
    }
    observed_phase <- unique(annotation$phase[!is.na(annotation$phase)])
    if (!all(observed_phase %in% c(0L, 1L, 2L))) {
        stop("GTF phase values must be 0, 1, 2, or missing.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

validate_partition <- function(resource, feature_type) {
    if (!methods::is(resource, "GRanges")) {
        stop("Every feature resource must be a GRanges object.",
            call. = FALSE
        )
    }
    if (!length(resource)) {
        stop("The ", feature_type, " resource is empty.", call. = FALSE)
    }
    if (!all(as.character(resource$type) == feature_type)) {
        stop("The ", feature_type, " resource contains another feature type.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

resource_metadata <- function(resource_name, record_count) {
    list(
        title = unname(resource_titles[[resource_name]]),
        description = if (identical(resource_name, "annotation")) {
            paste(
                "GRanges containing every feature and imported attribute",
                "from the GENCODE release 50 GTF for GRCh38.p14 reference",
                "chromosomes."
            )
        } else {
            paste(
                "GRanges containing", resource_name, "features and their",
                "imported attributes from the GENCODE release 50 GTF for",
                "GRCh38.p14 reference chromosomes."
            )
        },
        feature_type = if (identical(resource_name, "annotation")) {
            "all"
        } else {
            resource_name
        },
        record_count = as.integer(record_count),
        gencode_release = "50",
        ensembl_release = "116",
        assembly = "GRCh38.p14",
        genome = "GRCh38",
        source_url = source_url,
        source_filename = source_filename,
        source_sha256 = source_sha256,
        source_md5 = source_md5,
        source_date = source_date,
        coordinate_system = "1-based, closed",
        identifier_policy = "GENCODE identifiers retained as provided"
    )
}

arguments <- parse_arguments(commandArgs(trailingOnly = TRUE))
package_root <- normalizePath(
    file.path(dirname(script_path()), "..", ".."),
    mustWork = TRUE
)
working_root <- dirname(package_root)
output_dir <- arguments$output_dir
if (is.null(output_dir) || !nzchar(output_dir)) {
    output_dir <- file.path(working_root, "build")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)

required_packages <- c(
    "AnnotationDbi", "digest", "GenomeInfoDb", "GenomicFeatures",
    "GenomicRanges", "rtracklayer", "S4Vectors", "txdbmaker"
)
invisible(lapply(required_packages, require_build_package))

source_path <- arguments$source
if (is.null(source_path) || !nzchar(source_path)) {
    source_path <- file.path(output_dir, source_filename)
    if (!file.exists(source_path)) {
        message("Downloading ", source_url)
        utils::download.file(source_url, source_path, mode = "wb", quiet = FALSE)
    }
}
source_path <- normalizePath(source_path, mustWork = TRUE)
source_header <- verify_source(source_path)

message("Importing all GTF features from ", source_path)
annotation <- rtracklayer::import(
    source_path,
    format = "gtf",
    genome = "GRCh38"
)
validate_annotation(annotation)

annotation_metadata <- S4Vectors::metadata(annotation)
S4Vectors::metadata(annotation) <- c(
    annotation_metadata,
    resource_metadata("annotation", length(annotation)),
    list(source_header = source_header)
)

resources <- list(annotation = annotation)
for (feature_type in feature_types) {
    resource <- annotation[annotation$type == feature_type]
    S4Vectors::metadata(resource) <- resource_metadata(
        feature_type,
        length(resource)
    )
    validate_partition(resource, feature_type)
    resources[[feature_type]] <- resource
}

partition_count <- sum(vapply(
    resources[feature_types],
    length,
    integer(1)
))
if (!identical(partition_count, length(annotation))) {
    stop("Feature partitions do not reconstruct the imported row count.",
        call. = FALSE
    )
}

resource_paths <- setNames(
    file.path(output_dir, resource_filenames[names(resources)]),
    names(resources)
)
for (resource_name in names(resources)) {
    saveRDS(
        resources[[resource_name]],
        resource_paths[[resource_name]],
        compress = "xz",
        version = 3L
    )
    roundtrip <- readRDS(resource_paths[[resource_name]])
    if (!identical(resources[[resource_name]], roundtrip)) {
        stop(
            "The ", resource_name,
            " resource failed the RDS round-trip identity check.",
            call. = FALSE
        )
    }
}

message("Building TxDb from the verified GTF")
txdb_seqinfo <- GenomeInfoDb::Seqinfo(
    seqnames = expected_seqnames,
    seqlengths = rep(NA_integer_, length(expected_seqnames)),
    isCircular = expected_seqnames == "chrM",
    genome = "GRCh38"
)
txdb <- txdbmaker::makeTxDbFromGFF(
    source_path,
    format = "gtf",
    dataSource = paste("GENCODE release 50", source_url),
    organism = "Homo sapiens",
    taxonomyId = 9606L,
    chrominfo = txdb_seqinfo,
    metadata = data.frame(
        name = c("GENCODE release", "Ensembl release", "Genome assembly"),
        value = c("50", "116", "GRCh38.p14"),
        stringsAsFactors = FALSE
    )
)
if (!methods::is(txdb, "TxDb")) {
    stop("The GTF did not produce a TxDb object.", call. = FALSE)
}
if (!isTRUE(all(
    GenomeInfoDb::genome(GenomeInfoDb::seqinfo(txdb)) == "GRCh38"
)) ||
    !isTRUE(GenomeInfoDb::isCircular(
        GenomeInfoDb::seqinfo(txdb)
    )["chrM"])) {
    stop("The TxDb does not retain the GRCh38 genome and chrM circularity.",
        call. = FALSE
    )
}
txdb_path <- file.path(output_dir, resource_filenames[["TxDb"]])
AnnotationDbi::saveDb(txdb, txdb_path)
txdb_roundtrip <- AnnotationDbi::loadDb(txdb_path)
if (!methods::is(txdb_roundtrip, "TxDb")) {
    stop("The SQLite resource did not reload as a TxDb object.",
        call. = FALSE
    )
}
if (!setequal(
    AnnotationDbi::keys(txdb, keytype = "GENEID"),
    AnnotationDbi::keys(txdb_roundtrip, keytype = "GENEID")
)) {
    stop("The TxDb gene identifiers changed after serialization.",
        call. = FALSE
    )
}
resource_paths[["TxDb"]] <- txdb_path

record_counts <- c(
    annotation = length(resources$annotation),
    vapply(resources[feature_types], length, integer(1)),
    TxDb = NA_integer_
)
resource_classes <- c(
    rep("GRanges", 1L + length(feature_types)),
    "TxDb"
)
feature_scopes <- c("all", feature_types, "gene-transcript structure")
bioc_version <- if (requireNamespace("BiocManager", quietly = TRUE)) {
    as.character(BiocManager::version())
} else {
    NA_character_
}
manifest <- data.frame(
    resource_file = basename(resource_paths),
    resource_title = unname(resource_titles[names(resource_paths)]),
    resource_class = resource_classes,
    feature_scope = feature_scopes,
    record_count = unname(record_counts),
    resource_size_bytes = unname(file.info(resource_paths)$size),
    resource_sha256 = vapply(resource_paths, file_sha256, character(1)),
    resource_md5 = vapply(resource_paths, file_md5, character(1)),
    genome = "GRCh38",
    assembly = "GRCh38.p14",
    coordinate_system = "1-based, closed",
    gencode_release = "50",
    ensembl_release = "116",
    source_url = source_url,
    source_sha256 = source_sha256,
    source_md5 = source_md5,
    r_version = as.character(getRversion()),
    bioconductor_version = bioc_version,
    stringsAsFactors = FALSE,
    row.names = NULL
)
manifest_path <- file.path(output_dir, manifest_filename)
utils::write.table(
    manifest,
    manifest_path,
    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
)

session_path <- file.path(output_dir, session_filename)
writeLines(capture.output(utils::sessionInfo()), session_path)

readme_path <- file.path(output_dir, readme_filename)
resource_table <- c(
    "| File | Content | R object |",
    "|---|---|---|",
    "| `gencode.v50.annotation.rds` | all feature types in the source GTF | `GRanges` |",
    "| `gencode.v50.annotation.gene.rds` | gene coordinates and attributes | `GRanges` |",
    "| `gencode.v50.annotation.transcript.rds` | transcript coordinates and attributes | `GRanges` |",
    "| `gencode.v50.annotation.exon.rds` | exon coordinates and transcript relationships | `GRanges` |",
    "| `gencode.v50.annotation.CDS.rds` | coding-sequence coordinates | `GRanges` |",
    "| `gencode.v50.annotation.UTR.rds` | untranslated-region coordinates | `GRanges` |",
    "| `gencode.v50.annotation.start_codon.rds` | start-codon coordinates | `GRanges` |",
    "| `gencode.v50.annotation.stop_codon.rds` | stop-codon coordinates | `GRanges` |",
    "| `gencode.v50.annotation.Selenocysteine.rds` | selenocysteine coordinates | `GRanges` |",
    "| `gencode.v50.annotation.TxDb.sqlite` | gene, transcript, exon and CDS relationships | `TxDb` |"
)
readme <- c(
    "# GENCODEv50 (GRCh38.p14)",
    "",
    paste(
        "This dataset provides GENCODE release 50 annotation as R/Bioconductor",
        "resources. It was prepared from the GENCODE gene annotation for the",
        "human reference chromosomes and is intended for reproducible genomic",
        "annotation workflows. The resources are distributed through",
        "`GENCODEHub` and Bioconductor AnnotationHub."
    ),
    "",
    "## Compatibility",
    "",
    paste(
        "All coordinates use the human GRCh38.p14 assembly. They are one-based",
        "and closed at both ends, as used by `GRanges` and GTF files. Only",
        "combine these resources directly with data using GRCh38 coordinates.",
        "GRCh37 or hg19 coordinates require validated coordinate conversion",
        "before annotation."
    ),
    "",
    "## Choose a resource",
    "",
    resource_table,
    "",
    paste(
        "Use `gencode.v50.annotation.gene.rds` for gene-body overlap and nearest",
        "gene-level transcription start site annotation. Use the transcript",
        "resource for transcript-specific analyses and the complete resource",
        "when several GTF feature types are required."
    ),
    "",
    "## Install and use GENCODEHub",
    "",
    "Install the package from Bioconductor:",
    "",
    "```r",
    "if (!requireNamespace(\"BiocManager\", quietly = TRUE)) {",
    "    install.packages(\"BiocManager\")",
    "}",
    "BiocManager::install(\"GENCODEHub\")",
    "```",
    "",
    "List the available resources and retrieve the gene annotation:",
    "",
    "```r",
    "library(AnnotationHub)",
    "library(GENCODEHub)",
    "",
    "hub <- AnnotationHub()",
    "gencodeV50Resources(hub)",
    "genes <- gencodeV50(\"gene\", hub = hub)",
    "```",
    "",
    paste(
        "Replace `\"gene\"` with `\"annotation\"`, `\"transcript\"`, `\"exon\"`,",
        "`\"CDS\"`, `\"UTR\"`, `\"start_codon\"`, `\"stop_codon\"`,",
        "`\"Selenocysteine\"` or `\"TxDb\"` to retrieve another resource."
    ),
    "",
    "## Use downloaded files",
    "",
    paste(
        "Files downloaded from the Zenodo record can also be opened directly.",
        "Open a `GRanges` resource with `readRDS()`:"
    ),
    "",
    "```r",
    "genes <- readRDS(\"gencode.v50.annotation.gene.rds\")",
    "genes",
    "S4Vectors::mcols(genes)",
    "```",
    "",
    "Open the SQLite resource as a `TxDb`:",
    "",
    "```r",
    "txdb <- AnnotationDbi::loadDb(\"gencode.v50.annotation.TxDb.sqlite\")",
    "GenomicFeatures::transcripts(txdb)",
    "```",
    "",
    "## Resource structure",
    "",
    paste(
        "The `GRanges` resources contain the coordinates and attributes imported",
        "from the source GTF. GENCODE identifiers include the version suffixes",
        "supplied in release 50."
    ),
    "",
    paste(
        "The `TxDb` supports structural queries involving genes, transcripts,",
        "exons and coding sequences. It does not contain every attribute",
        "available in the `GRanges` resources. Promoters and transcription start",
        "site windows are not precomputed because their definitions depend on",
        "the analysis."
    ),
    "",
    "## Provenance and verification",
    "",
    "- Provider: GENCODE",
    "- Release: GENCODE v50 (Ensembl 116)",
    "- Assembly: GRCh38.p14",
    "- Release page: https://www.gencodegenes.org/human/release_50.html",
    paste0("- Source GTF: ", source_url),
    paste0("- Source SHA-256: `", source_sha256, "`"),
    paste0("- Source MD5: `", source_md5, "`"),
    "",
    paste0(
        "The GTF was imported with `rtracklayer` and divided using its original",
        "`type` field. Resource counts and provenance are recorded in `",
        manifest_filename, "`."
    ),
    paste0(
        "The build environment is recorded in `", session_filename,
        "`, and file checksums are listed in `", checksums_filename, "`."
    ),
    "",
    "## Citation and reuse",
    "",
    paste(
        "Cite the published Zenodo record and its DOI when using these processed",
        "resources. Report the source annotation as:"
    ),
    "",
    paste(
        "> GENCODE Project. GENCODE Human Release 50 (GRCh38.p14):",
        "comprehensive gene annotation on the reference chromosomes. EMBL-EBI.",
        "Available from: https://www.gencodegenes.org/human/release_50.html.",
        paste0("Source file: ", source_url, "."),
        "Accessed 29 July 2026."
    ),
    "",
    paste(
        "When using the AnnotationHub interface, also cite the `GENCODEHub`",
        "package."
    ),
    "",
    "- GENCODE data access: https://www.gencodegenes.org/pages/data_access.html",
    "- EMBL-EBI terms of use: https://www.ebi.ac.uk/about/terms-of-use/",
    "",
    "## Contact",
    "",
    "Paul Ruiz, Queensland University of Technology  ",
    "ORCID: https://orcid.org/0009-0007-6714-3566"
)
writeLines(readme, readme_path, useBytes = TRUE)

deposit_paths <- c(resource_paths, manifest_path, session_path, readme_path)
deposit_sha256 <- vapply(deposit_paths, file_sha256, character(1))
checksums_path <- file.path(output_dir, checksums_filename)
writeLines(
    paste(deposit_sha256, basename(deposit_paths), sep = "  "),
    checksums_path,
    useBytes = TRUE
)

message("Created ", length(resource_paths), " annotation resources")
message("Imported GTF records: ", length(annotation))
message("Feature counts:")
print(table(annotation$type))
message("Zenodo files: ", paste(basename(c(
    deposit_paths, checksums_path
)), collapse = ", "))
