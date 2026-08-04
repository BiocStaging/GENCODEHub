#!/usr/bin/env Rscript

## Generate inst/extdata/metadata.csv for the GENCODE v50 resources.
##
## The resources are hosted in the immutable Zenodo record 21784647.

script_path <- function() {
    file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_argument) != 1L) {
        stop("Could not determine the path of make-metadata.R.",
            call. = FALSE
        )
    }
    normalizePath(sub("^--file=", "", file_argument), mustWork = TRUE)
}

package_root <- normalizePath(
    file.path(dirname(script_path()), "..", ".."),
    mustWork = TRUE
)
metadata_path <- file.path(package_root, "inst", "extdata", "metadata.csv")

zenodo_record_id <- "21784647"
bioc_version <- "3.24"
source_url <- paste0(
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/",
    "release_50/gencode.v50.annotation.gtf.gz"
)

resource_names <- c(
    "annotation", "gene", "transcript", "exon", "CDS", "UTR",
    "start_codon", "stop_codon", "Selenocysteine", "TxDb"
)
resource_filenames <- c(
    "gencode.v50.annotation.rds",
    "gencode.v50.annotation.gene.rds",
    "gencode.v50.annotation.transcript.rds",
    "gencode.v50.annotation.exon.rds",
    "gencode.v50.annotation.CDS.rds",
    "gencode.v50.annotation.UTR.rds",
    "gencode.v50.annotation.start_codon.rds",
    "gencode.v50.annotation.stop_codon.rds",
    "gencode.v50.annotation.Selenocysteine.rds",
    "gencode.v50.annotation.TxDb.sqlite"
)
resource_titles <- c(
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
)

resource_descriptions <- vapply(resource_names, function(resource_name) {
    if (identical(resource_name, "annotation")) {
        return(paste(
            "GRanges containing all feature types and imported attributes",
            "from the GENCODE release 50 GTF for human GRCh38.p14 reference",
            "chromosomes (Ensembl 116)."
        ))
    }
    if (identical(resource_name, "TxDb")) {
        return(paste(
            "TxDb SQLite database containing gene, transcript, exon and CDS",
            "relationships from the GENCODE release 50 GTF for human",
            "GRCh38.p14 reference chromosomes (Ensembl 116)."
        ))
    }
    paste(
        "GRanges containing", resource_name, "features and their imported",
        "attributes from the GENCODE release 50 GTF for human GRCh38.p14",
        "reference chromosomes (Ensembl 116)."
    )
}, character(1))

metadata <- data.frame(
    Title = resource_titles,
    Description = unname(resource_descriptions),
    BiocVersion = rep(bioc_version, length(resource_names)),
    Genome = rep("GRCh38", length(resource_names)),
    SourceType = rep("GTF", length(resource_names)),
    SourceUrl = rep(source_url, length(resource_names)),
    SourceVersion = rep("v50 (Ensembl 116)", length(resource_names)),
    Species = rep("Homo sapiens", length(resource_names)),
    TaxonomyId = rep(9606L, length(resource_names)),
    Coordinate_1_based = rep(TRUE, length(resource_names)),
    DataProvider = rep("GENCODE", length(resource_names)),
    Maintainer = rep(
        "Paul Ruiz Pinto <ruizpint@qut.edu.au>",
        length(resource_names)
    ),
    RDataClass = c(rep("GRanges", 9L), "TxDb"),
    DispatchClass = c(rep("Rds", 9L), "SQLiteFile"),
    Location_Prefix = rep("https://zenodo.org/", length(resource_names)),
    RDataPath = paste0(
        "records/", zenodo_record_id, "/files/", resource_filenames
    ),
    Tags = paste(
        "GENCODEHub", "GENCODE", "GENCODE v50", "GRCh38",
        resource_names,
        sep = ":"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

utils::write.csv(metadata, metadata_path, row.names = FALSE, na = "")
message("Wrote ", metadata_path)

if (!requireNamespace("AnnotationHubData", quietly = TRUE)) {
    stop(
        "Package 'AnnotationHubData' is required to validate the metadata.",
        call. = FALSE
    )
}
AnnotationHubData::makeAnnotationHubMetadata(package_root)
message("AnnotationHub metadata validation completed.")
