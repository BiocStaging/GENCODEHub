test_that("AnnotationHub metadata describe all GENCODE v50 resources", {
    metadata_path <- system.file(
        "extdata", "metadata.csv",
        package = "GENCODEHub"
    )
    expect_true(nzchar(metadata_path))

    metadata <- utils::read.csv(
        metadata_path,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    expected_titles <- c(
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
    expect_equal(nrow(metadata), 10L)
    expect_identical(metadata$Title, expected_titles)
    expect_true(all(metadata$Genome == "GRCh38"))
    expect_true(all(metadata$SourceType == "GTF"))
    expect_true(all(metadata$SourceVersion == "v50 (Ensembl 116)"))
    expect_true(all(metadata$Species == "Homo sapiens"))
    expect_true(all(metadata$TaxonomyId == 9606L))
    expect_true(all(metadata$Coordinate_1_based))
    expect_identical(metadata$RDataClass, c(rep("GRanges", 9L), "TxDb"))
    expect_identical(metadata$DispatchClass, c(rep("Rds", 9L), "SQLiteFile"))
    expect_true(all(grepl("release_50", metadata$SourceUrl, fixed = TRUE)))
    expect_true(all(grepl("GENCODEHub", metadata$Tags, fixed = TRUE)))
    expect_true(all(metadata$BiocVersion == "3.24"))
    expect_true(all(metadata$Location_Prefix == "https://zenodo.org/"))
    expect_true(all(startsWith(
        metadata$RDataPath,
        "records/21784647/files/"
    )))
    expect_false(any(grepl("REPLACE", metadata$RDataPath, fixed = TRUE)))
    expect_identical(anyDuplicated(metadata$Title), 0L)
    expect_identical(anyDuplicated(metadata$RDataPath), 0L)
})

test_that("the package does not contain remote annotation objects", {
    installed_files <- list.files(
        system.file(package = "GENCODEHub"),
        recursive = TRUE,
        all.files = TRUE,
        full.names = FALSE
    )
    expect_false(any(grepl("gencode[.]v50[.]annotation.*[.]rds$",
        installed_files
    )))
    expect_false(any(grepl("gencode[.]v50[.]annotation[.]TxDb[.]sqlite$",
        installed_files
    )))
})

test_that("the reproducible data-generation scripts are installed", {
    expect_true(nzchar(system.file(
        "scripts", "make-data.R",
        package = "GENCODEHub"
    )))
    expect_true(nzchar(system.file(
        "scripts", "make-metadata.R",
        package = "GENCODEHub"
    )))
})
