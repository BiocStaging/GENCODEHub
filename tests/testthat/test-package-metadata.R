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
    registry <- GENCODEHub:::.gencode_v50_registry
    expect_equal(nrow(metadata), 10L)
    expect_identical(metadata$Title, registry$title)
    expect_true(all(metadata$Genome == "GRCh38"))
    expect_true(all(metadata$SourceType == "GTF"))
    expect_true(all(metadata$SourceVersion == "v50 (Ensembl 116)"))
    expect_true(all(metadata$Species == "Homo sapiens"))
    expect_true(all(metadata$TaxonomyId == 9606L))
    expect_true(all(metadata$Coordinate_1_based))
    expect_identical(metadata$RDataClass, registry$expected_class)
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
