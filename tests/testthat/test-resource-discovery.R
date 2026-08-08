test_that("resource discovery rejects objects that are not AnnotationHub", {
    expect_error(
        gencodeV50Resources(hub = list()),
        "must be an AnnotationHub object",
        fixed = TRUE
    )
    expect_error(
        gencodeResources(hub = list()),
        "must be an AnnotationHub object",
        fixed = TRUE
    )
    expect_error(
        gencodeV50("gene", hub = list()),
        "must be an AnnotationHub object",
        fixed = TRUE
    )
})

test_that("gencodeV50 accepts only documented resource names", {
    expect_error(
        gencodeV50("genes", hub = list()),
        "should be one of",
        fixed = TRUE
    )
    expect_error(
        gencodeV50("TxDb", hub = list()),
        "must be an AnnotationHub object",
        fixed = TRUE
    )
})

test_that("the GENCODE v50 registry is complete and unambiguous", {
    registry <- GENCODEHub:::.gencode_v50_registry
    expect_s3_class(registry, "data.frame")
    expect_identical(nrow(registry), 10L)
    expect_identical(
        registry$resource,
        c(
            "annotation", "gene", "transcript", "exon", "CDS", "UTR",
            "start_codon", "stop_codon", "Selenocysteine", "TxDb"
        )
    )
    expect_identical(
        registry$ah_id,
        paste0("AH", 122277:122286)
    )
    expect_identical(
        registry$expected_class,
        c(rep("GRanges", 9L), "TxDb")
    )
    expect_identical(anyDuplicated(registry$resource), 0L)
    expect_identical(anyDuplicated(registry$ah_id), 0L)
    expect_identical(anyDuplicated(registry$title), 0L)
})

test_that("production AnnotationHub metadata match the v50 registry", {
    skip_if_offline("annotationhub.bioconductor.org")

    registry <- GENCODEHub:::.gencode_v50_registry
    hub <- AnnotationHub::AnnotationHub(ask = FALSE)
    resources <- gencodeV50Resources(hub)
    resource_metadata <- as.data.frame(S4Vectors::mcols(resources))

    expect_identical(names(resources), registry$ah_id)
    expect_identical(resource_metadata$title, registry$title)
    expect_identical(
        resource_metadata$rdataclass,
        registry$expected_class
    )

    info <- AnnotationHub::getInfoOnIds(hub, registry$ah_id)
    expect_identical(info$ah_id, registry$ah_id)
    expect_true(all(info$status == "Public"))
    expect_true(all(info$biocversion == "3.24"))
    expect_true(all(is.na(info$rdatadateremoved)))
})

test_that("small production GRanges resources load with expected biology", {
    skip_if_offline("annotationhub.bioconductor.org")

    hub <- AnnotationHub::AnnotationHub(ask = FALSE)
    selenocysteine <- gencodeV50("Selenocysteine", hub)
    genes <- gencodeV50("gene", hub)
    expected_seqlevels <- c(
        paste0("chr", 1:22), "chrX", "chrY", "chrM"
    )

    expect_s4_class(selenocysteine, "GRanges")
    expect_length(selenocysteine, 155L)
    expect_true(all(selenocysteine$type == "Selenocysteine"))
    expect_identical(
        GenomeInfoDb::seqlevels(selenocysteine),
        expected_seqlevels
    )
    expect_true(all(GenomeInfoDb::genome(selenocysteine) == "GRCh38"))
    expect_true(all(is.na(GenomeInfoDb::seqlengths(selenocysteine))))

    expect_s4_class(genes, "GRanges")
    expect_length(genes, 78733L)
    expect_true(all(genes$type == "gene"))
    expect_identical(anyDuplicated(genes$gene_id), 0L)
    expect_true(all(grepl("[.][0-9]+(_PAR_Y)?$", genes$gene_id)))
    expect_true(all(GenomicRanges::start(genes) >= 1L))
    expect_true(all(GenomicRanges::end(genes) >= GenomicRanges::start(genes)))
})
