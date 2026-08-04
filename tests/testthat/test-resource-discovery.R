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
