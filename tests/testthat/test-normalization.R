test_that("sparse count normalization preserves gene and cell names", {
  counts <- Matrix::Matrix(
    matrix(c(1, 3, 2, 4), nrow = 2),
    sparse = TRUE,
    dimnames = list(c("GeneA", "GeneB"), c("Cell1", "Cell2"))
  )
  normalized <- stg_normalize_counts(counts)

  expect_s4_class(normalized, "dgCMatrix")
  expect_identical(rownames(normalized), rownames(counts))
  expect_identical(colnames(normalized), colnames(counts))
  expect_equal(Matrix::colSums(expm1(normalized)), c(Cell1 = 1e4, Cell2 = 1e4))
})
