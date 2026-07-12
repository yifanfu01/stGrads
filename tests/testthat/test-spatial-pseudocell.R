test_that("spatial pseudo-cells preserve segment-to-pseudo-cell mapping", {
  skip_if_not_installed("SeuratObject")
  counts <- Matrix::Matrix(
    matrix(
      c(
        1, 0, 2, 1, 0, 1, 2, 0, 1, 1, 0, 2,
        0, 2, 1, 0, 1, 2, 0, 1, 1, 0, 2, 1
      ),
      nrow = 3,
      dimnames = list(paste0("G", 1:3), paste0("cell", 1:8))
    ),
    sparse = TRUE
  )
  object <- SeuratObject::CreateSeuratObject(counts = counts)
  object$MatchKey <- "S1"
  object$first_type <- "Fibroblast"
  object$x <- c(1, 2, 3, 4, 101, 102, 103, 104)
  object$y <- c(1, 2, 3, 4, 101, 102, 103, 104)

  result <- stg_spatial_pseudocells(
    object,
    group_cols = "MatchKey",
    cell_type_col = "first_type",
    cell_types = "Fibroblast",
    grid_size = 100,
    target_cells = 4,
    min_cells = 2,
    max_cells = 4,
    as_seurat = TRUE
  )

  expect_true(all(c("CellID", "pseudocell_id", "x", "y", "MatchKey", "first_type") %in%
    colnames(result$cell_map)))
  expect_equal(nrow(result$cell_map), 8)
  expect_equal(length(unique(result$cell_map$CellID)), 8)
  expect_equal(nrow(result$metadata), 2)
  expect_true(inherits(result$object, "Seurat"))
  expect_equal(sum(result$n_cells), 8)
})
