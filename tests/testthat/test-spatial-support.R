test_that("doublet support requires both constituent singlets", {
  metadata <- data.frame(
    CellID = c("A1", "B1", "D1", "D2"),
    sample = "S1",
    spot_class = c(
      "singlet", "singlet", "doublet_certain", "doublet_certain"
    ),
    first_type = c("A", "B", "A", "A"),
    second_type = c(NA, NA, "B", "B"),
    row.names = c("A1", "B1", "D1", "D2")
  )
  coordinates <- data.frame(
    CellID = c("A1", "B1", "D1", "D2"),
    x = c(0, 2, 1, 100),
    y = c(0, 0, 0, 100)
  )
  support <- stg_doublet_spatial_support(
    metadata,
    coordinates,
    radius = 5,
    sample_col = "sample",
    cell_id_col = "CellID",
    coordinate_cell_col = "CellID"
  )
  expect_true(support$both_types_supported[support$CellID == "D1"])
  expect_false(support$both_types_supported[support$CellID == "D2"])
})

test_that("adding support does not replace existing labels with NA", {
  metadata <- data.frame(
    CellID = c("S1", "D1"),
    first_type = c("A", "A"),
    row.names = c("S1", "D1")
  )
  support <- data.frame(
    CellID = "D1",
    first_type = "A",
    both_types_supported = TRUE
  )
  result <- stg_add_spatial_support(
    metadata,
    support,
    cell_id_col = "CellID"
  )
  expect_equal(result$first_type, c("A", "A"))
  expect_true(is.na(result$both_types_supported[[1]]))
  expect_true(result$both_types_supported[[2]])
})
