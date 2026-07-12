test_that("spatial gradient returns nearest distances and strength", {
  metadata <- data.frame(
    CellID = paste0("c", 1:4),
    type = c("Ref", "Query", "Query", "Query"),
    x = c(0, 1, 2, 4),
    y = 0,
    row.names = paste0("c", 1:4)
  )
  result <- stg_spatial_gradient(
    metadata,
    label_col = "type",
    reference = "Ref",
    query = "Query",
    x_col = "x",
    y_col = "y",
    cell_id_col = "CellID",
    max_distance = 3
  )
  expect_equal(result$distance, c(1, 2, NA))
  expect_true(all(result$strength[1:2] > 0))
  expect_equal(result$strength[3], 0)
})
